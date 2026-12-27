/*
 * meq::Run -- one run of MEQ, which every front end drives.
 *
 * The four phases are main()'s as they were, moved as text: configure() is
 * the configuration and the solver's options, setUp() the mesh, the guess and
 * the solver factory, solve() the solve and the adaptive loop, write() the
 * output. Their shared locals are Impl's members, declared in the order main()
 * declared them. Run.hpp says why this file exists; PYTHON-PLAN.md, PY-0, says
 * what it is held to.
 */

#include "mfem.hpp"


#include "meq/BandTable.hpp"
#include "meq/BoundaryShape.hpp"
#include "meq/BuildInfo.hpp"
#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/ConductorStore.hpp"
#include "meq/Config.hpp"
#include "meq/Crossings.hpp"
#include "meq/CriticalPoints.hpp"
#include "meq/Estimator.hpp"
#include "meq/ExteriorDtN.hpp"
#include "meq/Field.hpp"
#include "meq/FluxExtraction.hpp"
#include "meq/FluxFamily.hpp"
#include "meq/CutRule.hpp"
#include "meq/ContinuousField.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/HeldInput.hpp"
#include "meq/Inverse.hpp"
#include "meq/InverseBand.hpp"
#include "meq/InverseBandFamily.hpp"
#include "meq/InverseBandField.hpp"
#include "meq/PointLocator.hpp"
#include "meq/PressureSource.hpp"
#include "meq/LevelSet.hpp"
#include "meq/MirrorExtraction.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/Output.hpp"
#include "meq/Run.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/SafetyFactor.hpp"
#include "meq/SafetyFactorSolve.hpp"
#include "meq/SafetyFactorTangent.hpp"
#include "meq/Sampler.hpp"
#include "meq/SourceFactory.hpp"
#include "meq/ThroatPolygon.hpp"
#include "meq/Threading.hpp"
#include "meq/StoredEquilibrium.hpp"
#include "meq/WarmStart.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <chrono>
#include <ctime>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <functional>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <optional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace
{
	/*
	 * THE INPUTS' FINGERPRINT: a digest of what decides the problem, written
	 * beside the state (`input_fingerprint`) and compared on a restart, so
	 * that a restart whose inputs are the ones its state answers takes no
	 * step and reproduces it to the bit, and any other takes the step its
	 * change calls for however small (GradShafranovSolver::
	 * setInitialStateExact(), MEASUREMENTS.md M-480).
	 *
	 * Over the configuration's values, tables sorted by key, [output] and
	 * [initialguess] left out since they decide where an answer goes and
	 * where the solve starts, not the answer; a key ending in `File` that
	 * names a readable file by the BYTES of the file, so a table moved or a
	 * path made absolute is the same input and a table edited is not;
	 * floating values exactly (`%a`); then every table handed in as
	 * RunOptions::profiles and the held crossing, knot by knot, and the
	 * build's precision. Two FNV-1a digests, 32 hex digits.
	 */
	struct Digest
	{
		std::uint64_t a = 1469598103934665603ULL;
		std::uint64_t b = 1099511628211ULL ^ 0x9e3779b97f4a7c15ULL;
		void add( std::string const &text )
		{
			for ( unsigned char const c : text )
			{
				a = ( a ^ c )*1099511628211ULL;
				b = ( b ^ c )*0x100000001b3ULL + 0x9e3779b97f4a7c15ULL;
			}
		}
		std::string hex() const
		{
			char out[ 33 ];
			std::snprintf( out, sizeof( out ), "%016llx%016llx",
			               static_cast<unsigned long long>( a ),
			               static_cast<unsigned long long>( b ) );
			return out;
		}
	};

	std::string exactNumber( double value )
	{
		char out[ 64 ];
		std::snprintf( out, sizeof( out ), "%a", value );
		return out;
	}

	void canonicalValue( toml::value const &value, std::string const &key,
	                     std::filesystem::path const &base, bool top, std::string &out )
	{
		if ( value.is_table() )
		{
			std::vector<std::string> keys;
			for ( auto const &entry : value.as_table() )
				if ( !top || ( entry.first != "output" && entry.first != "initialguess" ) )
					keys.push_back( entry.first );
			std::sort( keys.begin(), keys.end() );
			out += "{";
			for ( std::string const &k : keys )
			{
				out += k + "=";
				canonicalValue( value.as_table().at( k ), k, base, false, out );
				out += ";";
			}
			out += "}";
		}
		else if ( value.is_array() )
		{
			out += "[";
			for ( toml::value const &element : value.as_array() )
			{
				canonicalValue( element, key, base, false, out );
				out += ",";
			}
			out += "]";
		}
		else if ( value.is_string() )
		{
			std::string const &text = value.as_string();
			bool const names = key.size() >= 4 && key.compare( key.size() - 4, 4, "File" ) == 0;
			std::filesystem::path path( text );
			if ( names && path.is_relative() )
				path = base/path;
			std::error_code error;
			if ( names && std::filesystem::is_regular_file( path, error ) )
			{
				std::ifstream file( path, std::ios::binary );
				Digest bytes;
				bytes.add( std::string( ( std::istreambuf_iterator<char>( file ) ),
				                        std::istreambuf_iterator<char>() ) );
				out += "file:" + bytes.hex();
			}
			else
				out += "\"" + text + "\"";
		}
		else if ( value.is_floating() )
			out += exactNumber( value.as_floating() );
		else if ( value.is_integer() )
			out += std::to_string( value.as_integer() );
		else if ( value.is_boolean() )
			out += value.as_boolean() ? "true" : "false";
		else
			out += toml::format( value );
	}

	/**
	 * THE BAND TABLES (PYTHON-PLAN.md PY-6; MIRROR-BAND-PLAN.md MB-0): each
	 * of @a bands, on the whole plasma psi_N in [ 0, 1 ], into @a tables as
	 * meq::bandTable() makes it -- read as it is, never beyond the band, a
	 * density or a temperature refused where it is not positive. A rotating
	 * box's only, since only a box has two labels and only a rotating source
	 * takes tables; a slot in both maps is refused rather than one of the
	 * two silently winning. In @a summary each slot with its knot count.
	 *
	 * @throws std::invalid_argument for any of those, naming the slot.
	 */
	void bandTablesInto( meq::Configuration const &config, meq::BandProfiles const &bands,
	                     meq::ProfileTables &tables, std::string &summary )
	{
		summary.clear();
		if ( bands.empty() )
			return;
		meq::SourceConfig const &source = config.getSource();
		if ( source.type != meq::SourceType::Rotating || !source.supportIsBox() )
			throw std::invalid_argument(
				"band tables -- profiles on the whole plasma, psi_N in [ 0, 1 ] from label to label -- are "
				"a rotating mirror's: they need [source] Type = \"rotating\" and SupportShape = \"box\", "
				"whose two labels the band spans" );
		for ( auto const &entry : bands )
		{
			if ( tables.count( entry.first ) )
				throw std::invalid_argument( "the slot \"" + entry.first + "\" is given both as a table and as a "
				                             "band table: give one" );
			try
			{
				tables[ entry.first ] = meq::bandTable( entry.second, entry.first );
				summary += ( summary.empty() ? "" : "; " ) + entry.first + " ("
				           + std::to_string( entry.second.size() ) + " knots)";
			}
			catch ( std::invalid_argument const &error )
			{
				throw std::invalid_argument( "the band table for \"" + entry.first + "\": " + error.what() );
			}
		}
	}

	/// The configuration's half of inputFingerprint(): the precision and the
	/// canonical document, files it names read through `base`. A session keeps
	/// it, since the document is fixed for the run and only its tables move.
	std::string documentFingerprintText( toml::value const &document,
	                                     std::filesystem::path const &base )
	{
		std::string text = std::string( "precision:" ) + meq::realPrecision() + ";";
		canonicalValue( document, std::string(), base, true, text );
		return text;
	}

	/// A band profile's every number into @a text, for the fingerprint.
	void bandText( std::string const &name, meq::BandProfile const &band, std::string &text )
	{
		text += "band:" + name + ":" + std::to_string( band.width ) + ":";
		for ( std::size_t i = 0; i < band.x.size(); ++i )
			text += exactNumber( band.x[ i ] ) + ";";
		for ( std::size_t i = 0; i < band.value.size(); ++i )
			text += exactNumber( band.value[ i ] ) + "," + exactNumber( band.derivative[ i ] ) + ";";
	}

	/// The digest of a run's inputs: the document's text from
	/// documentFingerprintText(), the tables, the held crossing, and a
	/// content-driven session's content and angular momentum moments (MC-7).
	std::string inputFingerprint( std::string text, meq::ProfileTables const &profiles,
	                              std::vector<meq::Knot> const &heldCrossing,
	                              meq::BandProfiles const &contents = {},
	                              meq::BandProfile const &angularMomentum = {},
	                              std::uint64_t held = 0 )
	{
		if ( held != 0 )
			text += "heldPlasma:" + std::to_string( held ) + ";";
		for ( auto const &entry : contents )
			bandText( "content." + entry.first, entry.second, text );
		if ( !angularMomentum.x.empty() )
			bandText( "AngularMomentum", angularMomentum, text );
		for ( auto const &entry : profiles )
		{
			text += "table:" + entry.first + ":"
			        + std::to_string( static_cast<int>( entry.second.abscissa ) ) + ":";
			for ( meq::Knot const &k : entry.second.knots )
				text += exactNumber( k.psi ) + "," + exactNumber( k.value ) + ","
				        + exactNumber( k.derivative ) + ";";
		}
		text += "held:";
		for ( meq::Knot const &k : heldCrossing )
			text += exactNumber( k.psi ) + "," + exactNumber( k.value ) + ","
			        + exactNumber( k.derivative ) + ";";
		Digest digest;
		digest.add( text );
		return digest.hex();
	}
}

namespace
{
	/*
	 * THE SIGN OF A q-DRIVEN RUN'S TARGET, which is g's: the source carries
	 * g^2 and cannot (SafetyFactor.hpp, section 3), so a reported toroidal flux
	 * takes it from q -- the sign of q's integral over Psi in [ 0, 1 ], by the
	 * midpoint rule, the target as MEQ evaluates it.
	 */
	/// Numbers as one space-separated string at 17 significant digits: the
	/// q-driven loop's knots and values, metadata beside the grid's fields.
	std::string spaced( std::vector<double> const &values )
	{
		std::ostringstream out;
		out.setf( std::ios::scientific );
		out.precision( 16 );
		for ( std::size_t i = 0; i < values.size(); ++i )
			out << ( i == 0 ? "" : " " ) << values[ i ];
		return out.str();
	}

	/// The least of a margin over a grid, and where.
	struct LeastMargin
	{
		double least = std::numeric_limits<double>::infinity();
		double psiN = 0.0;
		double z = 0.0;

		void take( double value, double label, double height )
		{
			if ( value < least )
				*this = LeastMargin{ value, label, height };
		}
		bool found() const { return std::isfinite( least ); }
	};

	/// [source.anisotropy]'s two, under the names a held plasma's have.
	struct Margins
	{
		LeastMargin firehose, mirror;

		template <typename Writer>
		void write( Writer &writer ) const
		{
			for ( auto const &[ name, margin ] : { std::pair<std::string, LeastMargin>{ "least_firehose_margin", firehose },
			                                       { "least_mirror_margin", mirror } } )
				if ( margin.found() )
				{
					writer.attribute( name, margin.least );
					writer.attribute( name + "_psi_N", margin.psiN );
					writer.attribute( name + "_z", margin.z );
				}
		}
	};

	double targetSign( meq::Profile const &target )
	{
		int const intervals = 64;
		double sum = 0.0;
		for ( int i = 0; i < intervals; ++i )
			sum += target( ( i + 0.5 )/intervals );
		return sum < 0.0 ? -1.0 : 1.0;
	}

	/*
	 * A q-DRIVEN RUN'S OUTER LOOP DID NOT CONVERGE, AND THAT IS NOT A FAILURE
	 * THE RETRY RUNG CAN ANSWER.
	 *
	 * Its own type so that the ladder can tell it from an inner Newton's
	 * failure, which is what the rung exists for. The outer loop already
	 * absorbs every inner failure as a refusal -- meq::SafetyFactorSystem
	 * declines the point and the least squares rejects the step -- so by
	 * the time this is thrown the inner solves were not what stopped it, and
	 * the rung, which re-solves ONE equilibrium at whatever g g' the loop
	 * last tried, would be answering a different question. See the ladder.
	 */
	struct ToroidalLoopFailed : std::runtime_error
	{
		using std::runtime_error::runtime_error;
	};

	/**
	 * `[source] SupportShape` onto the library's enumeration, in ONE switch
	 * with no default and a throw after it. A Config enum mapped onto a library
	 * one is exactly where CLAUDE_DRIVER.md measured `-Wswitch` not firing, so a
	 * third shape added to the configuration reaches the throw rather than the
	 * tokamak's support.
	 */
	meq::PlasmaSupportShape supportShapeOf( meq::PlasmaSupportShapeType type )
	{
		switch ( type )
		{
			case meq::PlasmaSupportShapeType::OneSided:
				return meq::PlasmaSupportShape::OneSided;
			case meq::PlasmaSupportShapeType::Box:
				return meq::PlasmaSupportShape::Box;
		}
		throw std::logic_error( "supportShapeOf: a [source] SupportShape with no library counterpart" );
	}

	/// What the file said [source] Type was, for the output's provenance. A
	/// directory of scan output is unreadable without it: every other attribute
	/// describes the discretisation, and two runs differing only in the physics
	/// would otherwise be indistinguishable from their files alone.
	char const *sourceTypeName( meq::SourceType type )
	{
		switch ( type )
		{
			case meq::SourceType::Soloviev:     return "soloviev";
			case meq::SourceType::MHD:          return "mhd";
			case meq::SourceType::Manufactured: return "manufactured";
			case meq::SourceType::Rotating:     return "rotating";
		}
		return "unknown";
	}

	/// A species name made safe to use as a NetCDF variable name. Names come
	/// from the TOML, where nothing stops "C 6+", and netCDF-4 would refuse the
	/// space -- AFTER the solve, which is an expensive place to learn about a
	/// typo. Anything that is not alphanumeric or '_' becomes '_', and a name
	/// that does not start with a letter gains one.
	std::string variableName( std::string const &name )
	{
		std::string safe;
		safe.reserve( name.size() + 1 );
		for ( char const c : name )
			safe += ( std::isalnum( static_cast<unsigned char>( c ) ) || c == '_' )
				? c : '_';
		if ( safe.empty() || !std::isalpha( static_cast<unsigned char>( safe[ 0 ] ) ) )
			safe = "s" + safe;
		return safe;
	}

	/// The background mesh: the box from [mesh], or a file, then refinement.
	mfem::Mesh buildMesh( meq::MeshConfig const &config )
	{
		mfem::Mesh mesh = config.fromFile()
			? mfem::Mesh( config.file.c_str(), 1, 1 )
			: mfem::Mesh::MakeCartesian2D( config.nR, config.nZ,
			                               mfem::Element::TRIANGLE, false,
			                               config.maxRadius - config.minRadius,
			                               config.zMax - config.zMin );

		// MakeCartesian2D puts the box at the origin; move it to [RMin,RMax] x
		// [ZMin,ZMax]. A mesh read from a file is already where it is.
		if ( !config.fromFile() )
		{
			mfem::Vector shift( 2 );
			shift( 0 ) = config.minRadius;
			shift( 1 ) = config.zMin;
			mesh.Transform( [ shift ]( mfem::Vector const &in, mfem::Vector &out )
			{
				out = in;
				out( 0 ) += shift( 0 );
				out( 1 ) += shift( 1 );
			} );
		}

		for ( int i = 0; i < config.refinementLevels; ++i )
			mesh.UniformRefinement();

		return mesh;
	}

	/*
	 * The computational subdomain D_h and the transfer path, for a curved Gamma.
	 *
	 * This is GS-2's technique: Gamma is a level set of the shape rather than a
	 * union of mesh faces, so the mesh is NOT fitted to it. D_h is the union of
	 * background elements lying inside Gamma, and the Dirichlet datum is
	 * transferred from Gamma onto Gamma_h = boundary( D_h ) along short paths.
	 * The point of it is that a polygonal approximation to a curved boundary
	 * caps the convergence rate whatever the polynomial degree -- CLAUDE.md
	 * measures 2.12 at k = 3 on a fixed 40-gon against 4.00 for the same
	 * discretisation on a fitted domain.
	 *
	 * The sequence follows tests/convergence/ExtensionConvergence.cpp, which is
	 * where it is measured, and miniapps/hdg/extension.cpp in the MFEM tree.
	 */
	struct Subdomain
	{
		std::unique_ptr<mfem::SubMesh> mesh;
		std::unique_ptr<mfem::VertexConePath> path;
		mfem::Array<int> gammaHMarker;
		int gammaH = 0;
		int widened = 0;
	};

	/// The characteristic background cell size, which sets how far the transfer
	/// paths are allowed to search.
	/// The background mesh parameter, which sets the transfer path's search
	/// length in buildSubdomain().
	///
	/// A MESH READ FROM A FILE HAS TO BE MEASURED RATHER THAN COMPUTED, AND
	/// THIS USED TO TAKE ONLY THE CONFIG. `RMin` .. `ZMax`, `NR`, `NZ` and
	/// `RefinementLevels` describe a box the driver BUILDS; with `[mesh] File`
	/// they are absent, so the formula below reads `( 0 - 0 )/( 0*1 )` and the
	/// search length came out as zero -- and a zero search length is not a
	/// tolerance that merely fails on the odd vertex, it is
	/// mfem::VertexConePath aborting on the FIRST vertex of Gamma_h, since no
	/// ray reaches Gamma within nothing. `[mesh] File` beside a curved boundary
	/// is exactly what FB-6 wants (a gmsh half-disc with the conductors meshed
	/// to), and it was the one path this quantity had never been asked for on.
	///
	/// The measured branch is the LARGEST element diameter, which is what the
	/// adaptive path already uses and is the right number on a graded mesh --
	/// the coarse part needs the long search and the fine part is not harmed by
	/// being given one. The built branch is left computing exactly what it
	/// always computed, bit for bit, so no existing configuration moves: a
	/// search length is a bound on where a ray may look, and widening it can
	/// change which rays succeed and therefore NumWidened().
	double backgroundCellSize( meq::MeshConfig const &config, mfem::Mesh &mesh )
	{
		if ( config.fromFile() )
		{
			double largest = 0.0;
			for ( int e = 0; e < mesh.GetNE(); ++e )
				largest = std::max( largest, meq::elementDiameter( mesh, e ) );
			return largest;
		}

		double const levels = static_cast<double>( 1 << config.refinementLevels );
		double const hR = ( config.maxRadius - config.minRadius )/( config.nR*levels );
		double const hZ = ( config.zMax - config.zMin )/( config.nZ*levels );
		return std::max( hR, hZ );
	}

	Subdomain buildSubdomain( mfem::Mesh &background,
	                          meq::LevelSet const &levelSet,
	                          double h )
	{
		// extra_refine = 1: the vertex test alone is exact only where Omega is
		// convex, and a flux surface with triangularity is not obviously so.
		mfem::Array<int> marker;
		// meq::markingOffset() RATHER THAN ZERO: at zero the set the marking
		// decides on is exactly the set round-off cannot decide, and a vertex of
		// Gamma_h landing ON Gamma gives mfem::VertexConePath a zero-length
		// path. Exactly 0.0 in double, so D_h is unchanged there. See Sampler.hpp.
		// THREADED, on the promise that the level set is reentrant:
		// meq::BoundaryShape::levelSet() is const and holds no mutable or
		// static state. MFEM threads it only with no Device configured, which
		// the driver guarantees for setup by configuring the Device after it.
		int const inside = mfem::MarkLevelSetSubdomain(
			background, levelSet.value, meq::markingOffset( 1.0, 1.5 ), marker, 1, true );
		if ( inside == 0 )
			throw std::runtime_error(
				"[boundary.shape] encloses no background element. The mesh is too "
				"coarse for the surface, or the surface lies outside the [mesh] box" );

		// THE CUT'S MARKING IS SCRATCH AND THE MATERIAL ATTRIBUTES ARE NOT, SO
		// THE ORIGINALS ARE SAVED ACROSS IT. A `.msh` carries the regions it was
		// built with -- halfdisc.py writes the conductors as 10 + i and the
		// limiter's interior as 20 -- and overwriting every element with 1 or 2
		// to select the subdomain destroys them before SubMesh copies anything.
		// Measured, that is not cosmetic: [boundary.limiter] SurfaceAttribute
		// refused a mesh that plainly carried attribute 20, because by the time
		// the solver saw the mesh it did not.
		//
		// The background is restored as well as the child, because an adaptive
		// run cuts it again on the next cycle and would otherwise be cutting a
		// mesh whose regions this function had already erased.
		std::vector<int> const originalAttribute = [ &background ]
		{
			std::vector<int> saved( static_cast<std::size_t>( background.GetNE() ) );
			for ( int e = 0; e < background.GetNE(); ++e )
				saved[ static_cast<std::size_t>( e ) ] = background.GetAttribute( e );
			return saved;
		}();

		for ( int e = 0; e < background.GetNE(); ++e )
			background.SetAttribute( e, marker[ e ] ? 1 : 2 );
		background.SetAttributes();

		// The parent's largest boundary attribute, taken BEFORE the cut, because
		// it is what tells a generated attribute from an inherited one below.
		int const parentBoundaryMax = background.bdr_attributes.Size() > 0
			? background.bdr_attributes.Max() : 0;

		mfem::Array<int> domainAttribute( 1 );
		domainAttribute[ 0 ] = 1;

		Subdomain subdomain;
		subdomain.mesh = std::make_unique<mfem::SubMesh>(
			mfem::SubMesh::CreateFromDomain( background, domainAttribute ) );

		// Put the material attributes back, on both meshes. The child takes its
		// parent's through the element map SubMesh keeps for exactly this kind
		// of question.
		{
			mfem::Array<int> const &parent =
				subdomain.mesh->GetParentElementIDMap();
			for ( int e = 0; e < subdomain.mesh->GetNE(); ++e )
				subdomain.mesh->SetAttribute(
					e, originalAttribute[
					       static_cast<std::size_t>( parent[ e ] ) ] );
			subdomain.mesh->SetAttributes();

			for ( int e = 0; e < background.GetNE(); ++e )
				background.SetAttribute(
					e, originalAttribute[ static_cast<std::size_t>( e ) ] );
			background.SetAttributes();
		}

		// SubMesh gives the boundary it had to generate ONE new attribute, one
		// past whatever the parent already used, and leaves inherited boundary
		// with the attribute it already had. So Gamma_h is the generated one and
		// it is the largest.
		//
		// INHERITED BOUNDARY IS LEGITIMATE AND THIS USED TO REFUSE IT, WHICH IS
		// THE SAME RELAXATION meq::AdaptiveDomain NEEDED AND FOR THE SAME
		// GEOMETRY. The guard required EXACTLY ONE attribute -- Omega strictly
		// inside the box -- which every [boundary.shape] run satisfies and
		// [boundary.exterior] never can: the half-disc's flat side IS the box's
		// R = 0 edge, deliberately, because the exterior expansion is valid only
		// on a semicircle centred on the axis. That edge is the AXIS. It is
		// ordinary fitted boundary, it wants no transfer, and every Gegenbauer
		// mode vanishes on it identically.
		//
		// What has to hold is that SOME boundary was generated -- that there is a
		// Gamma_h to transfer to at all -- and that is what is checked now. A
		// domain aligned with the box on every side generates nothing, leaving
		// the largest attribute inherited and gammaH naming a fitted edge, which
		// is the failure this guard exists to prevent.
		subdomain.gammaH = subdomain.mesh->bdr_attributes.Max();
		if ( subdomain.gammaH <= parentBoundaryMax )
			throw std::runtime_error(
				"no boundary was generated when cutting the subdomain, so Omega is "
				"aligned with the [mesh] box everywhere and there is no Gamma_h to "
				"transfer to" );

		// Six h of search. The paths are about 1.3 h long, so this is a factor of
		// four of slack. VertexConePath is the family Cockburn and Solano analyse,
		// and it widens rather than failing when a ray finds no root -- which is
		// why the count is reported rather than ignored.
		// Threaded on the same promise as the marking above; the arguments
		// between are VertexConePath's defaults.
		subdomain.path = std::make_unique<mfem::VertexConePath>(
			*subdomain.mesh, subdomain.gammaH, levelSet.value, 6.0*h,
			16, 3, 32, 1e-13, 100, false, true );
		// The endpoints' derivative in closed form, so the extension's sweeps
		// difference nothing (meq::LevelSet).
		subdomain.path->SetLevelSetGradient( levelSet.gradient );
		subdomain.widened = subdomain.path->NumWidened();

		subdomain.gammaHMarker.SetSize( subdomain.gammaH );
		subdomain.gammaHMarker = 0;
		subdomain.gammaHMarker[ subdomain.gammaH - 1 ] = 1;
		return subdomain;
	}

	/// The marking step, GS-2 section 3.2. Doerfler is what the convergence
	/// analysis of Cockburn, Nochetto and Zhang assumes and is the default;
	/// maximum is what GS-2's own experiments used, at gamma = 0.3, and its
	/// analysis for HDG is still open. The two respond to gamma in OPPOSITE
	/// directions -- see meq::markMaximum -- which is why the configuration names
	/// the strategy rather than inferring it from the value.
	void markElements( meq::MarkingStrategy strategy, double theta,
	                   mfem::Vector const &local, mfem::Array<int> &marked )
	{
		if ( strategy == meq::MarkingStrategy::Doerfler )
			meq::markDoerfler( local, theta, marked );
		else
			meq::markMaximum( local, theta, marked );
	}

	/*
	 * THE ONE-SHOT MARKING, ADAPTIVE-SESSION-PLAN.md section 3.3. The label
	 * term is e_K = c h_K max |[F]|/( k R |B| ) on an element a label cuts,
	 * so the elements a refinement makes of a cut element that the label
	 * still cuts carry e_K ( h/h_K )^p, p = [adaptivity] LabelRate (1, the
	 * term's own form). Those are refined again, before any solve, while
	 * that prediction exceeds the threshold. Which of them the label cuts is
	 * read off the solved answer: the element's level-set field (the cut
	 * rule's, the total flux) is a polynomial on the original element, and
	 * each new element is mapped into the original's reference coordinates
	 * through MFEM's refinement embeddings and sampled there for a sign
	 * change about the label's level. One solve then follows where Doerfler
	 * would take one per halving.
	 */
	/// One element the label term marked, as the one-shot marking reads it
	/// after the solver has gone.
	struct LabelOrigin
	{
		int element = -1;
		/// e_K and h_K.
		double estimate = 0.0;
		double diameter = 0.0;
		/// The label's level in the field below: the field at the cut rule's
		/// surface points, averaged.
		double level = 0.0;
		/// The cut rule's field on the element (GradShafranovSolver::
		/// cutRuleField()), in the potential's basis.
		std::vector<mfem::real_t> field;
	};

	/// The elements whose label term exceeds @a threshold by more than one
	/// refinement's worth at @a rate, with what the one-shot marking needs of
	/// each. Threaded over the candidates, compacted in element order.
	std::vector<LabelOrigin> labelOrigins( meq::GradShafranovSolver &solver, mfem::Mesh &mesh,
	                                       mfem::Vector const &label, double threshold, double rate )
	{
		std::vector<int> candidates;
		for ( int e = 0; e < label.Size(); ++e )
			if ( label( e ) > threshold*std::pow( 2.0, rate ) )
				candidates.push_back( e );
		std::vector<LabelOrigin> found( candidates.size() );
		std::vector<char> valid( candidates.size(), 0 );
		MEQ_OMP( parallel for schedule( dynamic, 8 ) if ( meq::hostLoopsAreSafe() ) )
		for ( std::size_t i = 0; i < candidates.size(); ++i )
		{
			int const e = candidates[ i ];
			mfem::Array<int> dofs;
			mfem::DofTransformation dofTransformation;
			solver.potentialSpace().GetElementVDofs( e, dofs, dofTransformation );
			mfem::GridFunction const &solved = solver.potential();
			mfem::Vector elfun( dofs.Size() );
			for ( int j = 0; j < dofs.Size(); ++j )
				elfun( j ) = solved( dofs[ j ] );
			meq::CutQuadrature< mfem::real_t > cut;
			if ( !solver.cutRuleAt( e, elfun, cut ) || cut.surface.empty() )
				continue;
			mfem::Vector const field = solver.cutRuleField( e, elfun );
			mfem::FiniteElement const &element = *solver.potentialSpace().GetFE( e );
			mfem::Vector shape( element.GetDof() );
			mfem::IntegrationPoint at;
			double level = 0.0;
			for ( auto const &s : cut.surface )
			{
				at.Set2( s.x, s.y );
				element.CalcShape( at, shape );
				level += shape*field;
			}
			LabelOrigin &origin = found[ i ];
			origin.element = e;
			origin.estimate = label( e );
			origin.diameter = meq::elementDiameter( mesh, e );
			origin.level = level/static_cast<double>( cut.surface.size() );
			origin.field.assign( field.GetData(), field.GetData() + field.Size() );
			valid[ i ] = 1;
		}
		std::vector<LabelOrigin> origins;
		for ( std::size_t i = 0; i < found.size(); ++i )
			if ( valid[ i ] )
				origins.push_back( std::move( found[ i ] ) );
		return origins;
	}

	/// How the one-shot marking reaches the meshes: the mesh refinement
	/// refines (the solve's own on the fitted path, AdaptiveDomain's
	/// background on the curved), the mesh solved on, the refinement mesh's
	/// element under a solve element, and the refinement itself, of solve
	/// elements.
	struct RefinementPath
	{
		std::function<mfem::Mesh const &()> refinementMesh;
		std::function<mfem::Mesh &()> solveMesh;
		std::function<int( int )> refinementElement;
		std::function<void( mfem::Array<int> const & )> refine;
	};

	/// The one-shot marking's further passes, the mesh just refined once from
	/// the one @a origins were read on (their elements in the refinement
	/// mesh's numbering): at most @a passes more, each refining every element
	/// a label cuts whose predicted term exceeds @a threshold. @a element is
	/// the potential's element on a triangle, from a collection that
	/// outlives the solver. Returns the passes taken and adds the elements
	/// they refined to @a refined. Conforming triangles only: anything else
	/// takes no pass.
	int refineAlongLabels( RefinementPath const &path, std::vector<LabelOrigin> const &origins,
	                       mfem::FiniteElement const &element, double threshold, double rate,
	                       int passes, int &refined )
	{
		if ( origins.empty() || passes <= 0 )
			return 0;
		{
			mfem::Mesh const &mesh = path.refinementMesh();
			if ( mesh.Nonconforming() || mesh.Dimension() != 2 )
				return 0;
			for ( int e = 0; e < mesh.GetNE(); ++e )
				if ( mesh.GetElementGeometry( e ) != mfem::Geometry::TRIANGLE )
					return 0;
		}

		/// Per element of the refinement mesh before its last refinement: its
		/// origin (an index into origins, or -1) and its vertices in the
		/// origin's reference coordinates. Before the first pass that mesh is
		/// the one the origins were read on, whose elements are the origins.
		std::vector<int> originOf;
		std::vector< std::array<double, 6> > vertices;
		{
			int largest = 0;
			for ( LabelOrigin const &o : origins )
				largest = std::max( largest, o.element + 1 );
			originOf.assign( static_cast<std::size_t>( largest ), -1 );
			vertices.assign( static_cast<std::size_t>( largest ), { 0.0, 0.0, 1.0, 0.0, 0.0, 1.0 } );
			for ( std::size_t o = 0; o < origins.size(); ++o )
				originOf[ static_cast<std::size_t>( origins[ o ].element ) ] = static_cast<int>( o );
		}

		// The lattice each new element is sampled on: degree k + 1 in its own
		// reference coordinates, a degree past the field's.
		int const lattice = element.GetOrder() + 1;
		bool const threaded = meq::hostLoopsAreSafe();
		int taken = 0;
		for ( int pass = 0; pass < passes; ++pass )
		{
			// Each element of the refinement mesh traced to its origin.
			mfem::Mesh const &fine = path.refinementMesh();
			mfem::CoarseFineTransformations const &transforms = fine.GetRefinementTransforms();
			int const count = fine.GetNE();
			std::vector<int> nextOrigin( static_cast<std::size_t>( count ), -1 );
			std::vector< std::array<double, 6> > nextVertices( static_cast<std::size_t>( count ) );
			mfem::DenseMatrixStack const &matrices = transforms.point_matrices[ mfem::Geometry::TRIANGLE ];
			MEQ_OMP( parallel for schedule( dynamic, 256 ) if ( threaded ) )
			for ( int e = 0; e < count; ++e )
			{
				mfem::Embedding const &embedding = transforms.embeddings[ e ];
				int const parent = embedding.parent;
				if ( parent < 0 || static_cast<std::size_t>( parent ) >= originOf.size() )
					continue;
				int const o = originOf[ static_cast<std::size_t>( parent ) ];
				if ( o < 0 )
					continue;
				std::array<double, 6> const &p = vertices[ static_cast<std::size_t>( parent ) ];
				// The overload with a buffer of its own: the other returns one
				// view the stack shares, which threads would race on.
				mfem::DenseMatrix childBuffer;
				mfem::DenseMatrix const &child = matrices( embedding.matrix, childBuffer );
				std::array<double, 6> &v = nextVertices[ static_cast<std::size_t>( e ) ];
				for ( int j = 0; j < 3; ++j )
				{
					double const xi = child( 0, j );
					double const eta = child( 1, j );
					v[ 2*j ] = p[ 0 ] + ( p[ 2 ] - p[ 0 ] )*xi + ( p[ 4 ] - p[ 0 ] )*eta;
					v[ 2*j + 1 ] = p[ 1 ] + ( p[ 3 ] - p[ 1 ] )*xi + ( p[ 5 ] - p[ 1 ] )*eta;
				}
				nextOrigin[ static_cast<std::size_t>( e ) ] = o;
			}

			// Each solve element the label still cuts, above the threshold.
			mfem::Mesh &solve = path.solveMesh();
			int const solveCount = solve.GetNE();
			std::vector<char> mark( static_cast<std::size_t>( solveCount ), 0 );
			MEQ_OMP( parallel for schedule( dynamic, 256 ) if ( threaded ) )
			for ( int e = 0; e < solveCount; ++e )
			{
				int const r = path.refinementElement( e );
				if ( r < 0 || r >= count )
					continue;
				int const o = nextOrigin[ static_cast<std::size_t>( r ) ];
				if ( o < 0 )
					continue;
				LabelOrigin const &origin = origins[ static_cast<std::size_t>( o ) ];
				double const predicted = origin.estimate
				                         *std::pow( meq::elementDiameter( solve, e )/origin.diameter, rate );
				if ( !( predicted > threshold ) )
					continue;
				std::array<double, 6> const &v = nextVertices[ static_cast<std::size_t>( r ) ];
				mfem::Vector shape( element.GetDof() );
				mfem::Vector const field( const_cast<mfem::real_t *>( origin.field.data() ),
				                          static_cast<int>( origin.field.size() ) );
				mfem::IntegrationPoint at;
				bool below = false;
				bool above = false;
				for ( int a = 0; a <= lattice && !( below && above ); ++a )
					for ( int b = 0; a + b <= lattice; ++b )
					{
						double const s = static_cast<double>( a )/lattice;
						double const t = static_cast<double>( b )/lattice;
						at.Set2( v[ 0 ] + ( v[ 2 ] - v[ 0 ] )*s + ( v[ 4 ] - v[ 0 ] )*t,
						         v[ 1 ] + ( v[ 3 ] - v[ 1 ] )*s + ( v[ 5 ] - v[ 1 ] )*t );
						element.CalcShape( at, shape );
						double const side = shape*field - origin.level;
						below = below || side <= 0.0;
						above = above || side >= 0.0;
					}
				mark[ static_cast<std::size_t>( e ) ] = below && above;
			}
			mfem::Array<int> marked;
			for ( int e = 0; e < solveCount; ++e )
				if ( mark[ static_cast<std::size_t>( e ) ] )
					marked.Append( e );
			if ( marked.Size() == 0 )
				break;
			path.refine( marked );
			refined += marked.Size();
			++taken;
			originOf.swap( nextOrigin );
			vertices.swap( nextVertices );
		}
		return taken;
	}

	/// One turn of the loop, kept for the report at the end.
	struct Cycle
	{
		int elements;
		int traceDofs;
		int marked;
		int widened;
		double eta;
		int iterations;
		bool globalised;
		/// WHICH RUNG OF THE REACTIVE LADDER PRODUCED THIS CYCLE'S ANSWER.
		///
		/// A name and not just the bool beside it, because there are now two
		/// fallbacks and they are different things: the bordered one keeps the
		/// border and changes the field block's linearisation, the unbordered
		/// one changes where the iterate is. CLAUDE.md's rule is that a run must
		/// say which rung answered, and MEASUREMENTS.md M-26 is why -- three
		/// solve routes reaching discrete solutions 9.4% apart, all converged.
		/// A reader cannot tell that hazard from a converged equilibrium unless
		/// the route is on the record.
		///
		/// A string literal, so it is never owned and never dangles.
		char const *rung = "newton";
		/// The label term's largest e_K on this cycle's answer
		/// (meq::ResidualEstimator::labelEstimate()), and how many elements it
		/// marked beside eta's.
		double label = -1.0;
		int labelMarked = 0;
		/// The interior's share of the served-slot estimate, in [accuracy]
		/// Target's units (StateEstimate::interior).
		double interiorEstimate = -1.0;
		/// The one-shot marking's further refinement passes before the next
		/// solve, and the elements they refined (ADAPTIVE-SESSION-PLAN.md
		/// section 3.3).
		int oneShotPasses = 0;
		int oneShotRefined = 0;
	};

	/// The parenthetical the converged line carries when a fallback rung
	/// answered, as a pointer into a static buffer -- one summary line is
	/// printed per run, so there is never a second live caller.
	char const *viaRung( Cycle const &cycle )
	{
		static char text[ 64 ];
		std::snprintf( text, sizeof text, " (via %s)", cycle.rung );
		return text;
	}

	/// The residual history, in the shape CLAUDE.md records. It is the
	/// diagnostic that separates a wrong Jacobian from a hard problem -- a run
	/// that grinds down linearly means the two disagree -- and it costs nothing.
	void reportResiduals( std::vector<double> const &residuals )
	{
		if ( residuals.empty() )
			return;

		std::printf( "\n   it            ||r||    ||r||/||r_0||    order\n" );
		double const first = residuals.front();
		for ( std::size_t i = 0; i < residuals.size(); ++i )
		{
			std::printf( "  %3zu     %12.6e     %12.6e", i, residuals[ i ],
			             first > 0.0 ? residuals[ i ]/first : 0.0 );

			// Observed order needs three points, and is meaningless once the
			// residual is at the round-off floor.
			if ( i >= 2 && residuals[ i ] > 0.0 && residuals[ i-1 ] > 0.0
			     && residuals[ i-2 ] > 0.0 && residuals[ i ] > 1.0e-14 )
			{
				double const a = std::log( residuals[ i ]/residuals[ i-1 ] );
				double const b = std::log( residuals[ i-1 ]/residuals[ i-2 ] );
				if ( std::abs( b ) > 1.0e-14 )
					std::printf( "    %5.3f", a/b );
				else
					std::printf( "        -" );
			}
			else
			{
				std::printf( "        -" );
			}
			std::printf( "\n" );
		}
		std::printf( "\n" );
	}

	/**
	 * WHAT EACH ELEMENT IS MADE OF, AS A COUNT: ER-0's driver half, from
	 * GradShafranovSolver::elementMaterials() and nothing re-derived here. The same record is what the `.nc` carries.
	 *
	 * Two things are worth a warning and neither is a refusal. A FAULT is
	 * plasma current inside a conductor at some quadrature point -- the
	 * fractions keep it, and the count says where to look. A MIXED cell holds
	 * plasma and copper without sharing a point, which a mesh aligned to the
	 * copper would split, so the warning names the key that does.
	 */
	void reportRegions( meq::ElementMaterials const &record )
	{
		using meq::ElementRegion;
		std::printf( "     regions: %d vacuum, %d plasma, %d coil, %d plasma_boundary, "
		             "%d conductor_boundary, %d mixed; %d faults\n",
		             record.regionCount( ElementRegion::Vacuum ),
		             record.regionCount( ElementRegion::Plasma ),
		             record.regionCount( ElementRegion::Coil ),
		             record.regionCount( ElementRegion::PlasmaBoundary ),
		             record.regionCount( ElementRegion::ConductorBoundary ),
		             record.regionCount( ElementRegion::Mixed ), record.faults );

		if ( record.faults > 0 )
		{
			std::fflush( stdout );
			std::fprintf( stderr,
				"MEQ: warning: %d elements carry PLASMA CURRENT INSIDE A CONDUCTOR\n"
				"     at one or more quadrature points. The plasma's support reaches\n"
				"     the copper of a [[coils]] block: look at the labels, at\n"
				"     [source] ConfineToPlasma, and at where the coils are.\n",
				record.faults );
		}
		int mixed = 0;
		for ( int e = 0; e < record.elementCount(); ++e )
			if ( record.region[ static_cast<std::size_t>( e ) ] == ElementRegion::Mixed
			     && !record.faulted[ static_cast<std::size_t>( e ) ]
			     && record.plasmaFraction[ static_cast<std::size_t>( e ) ] > 0.0 )
				++mixed;
		if ( mixed > 0 )
		{
			std::fflush( stdout );
			std::fprintf( stderr,
				"MEQ: warning: %d elements hold plasma and a conductor without a\n"
				"     fault -- a plasma boundary crossing the vacuum part of a cell\n"
				"     the copper also cuts. [mesh.generate] AlignConductors = true\n"
				"     splits those cells along the conductor's edges.\n",
				mixed );
		}
	}

	/**
	 * WHAT THE LINE SEARCH ACTUALLY WEIGHED, per bordered Newton iteration.
	 *
	 * reportResiduals() above prints || ( R, gamma G ) || as one number, and one
	 * number cannot say WHICH of six kinds of constraint carries it. These are
	 * augmentedNorm()'s own terms with their weights applied, so a column that
	 * dominates is a column the Armijo test is really deciding on -- and `gamma`
	 * was derived from psi_ax's column alone.
	 *
	 * `damp` is the step length finally taken and `n` the halvings it cost: a
	 * full Newton step reads 1.00e+00 at n = 1, and 1/8 or below means the
	 * direction is being REJECTED rather than the problem being hard. `A` is
	 * `NO` when Armijo refused and the fallback to the least-bad damping took a
	 * non-improving step, which is how the residual rises from one row to the
	 * next. `cos` is BorderStep::residualCollinearity, this iterate's field
	 * residual against the previous one's. A `damp` below 1/64 is a CRAWL,
	 * which GradShafranovSolver::setStallLimit() counts. `||y||` is the field
	 * direction, whose finiteness nothing checked.
	 *
	 * IT IS PRINTED ON FAILURE TOO, which is the point: the run that needs it is
	 * the one that did not converge.
	 */
	void reportBorderSteps( meq::GradShafranovSolver const *solver )
	{
		if ( !solver || solver->borderSteps().empty() )
			return;

		std::printf( "\n   it     ||r||    g*axis     g*bnd     g*Ip"
		             "   g*ext    g*xpt    g*targ      damp  n   A       cos       ||y||"
		             "        X-point\n" );
		auto const &steps = solver->borderSteps();
		for ( std::size_t i = 0; i < steps.size(); ++i )
		{
			meq::GradShafranovSolver::BorderStep const &b = steps[ i ];
			std::printf( "  %3zu  %9.3e %9.2e %9.2e %9.2e %8.1e %8.1e %8.1e"
			             "  %8.2e %2d %4s  %8.5f  %10.3e  ( %7.4f, %7.4f )%s\n",
			             i, b.fieldNorm, b.axis, b.boundary, b.current,
			             b.exterior, b.xPoint, b.targets, b.damping, b.trials,
			             b.armijo ? "yes" : "NO", b.residualCollinearity,
			             b.directionNorm,
			             b.xR, b.xZ,
			             b.directionFinite ? "" : "  <- DIRECTION NOT FINITE" );
		}
		std::printf( "\n" );

		// WHAT THE REJECTED TRIALS SAID. A trial that throws is rejected and
		// halved, and the reason -- the X-point leaving the mesh, the cap, the
		// support emptying, psi_ax through zero -- is what tells one failure
		// from another. Without it the benchmark's B read as a fatal step when
		// it is an X-point excursion.
		bool anyThrew = false;
		for ( std::size_t i = 0; i < steps.size(); ++i )
		{
			meq::GradShafranovSolver::BorderStep const &b = steps[ i ];
			if ( b.trialsThrew == 0 )
				continue;
			if ( !anyThrew )
				std::printf( "   trials that threw, and the last reason each step gave\n" );
			anyThrew = true;
			std::printf( "  %3zu  %2d of %2d  %s\n", i, b.trialsThrew, b.trials,
			             b.lastTrialThrow.substr( 0, 160 ).c_str() );
		}
		if ( anyThrew )
			std::printf( "\n" );

		/*
		 * THE TRIAL LADDER, WHICH IS WHAT SAYS WHETHER THE DIRECTION OR THE
		 * MERIT IS AT FAULT.
		 *
		 * `damp` and `n` above report that a step was halved nine times and
		 * cannot report why, and the two reasons want opposite repairs. The
		 * ratio printed here is the full step's merit against the iterate's
		 * own: NEAR ONE means the direction was nearly acceptable and a
		 * reweighting of the merit would have taken it, and LARGE means the
		 * direction is genuinely bad and reweighting cannot help.
		 */
		bool any = false;
		for ( auto const &b : solver->borderSteps() )
			if ( b.trials > 2 )
				any = true;
		if ( !any )
			return;

		std::printf( "   the line search's trial ladder, where it halved more "
		             "than twice\n" );
		std::printf( "   %3s %11s %11s %9s %s\n", "it", "merit now",
		             "full step", "ratio", "... then each halving" );
		for ( std::size_t i = 0; i < steps.size(); ++i )
		{
			meq::GradShafranovSolver::BorderStep const &b = steps[ i ];
			if ( b.trials <= 2 || b.trialNorms.empty() )
				continue;
			double const full = b.trialNorms.front();
			std::printf( "   %3zu %11.4e %11.4e %9.3g  ", i, b.norm, full,
			             b.norm > 0.0 ? full/b.norm
			                          : std::numeric_limits<double>::infinity() );
			for ( std::size_t t = 1; t < b.trialNorms.size() && t < 11; ++t )
				std::printf( "%s%.3e", t > 1 ? " " : "", b.trialNorms[ t ] );
			std::printf( "\n" );

			// AND WHERE THE SADDLE WAS FOUND AT EACH OF THOSE TRIALS. The step
			// halves, so a SMOOTH residual moves the located point by half as
			// much each time and the sequence converges geometrically on the
			// iterate's own. A jump is the line search searching a function
			// that is not continuous along its ray.
			// THE FIELD BLOCK ALONE, against the exact-Newton prediction
			// ( 1 - a )|| R_0 ||. Its deviation must be O( a^2 ) -- a ratio
			// tending to 4 -- if the direction really is -J^-1 R. The augmented
			// merit cannot say this: it carries constraints re-located at every
			// trial, which nothing linearises.
			if ( b.trialFieldNorms.size() == b.trialNorms.size()
			     && b.fieldNorm > 0.0 )
			{
				std::printf( "       ||r|| dev:" );
				double previous = 0.0;
				double alpha = 1.0;
				for ( std::size_t t = 0; t < b.trialFieldNorms.size()
				                         && t < 11; ++t, alpha *= 0.5 )
				{
					double const d = b.trialFieldNorms[ t ]
					                 - ( 1.0 - alpha )*b.fieldNorm;
					std::printf( " %.2e", d );
					if ( t > 0 && d != 0.0 )
						std::printf( "[%.2f]", previous/d );
					previous = d;
				}
				std::printf( "\n" );
			}

			// AND THE psi_bnd CONSTRAINT AT THOSE SAME TRIALS, with the element
			// the X-point was found in. The coordinates halve smoothly; if this
			// does NOT, a point evaluation of an L2 field has jumped across a
			// face and the merit carries a discontinuity nothing linearises.
			if ( b.trialBoundaryConstraint.size() == b.trialNorms.size() )
			{
				std::printf( "       psi_bnd con:" );
				for ( std::size_t t = 0; t < b.trialBoundaryConstraint.size()
				                         && t < 11; ++t )
					std::printf( " %+.3e/e%d", b.trialBoundaryConstraint[ t ],
					             t < b.trialXElement.size()
					             ? b.trialXElement[ t ] : -1 );
				std::printf( "\n" );
			}

			if ( b.trialXR.size() == b.trialNorms.size() )
			{
				std::printf( "       X at each trial:" );
				for ( std::size_t t = 0; t < b.trialXR.size() && t < 11; ++t )
					std::printf( " (%.4f,%.4f)", b.trialXR[ t ],
					             b.trialXZ[ t ] );
				std::printf( "\n" );
			}
		}
		/*
		 * AND THE BORDER'S OWN CONDITIONING, WHICH IS WHAT THE MERIT'S WEIGHTS
		 * ARE GUESSING AT.
		 *
		 * The reduced border matrix S is the sensitivity of each constraint to
		 * each border unknown with the field eliminated, and its ROWS carry the
		 * units of the constraints they belong to. A merit weighting row i by
		 * 1/|| S_i || would make a unit of residual in each row mean a
		 * comparable error in the unknowns; MEQ weights the axis, boundary,
		 * current and exterior rows by gamma and the X-point's two by
		 * gamma*xScale, so || S_axis || / || S_xpoint || is what xScale OUGHT
		 * to be. Printed beside what it IS.
		 */
		// THE FIRST STEP AND THE LAST, because `xScale` is FROZEN at the first
		// iterate while S is re-formed every step: a ratio taken at convergence
		// need not be the one the line search wanted at iteration 15.
		std::printf( "   the border's reduced matrix S -- row 2-norms, axis "
		             "first\n" );
		for ( std::size_t k = 0; k < steps.size(); ++k )
		{
			if ( steps[ k ].schurRowNorms.empty() )
				continue;
			if ( k != 0 && k + 1 != steps.size() )
				continue;
			std::printf( "   %-5s cond_1 %10.3e   rows", k ? "last" : "first",
			             steps[ k ].schurCondition );
			for ( std::size_t i = 0; i < steps[ k ].schurRowNorms.size()
			                         && i < 8; ++i )
				std::printf( " %.3e", steps[ k ].schurRowNorms[ i ] );
			std::printf( "%s\n",
			             steps[ k ].schurRowNorms.size() > 8 ? " ..." : "" );
		}

		std::printf( "\n" );
	}
}

namespace
{
	/**
	 * body( i ) for every i in [ 0, count ), shared out over threads: each
	 * call writes its own entries and nothing else, so the bits do not move
	 * with the thread count. The first failure in index order is rethrown,
	 * as a serial loop's would be. For host loops that touch no mfem object
	 * (Threading.hpp's hazards are mfem's), so plain OpenMP.
	 */
	template <typename Body>
	void forEachIndex( std::size_t count, Body const &body )
	{
		std::vector<std::exception_ptr> failed( count );
#ifdef _OPENMP
		#pragma omp parallel for schedule( dynamic, 1 )
#endif
		for ( std::size_t i = 0; i < count; ++i )
		{
			try
			{
				body( i );
			}
			catch ( ... )
			{
				failed[ i ] = std::current_exception();
			}
		}
		for ( std::exception_ptr const &failure : failed )
			if ( failure )
				std::rethrow_exception( failure );
	}

	/// BS-5's cap on the retry rung, as a fraction of `[boundary.exterior]
	/// Radius`. MEASUREMENTS.md M-247 measured 0.03, 0.05 and 0.10 to give the
	/// same answers on all fourteen cold configurations and 0.25 to close
	/// nothing, so this sits in the middle of the range that works rather than
	/// at either end of it. Not a key: it is a branch control.
	constexpr double xPointRelocationFraction = 0.05;

	/// Consecutive crawls -- steps below 1/64 of the Newton step -- after which
	/// the first attempt gives up for the retry rung, and at which a converged
	/// answer's report warns. Eight of them move the iterate less than an
	/// eighth of one Newton step; GradShafranovSolver::setStallLimit().
	constexpr int crawlWarning = 8;

	/// The driver's two clocks, wall and process CPU, at namespace scope
	/// because every phase reads them.
	auto const elapsedSince = []( std::chrono::steady_clock::time_point from )
	{
		return std::chrono::duration<double>(
			std::chrono::steady_clock::now() - from ).count();
	};
	/*
	 * AND THE PROCESS'S CPU CLOCK BESIDE THE WALL ONE, at the same phase
	 * boundaries, so `cpu/wall` is the mean number of cores each phase used.
	 * That is the question `--profile` gets asked -- is this threaded -- and
	 * without it the answer needs two runs at different thread counts.
	 * It counts barrier spin; see GradShafranovSolver::StepProfile.
	 */
	auto const cpuNow = []()
	{
		timespec now = {};
		if ( clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &now ) != 0 )
			return 0.0;
		return static_cast<double>( now.tv_sec )
		       + 1.0e-9*static_cast<double>( now.tv_nsec );
	};

	using AM = meq::GradShafranovSolver::AssemblyMode;
	using TS = meq::GradShafranovSolver::TraceSolver;
	using LFM = meq::GradShafranovSolver::LocalFactorMode;

	/// What a phase returns when the run goes on to the next one: not an
	/// exit code, so no phase can mean it by accident.
	constexpr int nextPhase = -1;

	/// An exit from inside a lambda the phases call, where `return` would
	/// return from the lambda. NOT a std::exception, so no catch in the
	/// phases translates it into another code on its way to execute().
	struct RunExit
	{
		int code;
	};
}

/*
 * THE RUN'S STATE: main()'s locals, as they were, in the order they were
 * declared, so they are destroyed in the order main() destroyed them.
 */
struct meq::Run::Impl
{
	explicit Impl( RunOptions const &options )
		: mirrorDecisions( options.mirrorDecisions ),
		  argument( options.configPath ),
		  configText( options.configText ),
		  baseDirectory( options.baseDirectory ),
		  profiles( options.profiles ),
		  bandProfiles( options.bandProfiles ),
		  restartFrom( options.restartFrom ),
		  opening( options.opening ),
		  heldCrossing( options.heldCrossing ),
		  version( options.version ),
		  deviceName( options.deviceName ),
		  deviceGiven( options.deviceGiven ),
		  meshReady( options.meshReady ),
		  wantProfile( options.wantProfile ),
		  wantTraceSolverStats( options.wantTraceSolverStats ),
		  traceRefinementCap( options.traceRefinementCap ),
		  traceSolverReproducible( options.traceSolverReproducible ),
		  qIterationCap( options.qIterationCap ),
		  sourceQuadratureExtraOrder( options.sourceQuadratureExtraOrder ),
		  wantGridFunctions( options.wantGridFunctions ),
		  wantVtk( options.wantVtk )
	{
	}

	int configure();
	int setUp();
	int solve();

	/*
	 * THE MARGIN THIS RUN'S TAU FOLLOWS THE REACTION BY, or 0 for a fixed tau.
	 * The file's TauFollowsReaction where it gives one. Absent, the HOST'S
	 * DEFAULT is the following tau at DiscretisationConfig::
	 * defaultTauFollowsReaction, and a fixed tau wherever the file fixes tau
	 * (Tau, TauScaling or TauFloorRadius), under --device (any, cpu included,
	 * so a parity run compares one discretisation: the following tau's
	 * border columns, the reconstruction and its tangent and a rotating
	 * source's residual are host loops, DEVICE-PLAN.md section 8) and beside a
	 * Solov'ev source (no reaction) and a held plasma's (no d2F/dpsi2). A q-driven run takes it too: its
	 * tangents' psi* carry tau's derivative (MEASUREMENTS.md M-575). A fixed
	 * tau's answer is checked against
	 * the element fold criterion and refused past it (MEASUREMENTS.md M-560).
	 */
	double followingTheta() const;
	int write();

	// ---- the session: Run::resolve() and Run::snapshot() ----------------
	void buildSources();
	/// The contents and angular momentum @a input states into
	/// contentsInForce and angularMomentumInForce, or nothing where it
	/// states none; throws std::invalid_argument on a partial statement.
	void takeContents( meq::SessionInput const &input );
	/// The held plasma @a input states into force, or the one in force kept
	/// where it states none; a content stated in its place ends it. Throws
	/// std::invalid_argument for a table stated beside one.
	void takeHeld( meq::SessionInput const &input );
	/// The held plasma's source, its pressure tabulated at heldStart unless
	/// heldPressure is already the input's, the species' masses and charges
	/// @a tables'. Throws std::invalid_argument.
	std::shared_ptr<meq::PressureSource> buildHeldSource( meq::RotatingSource const &tables );
	/// The plasma a held run's grid and lines are read through, or null.
	meq::PressureSource const *heldSource() const
	{
		return heldInForce && normalised ? normalised->pressureSource() : nullptr;
	}
	/// EquilibriumSnapshot::heldLines, on the band's lines at the transport
	/// cells' nodes.
	std::vector<meq::EquilibriumSnapshot::HeldLine> readHeldLines();
	/// What a held plasma delivers on one line: each species' content, by its
	/// index, the angular momentum, and the largest residual charge.
	struct HeldDelivery
	{
		std::vector<double> content;
		double angularMomentum = 0.0;
		double residualCharge = 0.0;
		double residualChargeZ = 0.0;
	};
	HeldDelivery heldDelivery( meq::MirrorFieldLine const &line, double psiN ) const;
	/// deliverContents() of a held plasma, its contentLines and the crossings
	/// among them.
	void deliverHeldContents( meq::EquilibriumSnapshot &snapshot ) const;
	/// Those lines into the .nc, on a dimension of their own, and each limit's
	/// least margin with where it is as attributes.
	void writeHeldLines( meq::NetCDFWriter &writer );
	/// Route A's content source beside [source.extension], acting at the
	/// labels @a acts, where the tables' F jumps (definition's comment).
	std::shared_ptr<meq::ContentSource> extendContentSource( std::vector<meq::ContentSpecies> content,
	                                                         meq::ContentSystem const &system,
	                                                         meq::RotatingSource const &tables,
	                                                         std::array<bool, 2> const &acts ) const;
	/// The exact cut rule at the plasma edge, as the run takes it: the file's
	/// (a box's default), but the fixed rule wherever [source.extension]
	/// acts at a label (SMOOTH-LABEL-EXTENSION-PLAN.md SL-2).
	bool cutRuleInForce() const
	{
		return config->getDiscretisation().cutRule && !extensionActs();
	}
	/// The source rule's order above 2k, where the run sets one: the
	/// instrument's (RunOptions::sourceQuadratureExtraOrder), else
	/// [source.extension] QuadratureExtraOrder where the extension acts;
	/// empty leaves the solver's own.
	std::optional<int> sourceOrderInForce() const
	{
		if ( sourceQuadratureExtraOrder )
			return sourceQuadratureExtraOrder;
		if ( extensionActs() )
			return config->getSource().labelExtension.quadratureExtraOrder;
		return std::nullopt;
	}
	/// Where the extension can carry the plasma in Psi, from the inputs:
	/// on each side it acts, the further of the support and the label's
	/// backstop width; [ 0, 1 ] where it does not act.
	std::pair<double, double> extensionReach() const
	{
		meq::LabelExtensionOptions const reach = meq::labelExtensionOptions( config->getSource().labelExtension );
		double lower = normalised->plasmaSupportLower(), upper = normalised->plasmaSupportUpper();
		lower = lower < 0.0 ? std::min( lower, -reach.width ) : 0.0;
		upper = upper > 1.0 ? std::max( upper, 1.0 + reach.innerWidth.value_or( reach.width ) ) : 1.0;
		return { lower, upper };
	}
	/*
	 * A ROTATING BOX'S MIDPLANE GAUGE KNOTS on @a solver, for the source the
	 * run holds now: [source] MidplaneGaugeKnots over [ 0, 1 ], the solver's
	 * default where the key is absent. WHERE THE SMOOTH EXTENSION'S SUPPORT
	 * REACHES PAST THE LABELS the gauge's crossing must cover it
	 * (SMOOTH-LABEL-EXTENSION-PLAN.md section 3): the knots span the
	 * extension's reach (extensionReach()), no wider than the band's
	 * spacing, which no support the data give passes. The reach is the
	 * inputs', so a resolve whose table moves the extension's zeros keeps
	 * its knots where they were, and the crossings stay one unknown each,
	 * as the state's response reads them (route A's support is the reach
	 * already, fixed by the configuration). Not past it: the inner end lies
	 * short of the axis's Psi, where the crossing reaches R = 0 and has no
	 * slope, and a knot rounded past the reach's end can lie past the axis.
	 * Laid on a fresh solver and on a session's reused one alike.
	 */
	void layMidplaneGauge( meq::GradShafranovSolver &solver ) const
	{
		int const base = config->getSource().midplaneGaugeKnots > 0
		                 ? config->getSource().midplaneGaugeKnots
		                 : meq::GradShafranovSolver::defaultMidplaneGaugeKnots;
		solver.setMidplaneGaugeKnots( base );
		solver.setMidplaneGaugeRange( 0.0, 1.0 );
		if ( !extensionActs() )
			return;
		double const spacing = 1.0/( base - 1 );
		auto const [ lower, upper ] = extensionReach();
		int const intervals = static_cast<int>( std::ceil( ( upper - lower )/spacing - 1.0e-9 ) );
		solver.setMidplaneGaugeKnots( intervals + 1 );
		solver.setMidplaneGaugeRange( lower, upper );
	}
	/// Why this run cannot be re-solved in memory at @a incoming beside the
	/// tables it holds, as a message, or empty.
	std::string sessionRefusal( meq::SessionInput const &incoming ) const;
	/// The solved state as a snapshot, without its family.
	std::shared_ptr<meq::EquilibriumSnapshot> captureState() const;
	/// A rotating box's delivered contents and angular momentum on
	/// @a snapshot's lines (EquilibriumSnapshot::deliveredContents,
	/// deliveredAngularMomentum), and a content-driven session's lines
	/// and a held plasma's (contentLines); nothing otherwise.
	void deliverContents( meq::EquilibriumSnapshot &snapshot ) const;
	/// The bordered midplane gauge's crossing on @a snapshot's lines and
	/// its values-only lines (EquilibriumSnapshot::gaugeCrossing and
	/// gaugeCrossingPrime, and their output twins); nothing without the
	/// gauge's knots.
	void deliverGaugeCrossings( meq::EquilibriumSnapshot &snapshot ) const;
	void seedFromSession( meq::GradShafranovSolver &solverIn );
	/// A resolve, and with @a adapting an adapt: the same transaction with
	/// the mesh generation swapped too, the loop run from the opening mesh
	/// warm from the held answer, and the spare solver dropped.
	int resolve( meq::SessionInput const &input,
	             std::shared_ptr<meq::EquilibriumSnapshot const> const &warm,
	             bool adapting = false );
	/*
	 * BESIDE A BOX, THE MIRROR EXTRACTION'S DECISIONS, FROZEN FOR THE RUN
	 * (MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-1): RunOptions'
	 * mirrorDecisions, completed by the first extraction -- its lines, node
	 * count and each line's modes -- and every later extraction, a resolve's
	 * included, takes them. A run property, not a state's, so a failed
	 * resolve does not restore it: it was decided by an extraction that
	 * succeeded.
	 */
	meq::MirrorDecisions mirrorDecisions;
	/// This run's identity, which its snapshots carry, and how many solves
	/// it has completed.
	std::uint64_t const sessionId = nextSessionId();
	std::uint64_t sequence = 0;
	/// The highest sequence this run has issued: a resolve's answer takes the
	/// next, so no two states share one, a hold's reinstated one included.
	std::uint64_t issuedSequence = 0;
	/// What Run::snapshot() returns, until the next successful resolve.
	std::shared_ptr<meq::EquilibriumSnapshot const> currentSnapshot;
	/*
	 * THE MESH GENERATION (Run::adapt(), ADAPTIVE-SESSION-PLAN.md section
	 * 2.2): zero for the first solve's mesh, one more for each adapt that
	 * changed it, and that generation's mesh as MFEM's text, written once
	 * and shared by its snapshots. Both are swapped with the mesh by an
	 * adapt's transaction (HeldMesh).
	 */
	std::uint64_t generation = 0;
	mutable std::shared_ptr<std::string const> generationMesh;
	/// Whether the solve phase may refine: the run's own solve and an
	/// adapt's, never a resolve's (section 2.1: resolve() never remeshes).
	bool remesh = true;
	/// An adapt's solve: its first cycle is warm from the previous* answer,
	/// the held state on the old mesh, transferred to the opening mesh, as a
	/// later cycle of the loop is from the cycle before.
	bool adaptWarm = false;
	/// Why the last adapt failed, for its report.
	std::string adaptFailure;
	/// eta on a solved state as a cycle of the loop reads it: the residual
	/// estimator on psi*, with the transferred datum on Gamma_h and the
	/// exterior coupling where the run has them; the elements' local errors,
	/// and the transmission term's own, the boundary marking's.
	struct StateEstimate
	{
		double eta = -1.0;
		mfem::Vector local;
		mfem::Vector boundary;
		/// The label term per element and its largest, kept apart from eta.
		mfem::Vector label;
		double labelEstimate = 0.0;
		/// meq::ResidualEstimator::fieldNorm(): eta's scale.
		double fieldNorm = 0.0;
		/**
		 * THE INTERIOR'S SHARE OF THE SERVED-SLOT ESTIMATE, in [accuracy]
		 * Target's units (ADAPTIVE-SESSION-PLAN.md section 3.2): the root
		 * mean square, over the elements wholly inside the plasma and cut by
		 * no label, of eta_K over the field's own norm on K. Each ratio is
		 * a local relative error, as the served slots are each read on their
		 * own scale; the label lines' elements are the label term's. Where
		 * no element is wholly inside the plasma, eta over the field's norm
		 * on the mesh. Measured against the served slots inside on gf1-jump
		 * (MEASUREMENTS.md M-685), where eta over the field's norm on the
		 * whole mesh, weighted by the coils' strong field, read the interior
		 * 2 to 6 times low.
		 */
		double interior = 0.0;
	};
	StateEstimate estimateState( meq::GradShafranovSolver &solved );
	/// Copy @a solved's answer out onto its own mesh, the next cycle's warm
	/// start (previousMesh and the rest), with its transfer path's search
	/// length and Gamma_h's attribute on the curved path.
	void keepPreviousAnswer( meq::GradShafranovSolver const &solved, mfem::Mesh const &mesh,
	                         bool withFlux, double searchLength, int gammaH );
	/// The opening mesh's D_h on the curved adaptive path: an
	/// AdaptiveDomain cut from the unrefined background, as setUp() builds it.
	std::unique_ptr<meq::AdaptiveDomain> openingDomain() const;
	/// Why this run cannot adapt, as a message, or empty.
	std::string adaptRefusal() const;
	/// Whether the adaptive loop stops on the served-slot estimate against
	/// [accuracy] Target: the file gives Target and no [adaptivity]
	/// TargetError (ADAPTIVE-SESSION-PLAN.md section 1).
	bool servedStop() const
	{
		return config->getAccuracy().targetGiven && !adapt.targetErrorGiven;
	}
	/// What the adaptive loop stops at: rho [accuracy] Target for the
	/// served-slot estimate (servedStop()), TargetError for eta otherwise.
	double stopAim() const
	{
		return servedStop() ? adapt.sessionMargin*config->getAccuracy().target : adapt.targetError;
	}
	/// The estimate stopAim() is read against: max( the interior's share,
	/// the label term ), or eta.
	double stopEstimate( double eta, double interiorEstimate, double label ) const
	{
		return servedStop() ? std::max( interiorEstimate, label ) : eta;
	}
	/// Run::adapt()'s body, past its refusals.
	meq::Run::AdaptReport adaptSession();
	/// While a resolve solves: the state its first solver starts at, psi_h
	/// of it for setInitialGuess() (which borrows), and the solver whose
	/// psi_c cache the new one adopts.
	std::shared_ptr<meq::EquilibriumSnapshot const> sessionWarm;
	std::unique_ptr<mfem::GridFunction> sessionGuess;
	/// While a resolve solves: its SessionInput::stallLimit, which a box's
	/// solver takes (makeSolver()); zero otherwise.
	int sessionStallLimit = 0;
	/// While a resolve solves: its SessionInput::hold, which seedFromSession()
	/// hands the solver as a held start.
	bool sessionHold = false;
	meq::GradShafranovSolver const *cacheDonor = nullptr;
	/*
	 * THE SPARE SOLVER: the solver of the state before the current one, kept
	 * after a resolve for the next, with the sources it still points at. Its
	 * mesh, spaces, assembled forms, psi_c and -- under PARDISO -- the trace
	 * solver's symbolic analysis are history-free and are what a resolve
	 * reuses; what a solve leaves that the next would read is reset
	 * (GradShafranovSolver::resetSolveHistory()), so the answer stays the fresh
	 * solver's, to the bit (M-SESSION-5). Two solvers rather than one, because
	 * the current one is what a failed resolve is restored to.
	 */
	std::unique_ptr<meq::GradShafranovSolver> spareSolver;
	struct SpareSources
	{
		std::shared_ptr<meq::Source const> source;
		std::shared_ptr<meq::NormalisedSource> normalised;
		std::shared_ptr<meq::Source const> plasmaSource;
		std::shared_ptr<meq::NormalisedMHDSource> toroidalDriven;
	} spareSources;
	/// While a resolve solves: the spare, for its first solver to take.
	std::unique_ptr<meq::GradShafranovSolver> reusable;
	/// Whether a spare may be reused here: nothing the reuse has not been
	/// measured on -- an X-point's unknowns have no reseed.
	bool solverReusable() const
	{
		return !config->getBoundary().xpoint.given;
	}
	static std::uint64_t nextSessionId()
	{
		static std::atomic<std::uint64_t> counter{ 0 };
		return ++counter;
	}

	// The process's choices, RunOptions'.
	std::string const argument;
	std::string const configText;
	std::string const baseDirectory;
	// options.profiles, and after configure() the band tables put into it
	// (bandTablesInto()): what the source reads.
	meq::ProfileTables profiles;
	meq::BandProfiles const bandProfiles;
	// Each band table's slot and knot count, for the console and the .nc.
	std::string bandSummary;
	// The band tables the source's profiles were made from: bandProfiles,
	// and after each resolve() the slots it handed over on the band.
	meq::BandProfiles bandsInForce;
	/// MC-7, route A: each ion's content moments by name and the angular
	/// momentum's, where a session states them; the content system
	/// buildSources() makes from them for the solver; and the unknowns a
	/// resolve starts from, its start's (MANTA-EQUILIBRIUM-PLAN.md
	/// section 8.5).
	meq::BandProfiles contentsInForce;
	meq::BandProfile angularMomentumInForce;
	/**
	 * THE HELD PLASMA IN FORCE (SessionInput::held), its input's digest, and
	 * the pressure the source reads: the table of the state the solve started
	 * from. Null off the mode.
	 */
	std::shared_ptr<meq::SessionInput const> heldInForce;
	std::uint64_t heldDigest = 0;
	std::shared_ptr<meq::DistributionPressure const> heldPressure;
	/// While a resolve builds its sources: the points of the state it starts
	/// from, which a new table is made to hold.
	std::vector<std::vector<meq::StatePoint>> heldStart;
	std::shared_ptr<meq::ContentSystem const> contentSystem;
	std::vector<double> contentUnknownsWarm;
	std::string const restartFrom;
	/// RunOptions::opening, as the caller gave it.
	meq::SessionInput const opening;
	std::vector<meq::Knot> const heldCrossing;

	/// heldCrossing as the profile the factories compose with, or null.
	std::shared_ptr<meq::Profile const> heldCrossingProfile() const
	{
		if ( heldCrossing.empty() )
			return nullptr;
		return std::make_shared<meq::SplineProfile const>( heldCrossing );
	}

	std::vector<meq::Knot> answerCrossing();

	void ensurePostProcessed();

	/*
	 * THE q-DRIVEN ANSWER'S THREE SCALE PINS, read off the equilibrium the
	 * solver holds: g on the boundary [T m], the toroidal flux inside it [Wb]
	 * and I_p [A]. The run was given exactly one; all three are reported, so
	 * that any one re-poses the same equilibrium (meq::SafetyFactorSystem,
	 * MEASUREMENTS.md M-357). Read from the SOLVER and not kept by the
	 * loop, because the retry rung can re-solve the loop's converged g on a
	 * solver of its own.
	 */
	struct ScaleOfAnswer
	{
		double edgeField, toroidalFlux, plasmaCurrent;
	};
	ScaleOfAnswer scaleOfAnswer() const;

	/*
	 * THE DELIVERED TOROIDAL FLUX of the state the solver holds, with g^2 the
	 * spline @a field: Phi = int_plasma g( Psi )/R dA, the plasma being
	 * where Psi > 0 on the source's support (meq::deliveredToroidalFlux()).
	 * g takes the target q's sign, which g^2 cannot carry (SafetyFactor.hpp,
	 * section 3). What [source] ToroidalFlux pins and the .nc reports: the
	 * equilibrium's own flux, not the target's (MEASUREMENTS.md M-362).
	 */
	double deliveredToroidalFlux( meq::ToroidalFieldSpline const &field ) const;
	meq::FluxSurfaceFamily writeFluxSurfaces( std::string const &file );
	/// The solved state's family at @a options, traced as the write phase
	/// traces it: on the curved path through the band, by the transfer
	/// lift, since Omega_h is inscribed in Gamma and the outer surfaces lie
	/// partly outside it. Every caller that extracts goes through here.
	meq::FluxSurfaceFamily extractFamily( meq::FluxFamilyOptions const &options,
	                                      meq::CriticalPoint const &axis );
	meq::FluxSurfaceFamily extractFamily( meq::FluxFamilyOptions const &options );
	/// [output]'s family options, as snapshot() extracts at.
	meq::FluxFamilyOptions outputFamilyOptions() const;
	/// The root group of the last _surfaces.nc written, and its family, or null.
	std::shared_ptr<meq::Dataset const> writtenSurfaces;
	std::shared_ptr<meq::FluxSurfaceFamily const> writtenFamily;
	/// A box mirror's _surfaces.nc: its open field lines between the throats
	/// (PYTHON-PLAN.md, PY-5), the group `mirror` of the file at @a file.
	/// Held as writtenSurfaces, and the family as writtenMirror.
	meq::MirrorGeometry writeMirrorSurfaces( std::string const &file );
	std::shared_ptr<meq::MirrorGeometry const> writtenMirror;
	meq::Run::InverseBandResult inverseBand( meq::Run::InverseBandRequest const &request );
	meq::BandFlux bandFlux();
	meq::InverseBandProblem bandProblem( double alpha, meq::BandEnds &ends, meq::BandWarmStartOptions &rays );
	meq::InverseBandProblem bandProblemOf( double alpha, meq::BandEnds &ends, meq::BandWarmStartOptions &rays,
	                                       double psiInner, double psiBoundary, meq::BandFlux flux );
	/// B at points as the family reads it: @a poloidal sampled by the
	/// write phase's rule (the Taylor step past Gamma_h where there is one),
	/// the conductors' B added where @a withConductors.
	void sampleField( std::vector<double> const &radius, std::vector<double> const &z,
	                  mfem::GridFunction const &poloidal, bool withConductors, std::vector<double> &bR,
	                  std::vector<double> &bZ );
	/// sampleField()'s B's gradient ( dB_R/dR, dB_R/dZ, dB_Z/dR, dB_Z/dZ ) and
	/// its second derivatives ( B_R,RR, B_R,RZ, B_R,ZZ, then B_Z's ) at the
	/// same points, the conductors' in closed form where @a withConductors.
	void sampleFieldGradient( std::vector<double> const &radius, std::vector<double> const &z,
	                          mfem::GridFunction const &poloidal, bool withConductors, std::vector<double> &bRR,
	                          std::vector<double> &bRZ, std::vector<double> &bZR, std::vector<double> &bZZ );
	void sampleFieldHessian( std::vector<double> const &radius, std::vector<double> const &z,
	                         mfem::GridFunction const &poloidal, bool withConductors,
	                         std::array<std::vector<double>, 6> &out );
	/// A sampler at the points, continued past Gamma_h as sampleField()'s.
	meq::GridSampler fieldSampler( std::vector<double> const &radius, std::vector<double> const &z ) const;
	/// The family's options at @a labels and @a lineNodes, B from @a poloidal.
	meq::BandFamilyOptions familyOptions( std::vector<double> const &labels, std::size_t lineNodes,
	                                      std::shared_ptr<mfem::GridFunction const> poloidal );
	/// The session's tables by slot, as the source holds them (MC-5).
	meq::SlotTables slotTables;
	/// The splines of @a slots, refused by name where no table fills one.
	std::vector<meq::SplineProfile const *> slotSplines( std::vector<std::string> const &slots ) const;
	/// MC-6's data direction for a state direction @a direction and the
	/// inputs moving along @a inputs -- the tables, and beside a content
	/// source N's motion with them, phi's: mirrorDataDirection()'s body,
	/// after mirrorFamilyTangent().
	meq::Run::MirrorDataDirection dataDirection( meq::Run::MirrorState const &direction,
	                                             meq::GradShafranovSolver::ContentDirection const &inputs );
	/// A Run input direction as the solver's: the contents' and the angular
	/// momentum's moments, the tables' entries by slot -- the band slots
	/// through their held extension, the ion and electron temperatures onto
	/// their species' slots.
	meq::GradShafranovSolver::ContentDirection inputDirectionOf( meq::Run::InputDirection const &direction ) const;
	/// Route A's outputs' response on one line (applyResponse()): omega,
	/// n-hat_s with their x-derivatives, phi and each density at the nodes.
	/// @a dRadiusX: the nodes' dR/dx's direction (E''), where it is served;
	/// empty, phi's and the densities' x-derivatives' responses are not.
	void contentResponse( meq::ContentSource const &content, meq::MirrorFieldLine const &line,
	                      std::vector<double> const &dRadius, std::vector<double> const &dRadiusX,
	                      meq::GradShafranovSolver::ContentProfiles const &du,
	                      meq::CardinalSpline const *gaugeBasis, std::vector<double> const &dCrossings,
	                      meq::GradShafranovSolver::ContentDirection const &inputs,
	                      std::vector<std::size_t> const &tableOffsets, meq::Run::ResponseLine &out ) const;
	/// MC-6's tangent, kept with the band it linearises.
	std::shared_ptr<meq::InverseBandFamilyTangent const> familyTangent;
	std::shared_ptr<meq::Run::InverseBandResult const> familyTangentBand;
	/// The band at its derived counts, solved once per state (bandFamily()).
	std::shared_ptr<meq::Run::InverseBandResult const> solvedBand;
	/// A copy of @a band without its LU, which a tangent refactorises at
	/// the answer on demand (meq::refactorInverseBand()), and without its
	/// problem: what a snapshot holds. The LU is the band's unknowns
	/// squared (2.3 GB at 65 by 65) and a session may hold several
	/// snapshots; the problem's callbacks read the solver and the source
	/// the band was solved on (bandProblem()), which the session reuses or
	/// frees once another state is solved, and a snapshot outlives them.
	/// Null for null.
	static std::shared_ptr<meq::Run::InverseBandResult const>
	bandWithoutFactors( std::shared_ptr<meq::Run::InverseBandResult const> const &band )
	{
		if ( !band )
			return nullptr;
		auto out = std::make_shared<meq::Run::InverseBandResult>( *band );
		out->solution.lastFactors.reset();
		out->solution.lastRowScales.clear();
		out->solution.factorsAtAnswer = false;
		out->problem.reset();
		return out;
	}
	/// @a band, solved on another solver at this state's bits, installed as
	/// this state's: a copy whose problem is posed again on this run's
	/// solver and source (bandProblem() at the band's own edge, ends and
	/// rays' bracket), so that a tangent or a refactorisation reads the
	/// state's own field and source and not the solver it was solved on,
	/// which the session reuses or frees. Its LU, if it kept one, is shared.
	std::shared_ptr<meq::Run::InverseBandResult const>
	bandOnThisSolver( std::shared_ptr<meq::Run::InverseBandResult const> const &band );
	/// The last band any state solved, kept across resolves as a start
	/// ([output] MirrorBandWarmStart): never served, only started from.
	std::shared_ptr<meq::Run::InverseBandResult const> lastBand;
	/// THE BAND A RESTART FILE'S STATE SERVED (writeInverseBand()), read by
	/// setUp()'s exact route and served by the first bandFamily() while the
	/// state is still the file's -- no Newton step taken and no resolve or
	/// adapt since -- as a snapshot's band is (resolve()); dropped
	/// otherwise. Without its problem and ends, which bandFamily() poses.
	std::shared_ptr<meq::Run::InverseBandResult const> fileBand;
	meq::MirrorGeometry bandFamily( std::vector<double> const &labels, std::size_t psiNodes = 0,
	                                std::size_t sigmaNodes = 0, std::size_t sigmaDomains = 0,
	                                std::size_t lineNodes = 0 );
	/// The box mirror's open field lines of the solved state at the session's
	/// decisions, off the band (bandFamily()); freezes what is not decided.
	meq::MirrorGeometry bandMirror();
	/// The traced family at the file's Mirror* keys.
	meq::MirrorGeometry extractedMirror();
	meq::Run::Samples samplesAt( std::vector<double> const &radius,
	                             std::vector<double> const &z );
	int sampleAnswer( meq::GridSampler &sampler, mfem::GridFunction const &field,
	                  std::vector<double> &psi, std::vector<double> &bR,
	                  std::vector<double> &bZ );
	/// @a field, q relabelled, made B under [source.anisotropy] at its nodes.
	void divideAnisotropyOut( mfem::GridFunction &field ) const;
	/// writeRestart()'s stem while it writes, and empty otherwise.
	std::string restartStem;
	/// inputFingerprint() of this run's inputs, set by prepare() and by every
	/// resolve(), whose tables are inputs: a .nc written after a resolve says
	/// which tables its state answers.
	std::string inputDigest;
	/// documentFingerprintText() of the configuration, set by prepare().
	std::string inputDocumentText;
	/// The root group of the last .nc the write phase wrote, or null.
	std::shared_ptr<meq::Dataset const> written;
	std::string const version;
	std::string deviceName;
	bool deviceGiven = false;
	/// The cut elements the estimates' label terms were read on, by the cut
	/// rule's device route and by the host loop (ADAPTIVE-SESSION-PLAN.md
	/// AS-5), summed over the run's estimates.
	long labelDeviceCut = 0;
	long labelHostCut = 0;
	bool meshReady = false;
	bool wantProfile = false;
	bool wantTraceSolverStats = false;
	std::optional<int> traceRefinementCap;
	std::optional<int> traceSolverReproducible;
	std::optional<int> qIterationCap;
	std::optional<int> sourceQuadratureExtraOrder;
	bool wantGridFunctions = false;
	bool wantVtk = false;

	// main()'s locals.
	std::unique_ptr<mfem::Device> device;
	bool deviceWanted = false;
	bool namedCuda = false;
	bool namedDevice = false;
	std::chrono::steady_clock::time_point started;
	double startedCpu = 0.0;
	double setupSeconds = 0.0;
	double solveSeconds = 0.0;
	double setupCpuSeconds = 0.0;
	double solveCpuSeconds = 0.0;
	double supportSeconds = 0.0;
	double supportCpuSeconds = 0.0;
	double buildSeconds = 0.0;
	double buildCpuSeconds = 0.0;
	double checkSeconds = 0.0;
	double checkCpuSeconds = 0.0;
	double postSeconds = 0.0;
	double postCpuSeconds = 0.0;
	/// ResidualEstimator's estimates, the adaptive loop's and an adapt's
	/// (estimateState()), less the postProcess() each opens with.
	double estimateSeconds = 0.0;
	double estimateCpuSeconds = 0.0;
	double estimateCalls = 0.0;
	/// The output phase's mirror legs: the band's solve (inverseBand()), the
	/// family read off it (bandFamily() less its band), and the family's
	/// tangent (Run::mirrorFamilyTangent()).
	double bandSolveSeconds = 0.0;
	double bandSolveCpuSeconds = 0.0;
	double bandReadSeconds = 0.0;
	double bandReadCpuSeconds = 0.0;
	double bandTangentSeconds = 0.0;
	double bandTangentCpuSeconds = 0.0;
	double driverPrepareSeconds = 0.0;
	double driverPrepareCpuSeconds = 0.0;
	double sweepOverheadSeconds = 0.0;
	double sweepOverheadCpuSeconds = 0.0;
	/// Run::snapshot()'s taking of the state: its capture, the lines off
	/// the band (so bandSolve, bandRead and post's share are inside it),
	/// the contents delivered and the gauge's crossings.
	double snapshotSeconds = 0.0;
	double snapshotCpuSeconds = 0.0;
	std::unique_ptr<meq::Configuration> config;
	std::shared_ptr<meq::Source const> source;
	std::shared_ptr<meq::NormalisedSource> normalised;
	/// Whether [source.extension] acts at a label: the support reaches past
	/// one (SMOOTH-LABEL-EXTENSION-PLAN.md section 3, Where it acts). Where
	/// it acts at neither, the run is today's.
	bool extensionActs() const
	{
		return normalised && ( normalised->plasmaSupportLower() < 0.0 || normalised->plasmaSupportUpper() > 1.0 );
	}
	/// `[source.anisotropy]`'s Delta, or null; every solver borrows it.
	std::unique_ptr<meq::Anisotropy const> anisotropy;
	/// A closure's p_par, Pa, where the file gives it: the outputs' alone.
	std::shared_ptr<meq::ClosureTable const> closureParallel;
	std::shared_ptr<meq::Source const> plasmaSource;
	std::shared_ptr<meq::CoilSet> coils;
	std::vector<meq::FreeCircuit> freeCircuits;
	std::vector<double> inverseSeeds;
	std::vector<double> inverseCurrents;
	bool inverseTargetsShort = false;
	std::shared_ptr<meq::ConductorField const> conductorField;
	meq::CoilSet const *conductorGeometry = nullptr;
	double psiAxisGuess = 0.0;
	double xPointSeedR = 0.0;
	double xPointSeedZ = 0.0;
	std::optional<double> profileScaleSeed;
	std::shared_ptr<meq::NormalisedMHDSource> toroidalDriven;
	std::shared_ptr<meq::Profile const> safetyFactorTarget;
	// g^2 as the q-driven loop holds it: its values at the knots, null until
	// a loop has run or a restart has handed one over. The loop opens at the
	// constant g toroidalOpening where there is none.
	std::shared_ptr<meq::ToroidalFieldSpline const> toroidalField;
	double toroidalOpening = 0.0;
	/// The labels the q-driven loop last ran at: what safetyFactorKnots()
	/// reports once the loop has run.
	std::vector<double> toroidalLabels;

	// What the q-driven loop cost: Gauss-Newton iterations and equilibria, so a
	// crawl that converges is visible in the file rather than only on stdout.
	int toroidalIterations = 0;
	int toroidalEquilibria = 0;
	// And what its answer is worth: the removable residual it stopped at, the
	// threshold that was judged against ( max( tolerance, floor ) ), the
	// misfit least squares leaves at the knots, and the Jacobian's
	// conditioning (meq::LeastSquaresResult).
	double toroidalResidual = 0.0;
	double toroidalThreshold = 0.0;
	double toroidalMisfit = 0.0;
	double toroidalConditioning = 0.0;
	AM assemblyMode = AM::Serial;
	bool onDevice = false;
	LFM localFactorMode = LFM::Serial;
	TS traceSolver = TS::UMFPack;
	bool onCuda = false;
	mfem::Mesh background;
	/// The digest of the opening background's text, meshText( background ),
	/// on the curved adaptive path and empty elsewhere: what the .nc's
	/// `opening_mesh_digest` records, and what a restart compares before it
	/// rebuilds its domain from the file's refined background.
	std::string openingMeshDigest;
	std::unique_ptr<meq::BoundaryShape> shape;
	std::unique_ptr<meq::ExteriorDtN> exterior;
	meq::LevelSet levelSet;
	bool curved = false;
	mfem::ConstantCoefficient zero{ 0.0 };
	std::unique_ptr<mfem::FunctionCoefficient> ramp;
	std::unique_ptr<mfem::Mesh> guessMesh;
	std::unique_ptr<mfem::GridFunction> guess;
	std::unique_ptr<meq::StoredEquilibrium> storedGuess;
	meq::GuessContent guessContent{};
	std::unique_ptr<meq::GradShafranovSolver> solver;
	std::unique_ptr<meq::AdaptiveDomain> domain;
	std::unique_ptr<mfem::VertexConePath> path;
	Subdomain subdomain;
	mfem::Array<int> const *gammaHMarker = nullptr;
	int widened = 0;
	mfem::Mesh *solveMesh = nullptr;
	std::unique_ptr<mfem::Mesh> previousMesh;
	std::unique_ptr<mfem::FiniteElementCollection> previousCollection;
	std::unique_ptr<mfem::FiniteElementSpace> previousSpace;
	std::unique_ptr<mfem::GridFunction> previousPotential;
	/// The previous cycle's q_h on its own mesh, and its transfer path's
	/// search length, for the warm start's band (FieldTransfer::
	/// setBandContinuation()); curved runs only.
	std::unique_ptr<mfem::FiniteElementCollection> previousFluxCollection;
	std::unique_ptr<mfem::FiniteElementSpace> previousFluxSpace;
	std::unique_ptr<mfem::GridFunction> previousFlux;
	double previousSearchLength = 0.0;
	int previousGammaH = 0;
	/// The previous mesh's transfer paths, built as the cycle built its own,
	/// for the band; after previousMesh, so it dies first.
	std::unique_ptr<mfem::VertexConePath> previousPath;
	/// The current cycle's transfer-path search length, the extension's own
	/// transfer distance.
	double pathSearchLength = 0.0;
	std::unique_ptr<mfem::GridFunction> carried;
	std::unique_ptr<mfem::GridFunction> sweepState;
	int supportSweeps = 0;
	int picardSweeps = 0;
	std::unique_ptr<mfem::GridFunction> picardState;
	std::unique_ptr<meq::GradShafranovSolver> picardHome;
	int sweepsRun = 0;
	bool supportSettled = false;
	int answerCrawl = 0;
	// The answer's solve's linear tail: GradShafranovSolver::linearTail().
	meq::LinearTail answerLinearTail;
	bool firstFreezeTaken = false;
	double firstFreezeAxis = 0.0;
	double firstFreezeBoundary = 0.0;
	meq::AdaptivityConfig adapt;
	int maxCycles = 1;
	std::vector<Cycle> history;
	/// The label term per element of the last cycle's answer
	/// (meq::ResidualEstimator::labelIndicator()), on the mesh the run
	/// holds; empty off the adaptive loop. The .nc's element_label_estimate.
	std::vector<double> labelIndicator;
	std::unique_ptr<meq::VtuSeries> series;
	meq::AxisAgreement axisCheck;
	bool axisChecked = false;
	meq::GradShafranovSolver::AxialCutoffCheck axialCutoff;
	meq::GradShafranovSolver::PlasmaSupportNodes supportNodes;
	meq::GradShafranovSolver::ExteriorSourceCheck exteriorSource;
	meq::MaterialTable materialTable;
	std::optional<meq::ElementMaterials> elementRecord;
	bool axisRefused = false;

	// The two lambdas set up and the solve both call, set by setUp().
	std::function<bool( mfem::GridFunction const &, double, double, double & )>
		totalFluxAt;
	std::function<std::unique_ptr<meq::GradShafranovSolver>( mfem::Mesh &, bool, bool )>
		makeSolverBody;
	/// makeSolverBody with its default argument, which a std::function cannot
	/// carry.
	std::unique_ptr<meq::GradShafranovSolver> makeSolver( mfem::Mesh &mesh,
	                                                      bool firstCycle,
	                                                      bool bordered = true )
	{
		std::unique_ptr<meq::GradShafranovSolver> made = makeSolverBody( mesh, firstCycle, bordered );
		// The held content step: the rule on every solver, and a resolve's
		// first solver starting from the step its warm start held, so that
		// a resolve warm from a snapshot is the same bits whatever was solved
		// since. Not across an adapt: the step is the old mesh's.
		made->setContentChord( contentChordTheta, contentChordUses );
		bool const carry = firstCycle && sessionWarm && cacheDonor;
		made->adoptContentChord( carry ? sessionWarm->contentChordStep : nullptr,
		                         carry ? sessionWarm->contentChordUses : 0 );
		// The moments' order chosen for the session (selectContentMomentOrders()),
		// read where it was made on this mesh.
		made->adoptMomentOrderSelection( momentOrderSelection );
		return made;
	}
	/// Run::selectContentMomentOrders()' selection, opaque.
	std::shared_ptr<void const> momentOrderSelection;
	/// Run::setContentChord()'s rule.
	double contentChordTheta = 0.0;
	int contentChordUses = 0;
};

namespace
{
	/*
	 * WHAT A SOLVE PHASE WRITES INTO THE RUN, HELD ASIDE WHILE A RESOLVE
	 * SOLVES -- and put back if it fails, which is the whole of resolve()'s
	 * transaction. Every member Impl::solve() assigns, and the sources and
	 * tables resolve() rebuilds; the old solver goes with them, alive and
	 * untouched, with the sources it holds references into. Taking a member
	 * leaves its default behind, which is what a fresh solve phase starts
	 * from; the seeds are set again from the warm snapshot.
	 *
	 * A MEMBER ADDED TO Impl THAT solve() ASSIGNS BELONGS HERE, or a failed
	 * resolve leaks it: RunSession's aFailedResolveLeavesTheRunAsItWas
	 * compares the whole restart file before and after.
	 */
	template < typename Impl >
	struct SolvedState
	{
		meq::ProfileTables profiles;
		meq::BandProfiles bandsInForce;
		meq::BandProfiles contentsInForce;
		meq::BandProfile angularMomentumInForce;
		std::shared_ptr<meq::SessionInput const> heldInForce;
		std::uint64_t heldDigest = 0;
		std::shared_ptr<meq::DistributionPressure const> heldPressure;
		std::shared_ptr<meq::ContentSystem const> contentSystem;
		std::vector<double> contentUnknownsWarm;
		std::string bandSummary;
		std::string inputDigest;
		std::shared_ptr<meq::Source const> source;
		std::shared_ptr<meq::NormalisedSource> normalised;
		meq::SlotTables slotTables;
		std::shared_ptr<meq::Source const> plasmaSource;
		std::shared_ptr<meq::NormalisedMHDSource> toroidalDriven;
		std::shared_ptr<meq::Profile const> safetyFactorTarget;
		std::shared_ptr<meq::ToroidalFieldSpline const> toroidalField;
		double toroidalOpening = 0.0;
		std::vector<double> toroidalLabels;
		int toroidalIterations = 0;
		int toroidalEquilibria = 0;
		double toroidalResidual = 0.0;
		double toroidalThreshold = 0.0;
		double toroidalMisfit = 0.0;
		double toroidalConditioning = 0.0;
		double psiAxisGuess = 0.0;
		double xPointSeedR = 0.0;
		double xPointSeedZ = 0.0;
		std::optional<double> profileScaleSeed;
		std::unique_ptr<meq::GradShafranovSolver> solver;
		decltype( Impl::history ) history;
		decltype( Impl::labelIndicator ) labelIndicator;
		int answerCrawl = 0;
		meq::LinearTail answerLinearTail;
		decltype( Impl::axisCheck ) axisCheck{};
		bool axisChecked = false;
		bool axisRefused = false;
		decltype( Impl::axialCutoff ) axialCutoff{};
		decltype( Impl::supportNodes ) supportNodes{};
		decltype( Impl::exteriorSource ) exteriorSource{};
		decltype( Impl::elementRecord ) elementRecord;
		decltype( Impl::materialTable ) materialTable{};
		bool firstFreezeTaken = false;
		double firstFreezeAxis = 0.0;
		double firstFreezeBoundary = 0.0;
		bool supportSettled = false;
		std::unique_ptr<mfem::GridFunction> sweepState;
		int sweepsRun = 0;
		std::unique_ptr<mfem::GridFunction> picardState;
		std::unique_ptr<meq::GradShafranovSolver> picardHome;
		std::unique_ptr<mfem::GridFunction> carried;
		std::shared_ptr<meq::Dataset const> writtenSurfaces;
		std::shared_ptr<meq::FluxSurfaceFamily const> writtenFamily;
		std::shared_ptr<meq::MirrorGeometry const> writtenMirror;
		/// The band the state's open field lines are read off: a resolve
		/// starts without one, so a new equilibrium never reads the last's.
		decltype( Impl::solvedBand ) solvedBand;
		std::shared_ptr<meq::EquilibriumSnapshot const> currentSnapshot;
		std::uint64_t sequence = 0;
		std::vector<double> clocks;
		std::chrono::steady_clock::time_point started{};
		double startedCpu = 0.0;
		double setupSeconds = 0.0;
		double setupCpuSeconds = 0.0;

		static std::vector<double *> clocksOf( Impl &impl )
		{
			return { &impl.solveSeconds, &impl.solveCpuSeconds, &impl.supportSeconds,
			         &impl.supportCpuSeconds, &impl.buildSeconds, &impl.buildCpuSeconds,
			         &impl.checkSeconds, &impl.checkCpuSeconds, &impl.postSeconds,
			         &impl.postCpuSeconds, &impl.estimateSeconds, &impl.estimateCpuSeconds,
			         &impl.estimateCalls, &impl.bandSolveSeconds, &impl.bandSolveCpuSeconds,
			         &impl.bandReadSeconds, &impl.bandReadCpuSeconds, &impl.bandTangentSeconds,
			         &impl.bandTangentCpuSeconds, &impl.driverPrepareSeconds,
			         &impl.driverPrepareCpuSeconds, &impl.sweepOverheadSeconds,
			         &impl.sweepOverheadCpuSeconds, &impl.snapshotSeconds, &impl.snapshotCpuSeconds };
		}

		/// Swap every member with the run's: from a default SolvedState that
		/// is take(), and a second swap is the restore.
		void swapWith( Impl &impl )
		{
			using std::swap;
			swap( profiles, impl.profiles );
			swap( bandsInForce, impl.bandsInForce );
			swap( contentsInForce, impl.contentsInForce );
			swap( angularMomentumInForce, impl.angularMomentumInForce );
			swap( heldInForce, impl.heldInForce );
			swap( heldDigest, impl.heldDigest );
			swap( heldPressure, impl.heldPressure );
			swap( contentSystem, impl.contentSystem );
			swap( contentUnknownsWarm, impl.contentUnknownsWarm );
			swap( bandSummary, impl.bandSummary );
			swap( inputDigest, impl.inputDigest );
			swap( source, impl.source );
			swap( normalised, impl.normalised );
			swap( slotTables, impl.slotTables );
			swap( plasmaSource, impl.plasmaSource );
			swap( toroidalDriven, impl.toroidalDriven );
			swap( safetyFactorTarget, impl.safetyFactorTarget );
			swap( toroidalField, impl.toroidalField );
			swap( toroidalOpening, impl.toroidalOpening );
			swap( toroidalLabels, impl.toroidalLabels );
			swap( toroidalIterations, impl.toroidalIterations );
			swap( toroidalEquilibria, impl.toroidalEquilibria );
			swap( toroidalResidual, impl.toroidalResidual );
			swap( toroidalThreshold, impl.toroidalThreshold );
			swap( toroidalMisfit, impl.toroidalMisfit );
			swap( toroidalConditioning, impl.toroidalConditioning );
			swap( psiAxisGuess, impl.psiAxisGuess );
			swap( xPointSeedR, impl.xPointSeedR );
			swap( xPointSeedZ, impl.xPointSeedZ );
			swap( profileScaleSeed, impl.profileScaleSeed );
			swap( solver, impl.solver );
			swap( history, impl.history );
			swap( labelIndicator, impl.labelIndicator );
			swap( answerCrawl, impl.answerCrawl );
			swap( answerLinearTail, impl.answerLinearTail );
			swap( axisCheck, impl.axisCheck );
			swap( axisChecked, impl.axisChecked );
			swap( axisRefused, impl.axisRefused );
			swap( axialCutoff, impl.axialCutoff );
			swap( supportNodes, impl.supportNodes );
			swap( exteriorSource, impl.exteriorSource );
			swap( elementRecord, impl.elementRecord );
			swap( materialTable, impl.materialTable );
			swap( firstFreezeTaken, impl.firstFreezeTaken );
			swap( firstFreezeAxis, impl.firstFreezeAxis );
			swap( firstFreezeBoundary, impl.firstFreezeBoundary );
			swap( supportSettled, impl.supportSettled );
			swap( sweepState, impl.sweepState );
			swap( sweepsRun, impl.sweepsRun );
			swap( picardState, impl.picardState );
			swap( picardHome, impl.picardHome );
			swap( carried, impl.carried );
			swap( writtenSurfaces, impl.writtenSurfaces );
			swap( writtenFamily, impl.writtenFamily );
			swap( writtenMirror, impl.writtenMirror );
			swap( solvedBand, impl.solvedBand );
			swap( currentSnapshot, impl.currentSnapshot );
			swap( sequence, impl.sequence );
			swap( started, impl.started );
			swap( startedCpu, impl.startedCpu );
			swap( setupSeconds, impl.setupSeconds );
			swap( setupCpuSeconds, impl.setupCpuSeconds );
			std::vector<double *> const live = clocksOf( impl );
			clocks.resize( live.size(), 0.0 );
			for ( std::size_t i = 0; i < live.size(); ++i )
				swap( clocks[ i ], *live[ i ] );
		}
	};

	/*
	 * THE MESH A SOLVE PHASE RUNS ON, AND WHAT IS BUILT ON IT, HELD ASIDE
	 * WHILE AN ADAPT SOLVES (Run::adapt()) -- and put back if it fails, which
	 * with SolvedState is the adapt's transaction. A resolve never takes it:
	 * it solves on the mesh the run holds. The curved adaptive path's only,
	 * where the mesh is the AdaptiveDomain's and the background is never
	 * refined, so the opening mesh is always there to rebuild from.
	 *
	 * DECLARED BEFORE SolvedState IN A TRANSACTION, so that it is destroyed
	 * after it: the solver SolvedState holds is built on this mesh.
	 */
	template < typename Impl >
	struct HeldMesh
	{
		decltype( Impl::domain ) domain;
		decltype( Impl::path ) path;
		mfem::Array<int> const *gammaHMarker = nullptr;
		int widened = 0;
		double pathSearchLength = 0.0;
		mfem::Mesh *solveMesh = nullptr;
		decltype( Impl::previousMesh ) previousMesh;
		decltype( Impl::previousCollection ) previousCollection;
		decltype( Impl::previousSpace ) previousSpace;
		decltype( Impl::previousPotential ) previousPotential;
		decltype( Impl::previousFluxCollection ) previousFluxCollection;
		decltype( Impl::previousFluxSpace ) previousFluxSpace;
		decltype( Impl::previousFlux ) previousFlux;
		double previousSearchLength = 0.0;
		int previousGammaH = 0;
		decltype( Impl::previousPath ) previousPath;
		std::uint64_t generation = 0;
		std::shared_ptr<std::string const> generationMesh;

		void swapWith( Impl &impl )
		{
			using std::swap;
			// The previous* family in dependency order is irrelevant to a
			// swap, which moves no object.
			swap( domain, impl.domain );
			swap( path, impl.path );
			swap( gammaHMarker, impl.gammaHMarker );
			swap( widened, impl.widened );
			swap( pathSearchLength, impl.pathSearchLength );
			swap( solveMesh, impl.solveMesh );
			swap( previousMesh, impl.previousMesh );
			swap( previousCollection, impl.previousCollection );
			swap( previousSpace, impl.previousSpace );
			swap( previousPotential, impl.previousPotential );
			swap( previousFluxCollection, impl.previousFluxCollection );
			swap( previousFluxSpace, impl.previousFluxSpace );
			swap( previousFlux, impl.previousFlux );
			swap( previousSearchLength, impl.previousSearchLength );
			swap( previousGammaH, impl.previousGammaH );
			swap( previousPath, impl.previousPath );
			swap( generation, impl.generation );
			swap( generationMesh, impl.generationMesh );
		}
	};
}

meq::Run::Run( RunOptions const &options )
	: impl( std::make_unique<Impl>( options ) )
{
}

meq::Run::~Run() = default;

int meq::Run::execute()
{
	int const prepared = prepare();
	if ( prepared != Solved )
		return prepared;
	int const solved = solve();
	if ( solved != Solved )
		return solved;
	return write();
}

namespace
{
	/// One phase of a Run, as the public calls take it: a failure code, or
	/// nextPhase mapped to Solved; and an exit from inside a lambda the phase
	/// called, which is not a std::exception, caught here as it was by
	/// execute().
	template < typename Phase >
	int runPhase( Phase &&phase )
	{
		try
		{
			int const code = phase();
			return code == nextPhase ? meq::Solved : code;
		}
		catch ( RunExit const &early )
		{
			return early.code;
		}
	}
}

void meq::Run::advance( Stage from, char const *what )
{
	if ( stage == Stage::Failed )
		throw std::logic_error( std::string( "meq::Run::" ) + what
		                        + "(): an earlier phase of this run failed" );
	if ( stage != from )
		throw std::logic_error( std::string( "meq::Run::" ) + what
		                        + "(): out of order -- prepare(), solve() and "
		                          "write() run once each, in that order" );
}

int meq::Run::prepare()
{
	advance( Stage::Fresh, "prepare" );
	int const code = runPhase( [ this ]()
	{
		int const configured = impl->configure();
		return configured != nextPhase ? configured : impl->setUp();
	} );
	stage = code == Solved ? Stage::Prepared : Stage::Failed;
	return code;
}

int meq::Run::solve()
{
	advance( Stage::Prepared, "solve" );
	int const code = runPhase( [ this ]() { return impl->solve(); } );
	stage = code == Solved ? Stage::Solved : Stage::Failed;
	if ( code == Solved )
	{
		impl->sequence = 1;
		impl->issuedSequence = 1;
	}
	return code;
}

/*
 * A RESOLVE'S START: THE WHOLE ITERATE OF ITS WARM SNAPSHOT, as the exact
 * restart takes it from a .nc -- psi_h for the guess, ( q, psi, psihat ) and
 * the exterior coefficients over it, psi_bnd where it is an unknown, and the
 * first plasma fill seeded at the snapshot's axis -- so a resolve of
 * unchanged tables starts AT its answer. Every solver a resolve builds or
 * reuses starts here, the retry rung's included: a second attempt starts
 * where the first did.
 */
void meq::Run::Impl::seedFromSession( meq::GradShafranovSolver &solverIn )
{
	mfem::Vector state( static_cast<int>( sessionWarm->state.size() ) );
	for ( int i = 0; i < state.Size(); ++i )
		state( i ) = static_cast<mfem::real_t>(
			sessionWarm->state[ static_cast<std::size_t>( i ) ] );
	sessionGuess = std::make_unique<mfem::GridFunction>( solverIn.potential().FESpace() );
	int const fluxSize = solverIn.flux().Size();
	if ( state.Size() < fluxSize + sessionGuess->Size() )
		throw std::invalid_argument( "meq::Run::resolve(): the warm snapshot's state "
		                             "does not fit this run's spaces" );
	for ( int i = 0; i < sessionGuess->Size(); ++i )
		( *sessionGuess )( i ) = state( fluxSize + i );
	solverIn.setInitialGuess( *sessionGuess );
	solverIn.setInitialState( state, sessionWarm->exteriorCoefficients );
	// THE SAME INPUTS, AS THE .nc RESTART READS ITS FINGERPRINT: the state is
	// this problem's answer, and a start under the round-off gate takes no
	// step. Any other is a changed input, and its first step is taken
	// (M-480), so a change of any size registers.
	if ( !sessionWarm->inputFingerprint.empty() && sessionWarm->inputFingerprint == inputDigest )
		solverIn.setInitialStateExact();
	// A HOLD: the warm snapshot is the answer, taken without a step.
	if ( sessionHold )
		solverIn.setInitialStateHeld();
	if ( sessionWarm->psiBoundaryIsUnknown )
		solverIn.setBoundaryFluxInitial( sessionWarm->psiBoundary );
	// A box's inner label at the warm state's, exactly, as psi_bnd: not
	// re-read off the state at the electrode, which a point evaluation
	// returns to round-off and not to the bit.
	if ( sessionWarm->hasPsiInner )
		solverIn.setAxisFluxInitial( sessionWarm->psiInner );
	// THE MIDPLANE GAUGE'S KNOTS, verbatim, as the labels: border unknowns of
	// the same Newton (MANTA-EQUILIBRIUM-PLAN.md, DM3), so an exact restart
	// is exact in them too. Cleared where the warm state has none.
	solverIn.setMidplaneGaugeCrossingsInitial( sessionWarm->midplaneGaugeCrossings );
	if ( sessionWarm->axisLocated )
	{
		try
		{
			solverIn.setPlasmaAxisSeed( sessionWarm->axisR, sessionWarm->axisZ );
		}
		catch ( std::runtime_error const & )
		{
			// As on the restart route: the fill's own fallback.
		}
	}
}

std::string meq::Run::Impl::sessionRefusal( meq::SessionInput const &incoming ) const
{
	/*
	 * AN R_midplane TABLE, BY NAME: it is mapped into Psi through a crossing
	 * held for one solve, the last answer's, and a front end iterates that map
	 * across solves (PY-2b) -- an outer loop a session does not carry. The
	 * box's labels and every gauge's knots are border unknowns of the one
	 * bordered Newton, and are not refused.
	 */
	auto midplaneTable = [ & ]( meq::ProfileTables const &tables ) -> std::string
	{
		for ( auto const &entry : tables )
			if ( entry.second.abscissa == meq::ProfileAbscissa::RMidplane )
				return entry.first;
		return {};
	};
	std::string slot = midplaneTable( incoming.profiles );
	if ( slot.empty() )
		for ( auto const &entry : profiles )
			if ( incoming.profiles.count( entry.first ) == 0
			     && entry.second.abscissa == meq::ProfileAbscissa::RMidplane )
				slot = entry.first;
	if ( !slot.empty() )
		return "the table for \"" + slot + "\" is in R_midplane, mapped into Psi\n"
		       "     through a midplane crossing held for one solve and iterated\n"
		       "     across solves, which a session does not carry. Hand it in\n"
		       "     psi_n, the session's label (MANTA-EQUILIBRIUM-PLAN.md, DM1)";
	if ( !freeCircuits.empty() )
		return "an [inverse] solve moves the coil set's currents, which every\n"
		       "     solver of the run shares";
	if ( deviceWanted )
		return "a session is solved on the host: it serves MaNTA, which is\n"
		       "     double and host (MANTA-EQUILIBRIUM-PLAN.md, D5)";
	return {};
}

std::shared_ptr<meq::EquilibriumSnapshot> meq::Run::Impl::captureState() const
{
	auto out = std::make_shared<meq::EquilibriumSnapshot>();
	out->session = sessionId;
	out->sequence = sequence;
	out->generation = generation;
	if ( !generationMesh )
		generationMesh = std::make_shared<std::string const>( meq::meshText( *solveMesh ) );
	out->mesh = generationMesh;
	out->profiles = profiles;
	out->inputFingerprint = inputDigest;
	out->heldPressure = heldPressure;
	out->heldDigest = heldDigest;
	out->contentChordStep = solver->heldContentChordStep();
	out->contentChordUses = solver->heldContentChordUses();
	mfem::Vector const &state = solver->state();
	out->state.assign( state.HostRead(), state.HostRead() + state.Size() );
	out->fluxSize = static_cast<std::size_t>( solver->flux().Size() );
	out->potentialSize = static_cast<std::size_t>( solver->potential().Size() );
	out->fluxEnd = static_cast<std::size_t>( solver->fluxSpace().GetVSize() );
	out->potentialEnd = out->fluxEnd + static_cast<std::size_t>( solver->potentialSpace().GetVSize() );
	out->exteriorCoefficients = solver->exteriorCoefficients();
	if ( normalised && !config->getSource().supportIsBox() )
		out->psiAxis = solver->psiAxis();
	// A box's inner label, at the electrode: the normalisation's inner value.
	out->hasPsiInner = normalised && config->getSource().supportIsBox();
	if ( out->hasPsiInner )
	{
		out->psiInner = solver->psiAxis();
		out->electrodeR = config->getSource().axisPoint.radius;
		out->electrodeZ = config->getSource().axisPoint.z;
		out->plasmaSupportLower = normalised->plasmaSupportLower();
		out->plasmaSupportUpper = normalised->plasmaSupportUpper();
	}
	out->cutRule = solver->cutPlasmaEdge().enabled;
	out->sourceQuadratureExtraOrder = solver->sourceQuadratureOrder();
	out->psiBoundary = solver->psiBoundary();
	out->psiBoundaryIsUnknown = config->getBoundary().limiter.given
	                            || solver->xPointIsAnUnknown();
	out->axisLocated = axisChecked && axisCheck.located;
	if ( out->axisLocated )
	{
		out->axisR = axisCheck.axis.radius;
		out->axisZ = axisCheck.axis.z;
	}
	out->xPointLocated = solver->xPointIsAnUnknown() && solver->xPointWasLocated();
	if ( out->xPointLocated )
	{
		out->xPointR = solver->xPointR();
		out->xPointZ = solver->xPointZ();
	}
	out->hasProfileScale = normalised && config->getSource().plasmaCurrent() != 0.0;
	if ( out->hasProfileScale )
		out->profileScale = solver->plasmaCurrentScale();
	if ( solver->inverseIsPosed() )
		out->inverseCurrents = solver->freeCircuitCurrents();
	if ( toroidalDriven && toroidalField )
	{
		out->gSquaredKnots = toroidalField->labels();
		out->gSquaredValues = toroidalField->values();
	}
	{
		std::vector<double> const &crossings = solver->midplaneGaugeCrossings();
		if ( !crossings.empty() )
		{
			meq::CardinalSpline const basis( solver->midplaneGaugeLower(), solver->midplaneGaugeUpper(), crossings.size() );
			for ( std::size_t k = 0; k < crossings.size(); ++k )
				out->midplaneGaugeKnots.push_back( basis.knot( k ) );
			out->midplaneGaugeCrossings = crossings;
		}
	}
	// A content-driven session's unknowns at this state, as the rows solved
	// them: each species' N_s (the electrons' quasineutrality's) and omega.
	if ( contentSystem )
	{
		std::vector<double> const &u = solver->contentState().unknowns;
		if ( u.size() == contentSystem->size() )
		{
			out->contentUnknowns = u;
			meq::ContentSource const *const content = solver->contentSource();
			std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
			for ( std::size_t b = 0; b < contentSystem->ions().size(); ++b )
				out->contentPrefactors[ named[ contentSystem->ions()[ b ] ].name ] =
					contentSystem->prefactor( b, u )->knots();
			out->contentRotation = contentSystem->rotation( u )->knots();
			out->contentElectronMoments = solver->contentState().electronMoments;
			if ( content != nullptr && ( content->plasmaSupportLower() < 0.0 || content->plasmaSupportUpper() > 1.0 ) )
			{
				std::vector<double> const beyond = solver->contentBeyondLabels( state );
				for ( std::size_t s = 0; s < beyond.size(); ++s )
					out->contentBeyondLabels[ named[ s ].name ] = beyond[ s ];
			}
		}
	}
	out->newtonIterations = solver->newtonIterations();
	out->longestCrawl = answerCrawl;
	out->linearTail = answerLinearTail.steps;
	return out;
}

/*
 * EACH LINE'S DELIVERED CONTENT AND ROUTE A's OUTPUTS. The content: 2 pi
 * |span| times the integral of n_s dl/B along the line, Clenshaw-Curtis on
 * each half at the line's own nodes, n_s the content source's at each node,
 * so that it is the content of this state's own density, and the rows'
 * error is its gap from the content asked for. The outputs (the snapshot's
 * ContentLine): omega, phi and every species' n-hat_s and density at the
 * nodes, read off the source at each node's ( R, Psi ) -- phi the
 * quasineutrality root there -- with their x-derivatives at fixed s.
 */
void meq::Run::Impl::deliverContents( meq::EquilibriumSnapshot &snapshot ) const
{
	if ( !snapshot.mirror )
		return;
	if ( heldInForce )
	{
		deliverHeldContents( snapshot );
		return;
	}
	// Any rotating box delivers its contents and angular momentum, a table
	// state's as a content-driven one's: what a transport code's contents
	// for that state are (MANTA-EQUILIBRIUM-PLAN.md section 8.5.9).
	// The plasma's own source, under any coils.
	auto const *rotating = dynamic_cast<meq::NormalisedRotatingSource const *>(
		plasmaSource ? plasmaSource.get() : normalised.get() );
	if ( rotating == nullptr )
		return;
	meq::ContentSource const *content = contentSystem ? solver->contentSource() : nullptr;
	meq::MirrorGeometry const &family = *snapshot.mirror;
	std::size_t const nodes = family.s.size();
	if ( nodes < 3 || nodes % 2 == 0 )
		throw std::logic_error( "meq::Run: a mirror line's nodes are each half's Chebyshev-Gauss-Lobatto "
		                        "nodes, an odd count" );
	std::size_t const middle = ( nodes - 1 )/2;
	std::vector<double> const weights = meq::clenshawCurtisWeights( middle + 1 );
	double const axis = rotating->normalisation(), boundary = rotating->boundaryNormalisation();
	double const span = std::abs( axis - boundary );
	// d/dx at fixed Psi's chain: Psi = 1 - psi_N, and MaNTA's x is psi_N,
	// the band being the whole plasma.
	double const dPsiDx = -1.0;
	double const dpsiDx = boundary - axis;
	std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
	std::vector<meq::Species> const &speciesData = rotating->unnormalised().species();
	std::size_t const species = speciesData.size();
	meq::Profile const *const omegaProfile = rotating->unnormalised().omega();
	// 2 pi |span| int f dl/B along a line, Clenshaw-Curtis on each half.
	auto lineIntegral = [ & ]( meq::MirrorFieldLine const &line, auto const &f )
	{
		double integral = 0.0;
		for ( std::size_t j = 0; j < nodes; ++j )
		{
			double const g = f( j )/line.field[ j ];
			if ( j <= middle )
				integral += 0.5*line.lengthLower*weights[ j ]*g;
			if ( j >= middle )
				integral += 0.5*line.lengthUpper*weights[ j - middle ]*g;
		}
		return 2.0*M_PI*span*integral;
	};
	for ( std::size_t s = 0; s < species; ++s )
	{
		std::vector<double> &out = snapshot.deliveredTemperatures[ named[ s ].name ];
		for ( meq::MirrorFieldLine const &line : family.lines )
			out.push_back( ( *speciesData[ s ].temperature )( 1.0 - line.normalisedFlux ) );
	}
	// THE LINES SHARED OUT OVER THREADS, each writing its own entries: a
	// density is a quasineutral root at every node, and a session's lines
	// number in the hundreds with MaNTA's output points (M-603).
	std::size_t const count = family.lines.size();
	std::vector<std::vector<double>> contents( species, std::vector<double>( count ) );
	std::vector<double> momentum( count );
	forEachIndex( count, [ & ]( std::size_t l )
	{
		meq::MirrorFieldLine const &line = family.lines[ l ];
		for ( std::size_t s = 0; s < species; ++s )
			contents[ s ][ l ] = lineIntegral( line, [ & ]( std::size_t j )
			{
				return rotating->density( s, line.radius[ j ], line.psi );
			} );
		double const omega = omegaProfile ? ( *omegaProfile )( 1.0 - line.normalisedFlux ) : 0.0;
		momentum[ l ] = omega*lineIntegral( line, [ & ]( std::size_t j )
		{
			double inertia = 0.0;
			for ( std::size_t s = 0; s < species; ++s )
				inertia += speciesData[ s ].mass*rotating->density( s, line.radius[ j ], line.psi );
			return inertia*line.radius[ j ]*line.radius[ j ];
		} );
	} );
	for ( std::size_t s = 0; s < species; ++s )
		snapshot.deliveredContents[ named[ s ].name ] = std::move( contents[ s ] );
	snapshot.deliveredAngularMomentum = std::move( momentum );
	if ( content == nullptr )
		return;
	auto contentLine = [ & ]( meq::MirrorFieldLine const &line )
	{
		meq::ContentSource::PointReading reading;
		meq::EquilibriumSnapshot::ContentLine out;
		double const x = 1.0 - line.normalisedFlux;
		out.crossing = ( *content->unnormalised().midplaneCrossing() )( x );
		out.omega = content->rotation()( x );
		out.omegaX = content->rotation().prime( x )*dPsiDx;
		for ( std::size_t s = 0; s < species; ++s )
		{
			std::string const &name = named[ s ].name;
			out.prefactor[ name ] = content->prefactor( s )( x );
			out.prefactorX[ name ] = content->prefactor( s ).prime( x )*dPsiDx;
		}
		for ( std::size_t j = 0; j < nodes; ++j )
		{
			content->read( line.radius[ j ], x, reading );
			double const dRdX = line.radiusPrime[ j ]*dpsiDx;
			out.phi.push_back( reading.y/meq::elementaryCharge );
			out.phiX.push_back( ( reading.dYdPsi*dPsiDx + reading.dYdR*dRdX )/meq::elementaryCharge );
			for ( std::size_t s = 0; s < species; ++s )
			{
				std::string const &name = named[ s ].name;
				double const n0 = content->prefactor( s )( x );
				double const n0Prime = content->prefactor( s ).prime( x );
				double const e = std::exp( reading.a[ s ] );
				out.density[ name ].push_back( n0*e );
				out.densityX[ name ].push_back( e*( ( n0Prime + n0*reading.dAdPsi[ s ] )*dPsiDx
				                                    + n0*reading.dAdR[ s ]*dRdX ) );
			}
		}
		return out;
	};
	snapshot.contentLines.resize( count );
	forEachIndex( count, [ & ]( std::size_t l ) { snapshot.contentLines[ l ] = contentLine( family.lines[ l ] ); } );
	if ( snapshot.outputMirror )
	{
		std::vector<meq::MirrorFieldLine> const &lines = snapshot.outputMirror->lines;
		snapshot.outputContentLines.resize( lines.size() );
		forEachIndex( lines.size(), [ & ]( std::size_t l )
		{
			snapshot.outputContentLines[ l ] = contentLine( lines[ l ] );
		} );
	}
}

/*
 * THE GAUGE'S CROSSING ON EACH LINE: R_0( Psi ) at the line's label, the
 * state's own knots R_0k (border unknowns of the bordered Newton) joined by
 * the gauge's cardinal spline in W = R_0^2/2 as the source reads them
 * (crossingThroughKnots()), so that it is the crossing phi = 0 and n-hat_s
 * are taken at; and dR_0/dpsi = R_0'( Psi ) dPsi/dpsi, Psi = 1 - psi_N and
 * psi_N = ( psi - psi_inner )/( psi_bnd - psi_inner ). The lines shared out
 * over threads, each writing its own entries.
 */
void meq::Run::Impl::deliverGaugeCrossings( meq::EquilibriumSnapshot &snapshot ) const
{
	if ( !snapshot.mirror || snapshot.midplaneGaugeCrossings.empty() || heldInForce )
		return;
	std::shared_ptr<meq::Profile const> const crossing = meq::crossingThroughKnots(
		std::make_shared<meq::CardinalSpline const>( solver->midplaneGaugeLower(), solver->midplaneGaugeUpper(), snapshot.midplaneGaugeCrossings.size() ),
		snapshot.midplaneGaugeCrossings );
	double const dPsiDpsi = -1.0/( snapshot.psiBoundary - snapshot.psiInner );
	auto along = [ & ]( std::vector<meq::MirrorFieldLine> const &lines, std::vector<double> &value,
	                    std::vector<double> &slope )
	{
		value.assign( lines.size(), 0.0 );
		slope.assign( lines.size(), 0.0 );
		forEachIndex( lines.size(), [ & ]( std::size_t l )
		{
			double const x = 1.0 - lines[ l ].normalisedFlux;
			value[ l ] = ( *crossing )( x );
			slope[ l ] = crossing->prime( x )*dPsiDpsi;
		} );
	};
	along( snapshot.mirror->lines, snapshot.gaugeCrossing, snapshot.gaugeCrossingPrime );
	if ( snapshot.outputMirror )
		along( snapshot.outputMirror->lines, snapshot.outputGaugeCrossing, snapshot.outputGaugeCrossingPrime );
}

std::unique_ptr<meq::AdaptiveDomain> meq::Run::Impl::openingDomain() const
{
	return std::make_unique<meq::AdaptiveDomain>( background, levelSet.value, 1, true );
}

std::string meq::Run::Impl::adaptRefusal() const
{
	if ( !adapt.enabled )
		return "the configuration has no [adaptivity]: its mesh is the one it was\n"
		       "     given, and adapt() has no loop to run";
	// THE FITTED PATH REFINES ITS MESH IN PLACE, so the opening mesh an adapt
	// rebuilds from (section 2.1) is not held.
	if ( !domain )
		return "an adaptive run on the fitted path refines its mesh in place and\n"
		       "     holds no opening mesh to rebuild from; adapt() runs on the curved\n"
		       "     path, [boundary.shape] or [boundary.exterior]";
	if ( heldInForce )
		return "a held plasma's operator carries ( 1 - Delta ), and the residual\n"
		       "     estimator is the isotropic one's";
	return sessionRefusal( meq::SessionInput{} );
}

/*
 * RUN::ADAPT() (ADAPTIVE-SESSION-PLAN.md section 2): E of the held state
 * against the target first, and the loop from the opening mesh only above
 * it, to the aim, through resolve()'s transaction with the mesh taken aside
 * too. Stopping on [accuracy] Target, the target is Target and the aim
 * SessionMargin x Target, the hysteresis of section 2.1; stopping on
 * TargetError, both are TargetError.
 */
meq::Run::AdaptReport meq::Run::Impl::adaptSession()
{
	fileBand.reset();   // the file's state's only
	meq::Run::AdaptReport report;
	report.target = servedStop() ? config->getAccuracy().target : adapt.targetError;
	report.aim = stopAim();
	report.generation = generation;
	report.elementsBefore = solveMesh->GetNE();
	report.elementsAfter = report.elementsBefore;
	{
		StateEstimate const held = estimateState( *solver );
		report.estimateBefore = stopEstimate( held.eta, held.interior, held.labelEstimate );
	}
	report.estimateAfter = report.estimateBefore;
	if ( report.estimateBefore <= report.target )
	{
		report.outcome = meq::Run::AdaptReport::Outcome::Unchanged;
		return report;
	}
	adaptFailure.clear();
	int const code = runPhase( [ this ]() { return resolve( meq::SessionInput{}, nullptr, true ); } );
	if ( code != meq::Solved )
	{
		report.outcome = meq::Run::AdaptReport::Outcome::Failed;
		report.reason = adaptFailure.empty() ? "exit code " + std::to_string( code ) : adaptFailure;
		std::fprintf( stderr, "MEQ: the adapt failed: %s.\n"
		                      "     The session is as it was, on mesh generation %llu.\n",
		              report.reason.c_str(), static_cast<unsigned long long>( generation ) );
		return report;
	}
	report.outcome = meq::Run::AdaptReport::Outcome::Adapted;
	report.generation = generation;
	report.cycles = static_cast<int>( history.size() );
	report.elementsAfter = solveMesh->GetNE();
	report.estimateAfter = stopEstimate( history.back().eta, history.back().interiorEstimate,
	                                     history.back().label );
	std::printf( "MEQ: adapted to mesh generation %llu: %s %.4e above %s = %.4e -> %.4e at or below %.4e, "
	             "%d -> %d elements in %d cycles from the opening mesh\n",
	             static_cast<unsigned long long>( generation ), servedStop() ? "E" : "eta",
	             report.estimateBefore, servedStop() ? "Target" : "TargetError", report.target,
	             report.estimateAfter, report.aim, report.elementsBefore, report.elementsAfter, report.cycles );
	return report;
}

/*
 * MC-7: THE CONTENTS AND phi IN FORCE, from an input: whether a session is
 * content-driven is fixed for it (MANTA-EQUILIBRIUM-PLAN.md section 8.5.9),
 * so an input that states no content keeps the ones in force, and one that
 * states them states every species' and the angular momentum with them.
 */
void meq::Run::Impl::takeContents( meq::SessionInput const &input )
{
	if ( input.species.empty() && input.angularMomentum.x.empty() )
		return;
	meq::BandProfiles given;
	for ( auto const &entry : input.species )
		for ( meq::AnalyticMaxwellian const &m : entry.second.maxwellians )
			if ( !m.content.x.empty() )
				given[ entry.first ] = m.content;
	if ( given.empty() && input.angularMomentum.x.empty() )
		return;
	if ( given.empty() || input.angularMomentum.x.empty() )
		throw std::invalid_argument( "a content-driven session states every ion's content and the "
		                             "angular momentum together: omega is MEQ's, from the angular "
		                             "momentum (MANTA-EQUILIBRIUM-PLAN.md section 8.5)" );
	if ( !contentsInForce.empty() && given.size() != contentsInForce.size() )
		throw std::invalid_argument( "a content-driven session states every ion's content at every "
		                             "resolve that states one" );
	contentsInForce = given;
	angularMomentumInForce = input.angularMomentum;
}

void meq::Run::Impl::takeHeld( meq::SessionInput const &input )
{
	if ( !input.held.empty() )
	{
		heldInForce = std::make_shared<meq::SessionInput const>( input );
		heldDigest = meq::heldDigest( input );
		contentsInForce.clear();
		angularMomentumInForce = {};
		return;
	}
	// A content stated ends the held plasma: a state's plasma is the last one
	// stated whole.
	if ( !input.angularMomentum.x.empty() )
	{
		heldInForce.reset();
		heldDigest = 0;
	}
	if ( !heldInForce )
		return;
	std::string const slot = !input.profiles.empty() ? input.profiles.begin()->first
		: !input.bandProfiles.empty() ? input.bandProfiles.begin()->first : std::string();
	if ( !slot.empty() )
		throw std::invalid_argument( "the plasma is held (SessionInput::held), and its source does not read the table "
		                             "\"" + slot + "\": state the held plasma again, or a content in its place" );
}

std::shared_ptr<meq::PressureSource> meq::Run::Impl::buildHeldSource( meq::RotatingSource const &tables )
{
	if ( config->getSource().labelExtension.smooth )
		throw std::invalid_argument( "[source.extension] continues tables past the labels, and a held plasma has none" );
	if ( config->getDiscretisation().tauFollowsReaction > 0.0 )
		throw std::invalid_argument( "[discretisation] TauFollowsReaction reads d2F/dpsi2, which a held plasma's pressure "
		                             "does not give: remove the key" );
	if ( config->getSource().anisotropy.given )
		throw std::invalid_argument( "[source.anisotropy] prescribes a Delta, and a held plasma's is its own pressure's" );
	if ( config->getSource().getRotating().ggPrime != 0.0 || !config->getSource().getRotating().ggPrimeFile.empty() )
		throw std::invalid_argument( "[source] GGPrime states a toroidal field, which a held plasma's pressure does not carry" );
	if ( wantVtk )
		throw std::invalid_argument( "[output] VTK writes q relabelled as B, and a held plasma's q is ( 1 - Delta )/R "
		                             "grad psi: the .nc's B has 1 - Delta divided out" );
	if ( !heldPressure )
	{
		std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
		std::vector<meq::HeldIdentity> identities;
		for ( std::size_t s = 0; s < named.size(); ++s )
			identities.push_back( { named[ s ].name, tables.species()[ s ].mass,
			                        tables.species()[ s ].charge*meq::elementaryCharge } );
		meq::HeldPlasma plasma = meq::heldPlasma( *heldInForce, identities );
		meq::HeldFields const &held = heldInForce->held;
		if ( !( held.low <= -config->getSource().axialEdge && held.high >= config->getSource().axialEdge ) )
			throw std::invalid_argument( "a held plasma: the potential is on z in [ " + std::to_string( held.low ) + ", "
			                             + std::to_string( held.high ) + " ] m, which does not hold the box, |z| <= "
			                             + std::to_string( config->getSource().axialEdge ) );
		bool const cells = std::any_of( plasma.species.begin(), plasma.species.end(),
			[]( meq::HeldSpecies const &one ) { return !one.surfaces.empty(); } );
		auto const built = std::make_shared<meq::DistributionPressure>( std::move( plasma ) );
		if ( cells )
			built->tabulate( built->ranges( meq::pressureSamples( meq::TransportCells( held.faces, held.degree ), heldStart ),
			                                held.fieldNodes, held.margin ), held.potentialNodes );
		heldPressure = built;
	}
	// The labels are the solve's to set; any two that differ make a source.
	return std::make_shared<meq::PressureSource>( heldPressure, psiAxisGuess, psiAxisGuess - 1.0, tables.mu0() );
}

void meq::Run::Impl::writeHeldLines( meq::NetCDFWriter &writer )
{
	using Line = meq::EquilibriumSnapshot::HeldLine;
	std::vector<Line> const lines = currentSnapshot ? currentSnapshot->heldLines : readHeldLines();
	char const *const dimension = "held_line";
	auto const column = [ & ]( std::string const &name, auto const &of, std::string const &what, char const *units )
	{
		std::vector<double> values;
		for ( Line const &line : lines )
			values.push_back( of( line ) );
		writer.vector( dimension, name, values, what, units );
	};
	column( "held_line_psi_N", []( Line const &l ) { return l.psiN; },
	        "psi_N of each traced field line, 0 at the inner label: the transport cells' nodes", "1" );
	for ( auto const &entry : lines.front().content )
		column( "held_content_" + variableName( entry.first ), [ & ]( Line const &l ) { return l.content.at( entry.first ); },
		        "the content the answer delivers of " + entry.first + " per unit psi_N, V' < n >", "1" );
	column( "held_angular_momentum", []( Line const &l ) { return l.angularMomentum; },
	        "the angular momentum the answer delivers per unit psi_N, omega V' < sum_s m_s n_s R^2 >", "kg m^2/s" );
	column( "held_residual_charge", []( Line const &l ) { return l.residualCharge; },
	        "the line's largest | sum_s Z_s n_s |/( sum_s | Z_s | n_s/2 )", "1" );
	column( "held_residual_charge_z", []( Line const &l ) { return l.residualChargeZ; }, "where that is", "m" );
	column( "held_delta_low", []( Line const &l ) { return l.deltaLow; }, "Delta's least on the line", "1" );
	column( "held_delta_high", []( Line const &l ) { return l.deltaHigh; },
	        "Delta's greatest on the line: the firehose limit is one", "1" );
	column( "held_delta_high_z", []( Line const &l ) { return l.deltaHighZ; }, "where that is", "m" );
	column( "held_mirror_margin", []( Line const &l ) { return l.mirrorMargin; },
	        "the line's least d( ( 1 - Delta ) B )/dB: the mirror limit is zero", "1" );
	column( "held_mirror_margin_z", []( Line const &l ) { return l.mirrorMarginZ; }, "where that is", "m" );
	for ( auto const &entry : lines.front().continuation )
		column( "held_continuation_" + variableName( entry.first ),
		        [ & ]( Line const &l ) { return l.continuation.at( entry.first ); },
		        "how far below an open edge f of " + entry.first + " is read on the line, in cells", "1" );
	auto const firehose = std::max_element( lines.begin(), lines.end(),
		[]( Line const &a, Line const &b ) { return a.deltaHigh < b.deltaHigh; } );
	auto const mirror = std::min_element( lines.begin(), lines.end(),
		[]( Line const &a, Line const &b ) { return a.mirrorMargin < b.mirrorMargin; } );
	writer.attribute( "least_firehose_margin", 1.0 - firehose->deltaHigh );
	writer.attribute( "least_firehose_margin_psi_N", firehose->psiN );
	writer.attribute( "least_firehose_margin_z", firehose->deltaHighZ );
	writer.attribute( "least_mirror_margin", mirror->mirrorMargin );
	writer.attribute( "least_mirror_margin_psi_N", mirror->psiN );
	writer.attribute( "least_mirror_margin_z", mirror->mirrorMarginZ );
}

meq::Run::Impl::HeldDelivery meq::Run::Impl::heldDelivery( meq::MirrorFieldLine const &line, double psiN ) const
{
	std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
	meq::DistributionPressure const &pressure = *heldPressure;
	std::size_t const nodes = line.radius.size(), middle = ( nodes - 1 )/2;
	std::vector<double> const weights = meq::clenshawCurtisWeights( middle + 1 );
	double const span = std::abs( solver->psiBoundary() - solver->psiAxis() );
	HeldDelivery out;
	out.content.assign( named.size(), 0.0 );
	double inertia = 0.0;
	for ( std::size_t j = 0; j < nodes; ++j )
	{
		double const radius = line.radius[ j ], z = line.z[ j ], field = line.field[ j ];
		// 2 pi | span | dl/B: Clenshaw and Curtis's rule on each half.
		double const weight = 2.0*M_PI*span*0.5*( ( j <= middle ? line.lengthLower*weights[ j ] : 0.0 )
			+ ( j >= middle ? line.lengthUpper*weights[ j - middle ] : 0.0 ) )/field;
		double net = 0.0, total = 0.0;
		for ( std::size_t s = 0; s < named.size(); ++s )
		{
			double const density = pressure.species( s, psiN, radius, z, field ).density;
			out.content[ s ] += weight*density;
			inertia += weight*named[ s ].mass*density*radius*radius;
			net += named[ s ].charge*density;
			total += 0.5*std::abs( named[ s ].charge )*density;
		}
		if ( total > 0.0 && std::abs( net )/total > out.residualCharge )
		{
			out.residualCharge = std::abs( net )/total;
			out.residualChargeZ = z;
		}
	}
	out.angularMomentum = pressure.rotation( psiN )*inertia;
	return out;
}

/*
 * A HELD PLASMA'S LINES IN ROUTE A's TERMS (EquilibriumSnapshot::ContentLine):
 * omega, phi, R_0 and the densities as they were handed, read at the answer's
 * own nodes, with x-derivatives at fixed s: through psi_N, which is x, and
 * through the node's R( x ), Z( x ) and B( x ), the band map's motion. Each
 * line its own entries, so that the bits do not move with the count.
 */
void meq::Run::Impl::deliverHeldContents( meq::EquilibriumSnapshot &snapshot ) const
{
	std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
	meq::DistributionPressure const &pressure = *heldPressure;
	double const dpsiDx = snapshot.psiBoundary - snapshot.psiInner;
	auto const along = [ & ]( std::vector<meq::MirrorFieldLine> const &lines,
	                          std::vector<meq::EquilibriumSnapshot::ContentLine> &out, std::vector<double> &crossing,
	                          std::vector<double> &crossingPrime )
	{
		out.assign( lines.size(), {} );
		crossing.assign( lines.size(), 0.0 );
		crossingPrime.assign( lines.size(), 0.0 );
		forEachIndex( lines.size(), [ & ]( std::size_t l )
		{
			meq::MirrorFieldLine const &line = lines[ l ];
			meq::EquilibriumSnapshot::ContentLine &here = out[ l ];
			double const x = line.normalisedFlux;
			std::size_t const nodes = line.radius.size(), middle = ( nodes - 1 )/2;
			meq::CellwiseValue const omega = pressure.rotationReading( x ), r0 = pressure.midplaneReading( x );
			here.omega = omega.value;
			here.omegaX = omega.slope;
			here.crossing = crossing[ l ] = r0.value;
			crossingPrime[ l ] = r0.slope/dpsiDx;
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				meq::PotentialReading const phi = pressure.potentialReading( x, line.z[ j ] );
				here.phi.push_back( phi.value );
				here.phiX.push_back( phi.byPsi + phi.byZ*line.zPrime[ j ]*dpsiDx );
			}
			HeldDelivery const delivered = heldDelivery( line, x );
			here.angularMomentum = delivered.angularMomentum;
			here.residualCharge = delivered.residualCharge;
			for ( std::size_t s = 0; s < named.size(); ++s )
			{
				std::string const &name = named[ s ].name;
				here.content[ name ] = delivered.content[ s ];
				meq::DensityReading const rest = pressure.densityAtRest( s, x, line.field[ middle ] );
				here.prefactor[ name ] = rest.value;
				here.prefactorX[ name ] = rest.byPsi + rest.byField*line.fieldPrime[ middle ]*dpsiDx;
				std::vector<double> &density = here.density[ name ], &densityX = here.densityX[ name ];
				for ( std::size_t j = 0; j < nodes; ++j )
				{
					meq::DensityReading const n = pressure.density( s, x, line.radius[ j ], line.z[ j ], line.field[ j ] );
					density.push_back( n.value );
					densityX.push_back( n.byPsi + dpsiDx*( n.byRadius*line.radiusPrime[ j ] + n.byZ*line.zPrime[ j ]
					                                       + n.byField*line.fieldPrime[ j ] ) );
				}
			}
		} );
	};
	along( snapshot.mirror->lines, snapshot.contentLines, snapshot.gaugeCrossing, snapshot.gaugeCrossingPrime );
	if ( snapshot.outputMirror )
		along( snapshot.outputMirror->lines, snapshot.outputContentLines, snapshot.outputGaugeCrossing,
		       snapshot.outputGaugeCrossingPrime );
	for ( meq::EquilibriumSnapshot::ContentLine const &line : snapshot.contentLines )
	{
		for ( auto const &entry : line.content )
			snapshot.deliveredContents[ entry.first ].push_back( entry.second );
		snapshot.deliveredAngularMomentum.push_back( line.angularMomentum );
	}
}

std::vector<meq::EquilibriumSnapshot::HeldLine> meq::Run::Impl::readHeldLines()
{
	std::vector<double> const labels = meq::TransportCells( heldInForce->held.faces, heldInForce->held.degree ).nodes();
	// Off the band the answer's own lines are read off, at its counts, which
	// the first state's lines settle.
	if ( !mirrorDecisions.complete() )
		static_cast<void>( bandMirror() );
	meq::MirrorDecisions const &d = mirrorDecisions;
	meq::MirrorGeometry const family = bandFamily( labels, d.bandPsiNodes, d.bandSigmaNodes, d.bandSigmaDomains, d.nodes );
	std::size_t const nodes = family.s.size();
	double const mu0 = config->getSource().permeability();
	std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
	std::size_t const species = named.size();
	meq::DistributionPressure const &pressure = *heldPressure;
	std::vector<meq::EquilibriumSnapshot::HeldLine> out( labels.size() );
	// Each line its own entries, so that the bits do not move with the count.
	forEachIndex( labels.size(), [ & ]( std::size_t l )
	{
		meq::MirrorFieldLine const &line = family.lines[ l ];
		meq::EquilibriumSnapshot::HeldLine &here = out[ l ];
		here.psiN = labels[ l ];
		here.deltaLow = std::numeric_limits<double>::infinity();
		here.deltaHigh = -std::numeric_limits<double>::infinity();
		here.mirrorMargin = std::numeric_limits<double>::infinity();
		std::vector<double> furthest( species, 0.0 );
		for ( std::size_t j = 0; j < nodes; ++j )
		{
			double const radius = line.radius[ j ], z = line.z[ j ], field = line.field[ j ];
			for ( std::size_t s = 0; s < species; ++s )
				furthest[ s ] = std::max( furthest[ s ], pressure.continuation( s, l, radius, z, field ) );
			meq::PressureValue const p = pressure.at( labels[ l ], radius, z, field );
			double const delta = mu0*p.byField/field, margin = 1.0 - mu0*p.fieldField;
			here.deltaLow = std::min( here.deltaLow, delta );
			if ( delta > here.deltaHigh )
			{
				here.deltaHigh = delta;
				here.deltaHighZ = z;
			}
			if ( margin < here.mirrorMargin )
			{
				here.mirrorMargin = margin;
				here.mirrorMarginZ = z;
			}
		}
		HeldDelivery const delivered = heldDelivery( line, labels[ l ] );
		here.angularMomentum = delivered.angularMomentum;
		here.residualCharge = delivered.residualCharge;
		here.residualChargeZ = delivered.residualChargeZ;
		for ( std::size_t s = 0; s < species; ++s )
		{
			here.content[ named[ s ].name ] = delivered.content[ s ];
			auto const stated = heldInForce->species.find( named[ s ].name );
			if ( stated != heldInForce->species.end() && !stated->second.numerical.empty() )
				here.continuation[ named[ s ].name ] = furthest[ s ];
		}
	} );
	return out;
}

int meq::Run::Impl::resolve( meq::SessionInput const &input,
                             std::shared_ptr<meq::EquilibriumSnapshot const> const &warm,
                             bool adapting )
{
	// A restart file's band answers the file's state only (fileBand).
	fileBand.reset();
	// THE STATE TO START FROM, captured before anything is taken aside: the
	// caller's snapshot, or the one this run holds.
	std::shared_ptr<meq::EquilibriumSnapshot const> const start
		= warm ? warm : std::shared_ptr<meq::EquilibriumSnapshot const>( captureState() );

	// THE TRANSACTION. Everything a solve phase writes goes aside, and comes
	// back unless the solve below succeeds -- however it ends, RunExit
	// included. An adapt takes the mesh aside too (HeldMesh), declared first
	// so that it outlives the solver SolvedState holds, which is built on it.
	struct Transaction
	{
		Impl &impl;
		bool const adapting;
		HeldMesh<Impl> mesh;
		SolvedState<Impl> saved;
		bool committed = false;
		Transaction( Impl &in, bool adaptingIn ) : impl( in ), adapting( adaptingIn )
		{
			saved.swapWith( impl );
			if ( adapting )
				mesh.swapWith( impl );
			impl.remesh = adapting;
			impl.adaptWarm = adapting;
		}
		~Transaction()
		{
			impl.sessionWarm.reset();
			impl.sessionGuess.reset();
			impl.sessionStallLimit = 0;
			impl.sessionHold = false;
			impl.cacheDonor = nullptr;
			impl.remesh = true;
			impl.adaptWarm = false;
			if ( !committed )
			{
				saved.swapWith( impl );
				if ( adapting )
					mesh.swapWith( impl );
			}
		}
	} transaction( *this, adapting );
	sequence = transaction.saved.sequence;
	// The phase clocks start now: a resolve has no setup, and the solve phase's
	// wall is read against `started`.
	started = std::chrono::steady_clock::now();
	startedCpu = cpuNow();

	try
	{
		// THE TABLES: the run's, the slots handed over replacing theirs, and
		// the band tables extended to the labels by the run's own map (MC-3)
		// into the slots they name -- a slot handed over both ways refused.
		for ( auto const &entry : input.bandProfiles )
			if ( input.profiles.count( entry.first ) != 0 )
				throw std::invalid_argument( "the slot \"" + entry.first + "\" is given both as a table and "
				                             "as a band table: give one" );
		// The band tables in force are re-extended whole, so that the report
		// and the .nc's `band_tables` name every one.
		profiles = transaction.saved.profiles;
		bandsInForce = transaction.saved.bandsInForce;
		for ( auto const &entry : bandsInForce )
			profiles.erase( entry.first );
		for ( auto const &entry : input.profiles )
		{
			bandsInForce.erase( entry.first );
			profiles[ entry.first ] = entry.second;
		}
		for ( auto const &entry : input.bandProfiles )
		{
			profiles.erase( entry.first );
			bandsInForce[ entry.first ] = entry.second;
		}
		bandTablesInto( *config, bandsInForce, profiles, bandSummary );
		/*
		 * MC-7: THE CONTENTS AND phi IN FORCE. Whether a session is
		 * content-driven is fixed for it (MANTA-EQUILIBRIUM-PLAN.md section
		 * 8.5.9): a resolve that states no content keeps the last ones, and
		 * one that states them states every species'.
		 */
		contentsInForce = transaction.saved.contentsInForce;
		angularMomentumInForce = transaction.saved.angularMomentumInForce;
		takeContents( input );
		// The warm unknowns: the start's, where it is a content state of this
		// session's system.
		contentUnknownsWarm = start->contentUnknowns;
		// The tables are inputs: what this state answers is the configuration
		// at these tables, and a .nc written from it says so (M-480's
		// comparison).
		/*
		 * AN-7: THE HELD PLASMA IN FORCE, and its pressure's table: the
		 * start's own where it answers the same input, so that a resolve from
		 * an answer starts at it, and otherwise one made to hold the start.
		 * Either way a function of the input and the start alone.
		 */
		heldInForce = transaction.saved.heldInForce;
		heldDigest = transaction.saved.heldDigest;
		takeHeld( input );
		if ( heldInForce && start->heldDigest == heldDigest )
			heldPressure = start->heldPressure;
		if ( heldInForce && !heldPressure )
		{
			mfem::Vector state( static_cast<int>( start->state.size() ) );
			std::copy( start->state.begin(), start->state.end(), state.HostWrite() );
			// B at the start is its own law's.
			std::unique_ptr<meq::PressureSource const> const own = start->heldPressure
				? std::make_unique<meq::PressureSource const>( start->heldPressure, start->psiInner, start->psiBoundary,
				                                               config->getSource().permeability() )
				: nullptr;
			heldStart = transaction.saved.solver->plasmaPoints( state, start->psiInner, start->psiBoundary, own.get() );
		}
		inputDigest = inputFingerprint( inputDocumentText, profiles, heldCrossing, contentsInForce,
		                                angularMomentumInForce, heldDigest );
		buildSources();
		heldStart.clear();
	}
	catch ( std::exception const &error )
	{
		std::fprintf( stderr, "MEQ: %s\n", error.what() );
		return ConfigurationError;
	}

	// THE BORDER'S SEEDS ARE THE WARM STATE'S, as a restart takes them from
	// its file and an adaptive cycle from the last.
	if ( normalised && !config->getSource().supportIsBox() )
		psiAxisGuess = start->psiAxis;
	/*
	 * AN ADAPT'S SOLVE IS THE LOOP RUN AGAIN FROM THE OPENING MESH, ITS FIRST
	 * CYCLE WARM FROM THE HELD ANSWER as any later cycle is from the one
	 * before (ADAPTIVE-SESSION-PLAN.md section 2.1): that answer copied out
	 * onto its own mesh, and the opening mesh's D_h cut again from the
	 * background, which the curved path never refines. A box's labels are
	 * read off the transferred state, as on any later cycle.
	 */
	if ( adapting )
	{
		keepPreviousAnswer( *transaction.saved.solver, *transaction.mesh.solveMesh, true,
		                    transaction.mesh.pathSearchLength, transaction.mesh.domain->gammaHAttribute() );
		try
		{
			domain = openingDomain();
		}
		catch ( std::exception const &error )
		{
			adaptFailure = std::string( "the opening mesh could not be cut again: " ) + error.what();
			return SolveFailed;
		}
		generation = transaction.mesh.generation + 1;
		generationMesh.reset();
	}
	if ( start->xPointLocated )
	{
		xPointSeedR = start->xPointR;
		xPointSeedZ = start->xPointZ;
	}
	if ( start->hasProfileScale )
		profileScaleSeed = start->profileScale;
	if ( toroidalDriven && !start->gSquaredKnots.empty() )
	{
		// As the restart takes the file's g^2: at the snapshot's knots, which
		// the loop reads at its own.
		auto field = std::make_shared<meq::ToroidalFieldSpline>( start->gSquaredKnots );
		field->setValues( start->gSquaredValues );
		toroidalField = field;
	}

	sessionWarm = start;
	if ( input.stallLimit < 0 )
	{
		std::fprintf( stderr, "MEQ: a resolve's stall limit is a count of crawls, 0 to run on: %d\n",
		              input.stallLimit );
		return ConfigurationError;
	}
	sessionStallLimit = input.stallLimit;
	/*
	 * A HOLD REINSTATES ITS SNAPSHOT AT THE INPUTS IT ANSWERS, OR NOTHING: a
	 * state taken as the answer to other inputs would be served as theirs.
	 */
	if ( input.hold
	     && ( !warm || warm->inputFingerprint.empty() || warm->inputFingerprint != inputDigest ) )
	{
		std::fprintf( stderr, "MEQ: a hold reinstates a snapshot at the inputs it was solved at: %s\n",
		              warm ? "these inputs are not the ones it answers" : "no snapshot was named" );
		return ConfigurationError;
	}
	sessionHold = input.hold;
	// psi_c and the spare are the held mesh's: an adapt's solver takes
	// neither.
	cacheDonor = adapting ? nullptr : transaction.saved.solver.get();
	if ( !adapting && solverReusable() )
		reusable = std::move( spareSolver );
	int const code = solve();
	if ( code != nextPhase )
	{
		// The failed attempt's solver goes with the transaction; a spare
		// the attempt never reached stays the spare.
		if ( reusable )
			spareSolver = std::move( reusable );
		if ( adapting )
			adaptFailure = "its solve failed (exit code " + std::to_string( code ) + ")";
		return code;
	}
	/*
	 * AN ADAPT THAT DOES NOT REACH THE TARGET IS A FAILED ONE, undone with
	 * the rest: the loop ran out of cycles, or marked nothing, above it.
	 */
	if ( adapting && ( history.empty() || !( history.back().eta >= 0.0 )
	                   || stopEstimate( history.back().eta, history.back().interiorEstimate, history.back().label )
	                          > stopAim() ) )
	{
		char line[ 160 ];
		std::snprintf( line, sizeof line, "%s = %.4e after %zu cycles, above %s = %.4e",
		               servedStop() ? "E" : "eta",
		               history.empty() ? -1.0
		                               : stopEstimate( history.back().eta, history.back().interiorEstimate,
		                                               history.back().label ),
		               history.size(), servedStop() ? "SessionMargin x Target" : "TargetError", stopAim() );
		adaptFailure = line;
		return SolveFailed;
	}

	// THE BAND IS A FUNCTION OF THE STATE AND THE DECISIONS: a resolve that
	// left the state bit-equal -- no Newton step, the same inputs, the same
	// psi_inner, psi_boundary, gauge crossings and exterior -- keeps the band
	// it had, and so serves the same open field lines to the bit. Any other
	// resolve starts without one.
	if ( !adapting && transaction.saved.solvedBand && transaction.saved.solver
	     && solver->newtonIterations() == 0 && transaction.saved.inputDigest == inputDigest )
	{
		meq::GradShafranovSolver const &before = *transaction.saved.solver;
		mfem::Vector const &a = before.state();
		mfem::Vector const &b = solver->state();
		bool const same = a.Size() == b.Size()
		                  && std::equal( a.HostRead(), a.HostRead() + a.Size(), b.HostRead() )
		                  && before.psiAxis() == solver->psiAxis()
		                  && before.psiBoundary() == solver->psiBoundary()
		                  && before.midplaneGaugeCrossings() == solver->midplaneGaugeCrossings()
		                  && before.exteriorCoefficients() == solver->exteriorCoefficients();
		if ( same )
			solvedBand = bandOnThisSolver( transaction.saved.solvedBand );
	}
	// THE EXACT RESTART FROM A SNAPSHOT keeps that snapshot's band, by the
	// same test against the snapshot's own state: what was solved between
	// the snapshot and this resolve leaves no trace in its lines.
	if ( !solvedBand && start && start->band && solver->newtonIterations() == 0
	     && start->inputFingerprint == inputDigest )
	{
		mfem::Vector const &b = solver->state();
		bool const same = static_cast<std::size_t>( b.Size() ) == start->state.size()
		                  && std::equal( b.HostRead(), b.HostRead() + b.Size(), start->state.begin() )
		                  && ( start->hasPsiInner ? start->psiInner == solver->psiAxis()
		                                          : start->psiAxis == solver->psiAxis() )
		                  && start->psiBoundary == solver->psiBoundary()
		                  && start->midplaneGaugeCrossings == solver->midplaneGaugeCrossings()
		                  && start->exteriorCoefficients == solver->exteriorCoefficients();
		if ( same )
		{
			// And the next band starts from it, as it would have had this
			// state never been left.
			// A copy, so that a tangent's refactorisation lands in this
			// run's band and not in the snapshot's, posed on this solver.
			solvedBand = bandOnThisSolver(
				std::static_pointer_cast<meq::Run::InverseBandResult const>( start->band ) );
			lastBand = solvedBand;
		}
	}

	// The state this resolve replaced: its solver is the next spare, with the
	// sources it points at. An adapt's is the old mesh's, and goes with it,
	// and so does any spare.
	if ( adapting )
	{
		spareSolver.reset();
		spareSources = SpareSources{};
	}
	else
	{
		spareSolver = std::move( transaction.saved.solver );
		spareSources = SpareSources{ transaction.saved.source, transaction.saved.normalised,
		                             transaction.saved.plasmaSource,
		                             transaction.saved.toroidalDriven };
	}
	reusable.reset();
	/*
	 * A HOLD IS ITS SNAPSHOT: the state, the labels and the gauge's knots
	 * the bits it holds, checked here, and the run's snapshot that very
	 * object, under its own sequence, so a caller comparing sequences sees
	 * the state it asked for and its extraction is not done twice.
	 */
	if ( sessionHold )
	{
		mfem::Vector const &held = solver->state();
		bool const same = solver->newtonIterations() == 0
		                  && static_cast<std::size_t>( held.Size() ) == start->state.size()
		                  && std::equal( held.HostRead(), held.HostRead() + held.Size(), start->state.begin() )
		                  && solver->midplaneGaugeCrossings() == start->midplaneGaugeCrossings
		                  && solver->psiBoundary() == start->psiBoundary
		                  && ( !start->hasPsiInner || solver->psiAxis() == start->psiInner );
		if ( !same )
			throw std::logic_error( "meq::Run::resolve(): a held snapshot did not come back to the bit" );
		sequence = start->sequence;
		currentSnapshot = start;
	}
	else
		sequence = ++issuedSequence;
	transaction.committed = true;
	return nextPhase;
}

namespace
{
	/*
	 * THE CONTENT AS THE BAND TABLES MEQ's SOURCE READS (MANTA-EQUILIBRIUM-
	 * PLAN.md, DM3 and route A): each species' one Maxwellian into its
	 * Density and Temperature slots, the rotation into Omega, beside
	 * `bandProfiles`. A CONTENT and the angular momentum are carried through to
	 * the content-driven solve, which reads them as moments; beside them
	 * omega is MEQ's unknown, so a rotation is refused, and the ions share
	 * one temperature. What the source cannot take -- a second Maxwellian, an
	 * f_s on cells, species rotating differently -- and a slot stated twice
	 * are refused, by name, as @a refusal, with no input returned. A held
	 * plasma passes through: its source reads all of them.
	 */
	meq::SessionInput bandContent( meq::SessionInput const &input, std::string &refusal )
	{
		// A held plasma is read whole, by meq::heldPlasma().
		if ( !input.held.empty() )
			return input;
		meq::SessionInput out;
		out.profiles = input.profiles;
		out.bandProfiles = input.bandProfiles;
		out.angularMomentum = input.angularMomentum;
		out.stallLimit = input.stallLimit;
		out.hold = input.hold;
		auto state = [ & ]( std::string const &slot, meq::BandProfile const &table )
		{
			if ( table.x.empty() || !refusal.empty() )
				return;
			if ( out.bandProfiles.count( slot ) != 0 || out.profiles.count( slot ) != 0 )
			{
				refusal = "\"" + slot + "\" is stated twice, by a table and by the content";
				return;
			}
			out.bandProfiles[ slot ] = table;
		};
		auto same = []( meq::BandProfile const &a, meq::BandProfile const &b )
		{
			return a.x == b.x && a.width == b.width && a.value == b.value && a.derivative == b.derivative;
		};
		bool contentDriven = !input.angularMomentum.x.empty();
		for ( auto const &entry : input.species )
			for ( meq::AnalyticMaxwellian const &m : entry.second.maxwellians )
				contentDriven = contentDriven || !m.content.x.empty();
		meq::BandProfile const *rotation = nullptr;
		meq::BandProfile const *ionTemperature = nullptr;
		std::string rotating, firstIon;
		for ( auto const &entry : input.species )
		{
			std::string const &name = entry.first;
			meq::SpeciesContent const &content = entry.second;
			if ( content.maxwellians.size() > 1 )
				refusal = "species \"" + name + "\" is a sum of "
				          + std::to_string( content.maxwellians.size() ) + " Maxwellians, which is read of a "
				          "held plasma alone (SessionInput::held)";
			else if ( !content.numerical.empty() )
				refusal = "species \"" + name + "\" states an f_s on cells, which is read of a held plasma alone "
				          "(SessionInput::held)";
			if ( !refusal.empty() )
				return {};
			if ( content.maxwellians.empty() )
				continue;
			meq::AnalyticMaxwellian const &maxwellian = content.maxwellians.front();
			if ( !maxwellian.content.x.empty() && !maxwellian.density.x.empty() )
				refusal = "species \"" + name + "\" states both its content and its density; a Maxwellian's amount "
				          "is one of the two";
			if ( contentDriven && !maxwellian.rotation.x.empty() )
				refusal = "species \"" + name + "\" states a rotation beside a content: omega is MEQ's, found from "
				          "the angular momentum (route A)";
			if ( !refusal.empty() )
				return {};
			// A CONTENT is read by the content-driven solve, not by a slot
			// (MANTA-EQUILIBRIUM-PLAN.md section 8.5): it is carried through.
			if ( !maxwellian.content.x.empty() )
			{
				meq::AnalyticMaxwellian carried;
				carried.content = maxwellian.content;
				out.species[ name ].maxwellians.push_back( carried );
				// One T_i: every ion stating a content states the same.
				if ( !maxwellian.temperature.x.empty() )
				{
					if ( ionTemperature == nullptr )
					{
						ionTemperature = &maxwellian.temperature;
						firstIon = name;
					}
					else if ( !same( *ionTemperature, maxwellian.temperature ) )
						refusal = "ions \"" + firstIon + "\" and \"" + name + "\" state different temperatures, "
						          "and route A's ions share one T_i";
				}
			}
			state( "species." + name + ".Density", maxwellian.density );
			state( "species." + name + ".Temperature", maxwellian.temperature );
			if ( !maxwellian.rotation.x.empty() )
			{
				if ( rotation == nullptr )
				{
					rotation = &maxwellian.rotation;
					rotating = name;
				}
				else if ( !same( *rotation, maxwellian.rotation ) )
					refusal = "species \"" + rotating + "\" and \"" + name + "\" rotate differently, "
					          "and MEQ's rotating source has one omega for every species";
			}
			if ( !refusal.empty() )
				return {};
		}
		if ( rotation != nullptr )
			state( "Omega", *rotation );
		if ( !refusal.empty() )
			return {};
		return out;
	}
}

void meq::Run::setContentChord( double theta, int uses )
{
	impl->contentChordTheta = theta;
	impl->contentChordUses = uses;
}

bool meq::Run::selectContentMomentOrders()
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::selectContentMomentOrders(): there is no solved state" );
	Impl &m = *impl;
	if ( !m.solver || m.solver->contentSource() == nullptr )
		return false;
	m.solver->selectMomentOrders( m.solver->state() );
	m.momentOrderSelection = m.solver->momentOrderSelection();
	return m.momentOrderSelection != nullptr;
}

void meq::Run::releaseSpareSolver()
{
	impl->spareSolver.reset();
	impl->spareSources = {};
}

int meq::Run::resolve( SessionInput const &given,
                       std::shared_ptr<EquilibriumSnapshot const> const &warm )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::resolve(): there is no solved state to re-solve from; "
		                        "prepare() and solve() first" );
	if ( warm && warm->session != impl->sessionId )
		throw std::invalid_argument( "meq::Run::resolve(): that snapshot is another run's; "
		                             "its state is numbered by that run's mesh" );
	if ( warm && warm->generation != impl->generation )
		throw std::invalid_argument( "meq::Run::resolve(): that snapshot is of mesh generation "
		                             + std::to_string( warm->generation ) + " and this run holds generation "
		                             + std::to_string( impl->generation ) + " (adapt()): its state is "
		                             "numbered by the older mesh" );
	std::string contentRefusal;
	SessionInput const input = bandContent( given, contentRefusal );
	if ( !contentRefusal.empty() )
	{
		std::fprintf( stderr, "MEQ: this content cannot be resolved: %s.\n"
		                      "     Its solved state is unchanged.\n", contentRefusal.c_str() );
		return ConfigurationError;
	}
	std::string const refusal = impl->sessionRefusal( input );
	if ( !refusal.empty() )
	{
		std::fprintf( stderr, "MEQ: this run cannot be re-solved in memory: %s.\n"
		                      "     Its solved state is unchanged.\n", refusal.c_str() );
		return ConfigurationError;
	}
	int const code = runPhase( [ & ]() { return impl->resolve( input, warm ); } );
	if ( code == Solved )
		stage = Stage::Solved;
	return code;
}

meq::Run::AdaptReport meq::Run::adapt()
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::adapt(): there is no solved state to adapt from; "
		                        "prepare() and solve() first" );
	std::string const refusal = impl->adaptRefusal();
	if ( !refusal.empty() )
	{
		std::fprintf( stderr, "MEQ: this run cannot adapt in a session: %s.\n"
		                      "     Its solved state is unchanged.\n", refusal.c_str() );
		AdaptReport report;
		report.outcome = AdaptReport::Outcome::Refused;
		report.reason = refusal;
		report.generation = impl->generation;
		return report;
	}
	AdaptReport const report = impl->adaptSession();
	if ( report.outcome == AdaptReport::Outcome::Adapted )
		stage = Stage::Solved;
	return report;
}

std::uint64_t meq::Run::generation() const
{
	return impl->generation;
}

meq::Run::StateTimings meq::Run::stateTimings() const
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::stateTimings(): there is no solved state" );
	Impl const &m = *impl;
	StateTimings out;
	out.solve = { m.solveSeconds, m.solveCpuSeconds };
	out.support = { m.supportSeconds, m.supportCpuSeconds };
	out.build = { m.buildSeconds, m.buildCpuSeconds };
	out.check = { m.checkSeconds, m.checkCpuSeconds };
	out.post = { m.postSeconds, m.postCpuSeconds };
	out.estimate = { m.estimateSeconds, m.estimateCpuSeconds };
	out.bandSolve = { m.bandSolveSeconds, m.bandSolveCpuSeconds };
	out.bandRead = { m.bandReadSeconds, m.bandReadCpuSeconds };
	out.bandTangent = { m.bandTangentSeconds, m.bandTangentCpuSeconds };
	out.snapshot = { m.snapshotSeconds, m.snapshotCpuSeconds };
	if ( m.solver )
	{
		out.newtonIterations = m.solver->newtonIterations();
		meq::GradShafranovSolver::StepProfile const &p = m.solver->stepProfile();
		out.newtonTotal = { p.totalSeconds, p.totalCpuSeconds };
		out.residual = { p.residualSeconds, p.residualCpuSeconds };
		out.gradient = { p.gradientSeconds, p.gradientCpuSeconds };
		out.traceFactor = { p.traceFactorSeconds, p.traceFactorCpuSeconds };
		out.traceSolve = { p.traceSolveSeconds, p.traceSolveCpuSeconds };
		out.npcTraversal = { p.npcTraversalSeconds, p.npcTraversalCpuSeconds };
		out.constraint = { p.constraintSeconds, p.constraintCpuSeconds };
		out.borderAssembly = { p.borderAssemblySeconds, p.borderAssemblyCpuSeconds };
		out.borderSolve = { p.borderSolveSeconds, p.borderSolveCpuSeconds };
		out.prepare = { p.prepareSeconds, p.prepareCpuSeconds };
		out.component = { p.componentSeconds, p.componentCpuSeconds };
		if ( m.solver->contentSource() != nullptr )
		{
			meq::GradShafranovSolver::ContentState const &c = m.solver->contentState();
			double stepCpu = 0.0;
			for ( double const part : c.stepPartCpuSeconds )
				stepCpu += part;
			out.contentStep = { c.stepSeconds, stepCpu };
			out.contentRefresh = { c.refreshSeconds, c.refreshCpuSeconds };
			out.contentElimination = { c.eliminationSeconds, c.eliminationCpuSeconds };
			out.contentEliminationEntries = c.eliminationEntries;
			out.contentEliminationDenseEntries = c.eliminationDenseEntries;
			for ( std::size_t i = 0; i < out.contentStepParts.size(); ++i )
				out.contentStepParts[ i ] = { c.stepPartSeconds[ i ], c.stepPartCpuSeconds[ i ] };
			out.contentStepsPrepared = c.stepsPrepared;
			out.contentStepsHeld = c.stepsHeld;
			out.contentRefreshes = c.refreshes;
			out.contentPointBuild = { c.pointBuildSeconds, c.pointBuildCpuSeconds };
			out.contentMotionBuild = { c.motionBuildSeconds, c.motionBuildCpuSeconds };
			out.contentPointBuilds = c.pointBuilds;
			out.contentPointServes = c.pointServes;
			out.contentMotionBuilds = c.motionBuilds;
			out.contentConductorGradientThreadSeconds = c.conductorGradientThreadSeconds;
			out.contentConductorGradientCalls = c.conductorGradientCalls;
			out.contentPointBuildPoints = c.pointBuildPoints;
			out.contentMotionBuildPoints = c.motionBuildPoints;
			out.contentPointBuildRaisedPoints = c.pointBuildRaisedPoints;
			out.contentMotionBuildRaisedPoints = c.motionBuildRaisedPoints;
			out.contentMomentOrder = c.momentOrder;
			out.contentMomentRaisedOrder = c.momentRaisedOrder;
			if ( auto const selection = m.solver->momentOrderSelection() )
			{
				StateTimings::MomentSelection &m = out.contentMomentSelection.emplace();
				m.floor = selection->floor;
				m.top = selection->top;
				m.reference = selection->reference;
				m.orders = selection->orders;
				m.budget = selection->budget;
				m.estimateAtFloor = selection->estimateAtFloor;
				m.estimateSelected = selection->estimateSelected;
				m.seconds = selection->seconds;
				m.atFloor = selection->atFloor;
				m.atTop = selection->atTop;
				m.wholeAtFloor = selection->wholeAtFloor;
				m.cutAtFloor = selection->cutAtFloor;
			}
		}
	}
	return out;
}

meq::FluxFamilyOptions meq::Run::Impl::outputFamilyOptions() const
{
	meq::OutputConfig const &output = config->getOutput();
	meq::FluxFamilyOptions options;
	options.surfaces = static_cast<std::size_t>( output.fluxSurfaceCount );
	options.angles = static_cast<std::size_t>( output.fluxAngleCount );
	options.innerCut = output.fluxInnerCut;
	options.outerCut = output.fluxOuterCut;
	return options;
}

std::shared_ptr<meq::EquilibriumSnapshot const> meq::Run::snapshot()
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::snapshot(): there is no solved state" );
	if ( !impl->currentSnapshot )
	{
		auto const snapshotStarted = std::chrono::steady_clock::now();
		double const snapshotStartedCpu = cpuNow();
		std::shared_ptr<meq::EquilibriumSnapshot> const taken = impl->captureState();
		if ( impl->config->getSource().supportIsBox() )
		{
			// THE FAMILY fluxSurfaces() SERVES, where this state has one,
			// and otherwise extracted at the same frozen decisions: the same
			// bits either way.
			impl->ensurePostProcessed();
			taken->mirror = impl->writtenMirror
				? impl->writtenMirror
				: std::make_shared<meq::MirrorGeometry const>( impl->bandMirror() );
			taken->mirrorDecisions = impl->mirrorDecisions;
			taken->band = impl->bandWithoutFactors( impl->solvedBand );
			// THE VALUES-ONLY LINES, off the same band at the same frozen
			// counts: read, never differentiated.
			if ( !impl->mirrorDecisions.outputLines.empty() )
			{
				meq::MirrorDecisions const &d = impl->mirrorDecisions;
				taken->outputMirror = std::make_shared<meq::MirrorGeometry const>( impl->bandFamily(
					d.outputLines, d.bandPsiNodes, d.bandSigmaNodes, d.bandSigmaDomains, d.nodes ) );
			}
			impl->deliverContents( *taken );
			impl->deliverGaugeCrossings( *taken );
			if ( impl->heldInForce )
				taken->heldLines = impl->readHeldLines();
		}
		else
		{
			impl->ensurePostProcessed();
			taken->family = std::make_shared<meq::FluxSurfaceFamily const>(
				impl->extractFamily( impl->outputFamilyOptions() ) );
		}
		impl->currentSnapshot = taken;
		impl->snapshotSeconds
			+= std::chrono::duration<double>( std::chrono::steady_clock::now() - snapshotStarted ).count();
		impl->snapshotCpuSeconds += cpuNow() - snapshotStartedCpu;
	}
	return impl->currentSnapshot;
}

meq::Run::Impl::ScaleOfAnswer meq::Run::Impl::scaleOfAnswer() const
{
	double const mu0 = config->getSource().permeability();
	return { std::sqrt( std::max( ( *toroidalField )( 0.0 ), 0.0 ) ),
	         deliveredToroidalFlux( *toroidalField ),
	         mu0 != 0.0 ? solver->deliveredPlasmaCurrent()/mu0 : 0.0 };
}

double meq::Run::Impl::deliveredToroidalFlux( meq::ToroidalFieldSpline const &field ) const
{
	return meq::deliveredToroidalFlux( *solver, field, targetSign( *safetyFactorTarget ) );
}

std::vector<meq::Knot> meq::Run::Impl::answerCrossing()
{
	if ( !config->getSource().supportIsBox() )
		throw std::logic_error( "meq::Run::midplaneCrossing(): a midplane crossing is a "
		                        "mirror's, and this support is not a box" );
	// The write phase's reading of the answer, the same three steps: the
	// field along z = 0, in Psi by the answer's labels, and its crossings.
	double const axis = solver->psiAxis();
	double const boundary = solver->psiBoundary();
	double rMin = 0.0, rMax = 0.0;
	meq::MidplaneField const physical = solver->midplaneField( rMin, rMax );
	meq::MidplaneField const inPsi = [ & ]( double radius, double &x, double &dXdR )
	{
		double value = 0.0, slope = 0.0;
		if ( !physical( radius, value, slope ) )
			return false;
		x = ( value - boundary )/( axis - boundary );
		dXdR = slope/( axis - boundary );
		return true;
	};
	// The solver's midplane field is reentrant (midplaneFieldOf()).
	return meq::tabulateMidplaneCrossing( inPsi, rMin, rMax, 0.0, 1.0, meq::midplaneCrossingIntervals,
	                                      meq::midplaneCrossingSamples, meq::hostLoopsAreSafe() )->knots();
}

std::vector<meq::Knot> meq::Run::midplaneCrossing()
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::midplaneCrossing(): there is no solved state" );
	return impl->answerCrossing();
}

meq::Run::Samples meq::Run::sampleAt( std::vector<double> const &radius,
                                      std::vector<double> const &z )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::sampleAt(): there is no solved state" );
	return impl->samplesAt( radius, z );
}

meq::Run::Samples meq::Run::Impl::samplesAt( std::vector<double> const &radius,
                                             std::vector<double> const &z )
{
	ensurePostProcessed();
	// B as the write phase forms it: a relabelling of the solved flux.
	mfem::GridFunction field( solver->flux().FESpace() );
	meq::poloidalField( solver->flux(), field );
	meq::GridSampler sampler( *solveMesh, radius, z );
	meq::Run::Samples out;
	sampleAnswer( sampler, field, out.psi, out.bR, out.bZ );
	out.inside.resize( radius.size() );
	out.extrapolated.resize( radius.size() );
	for ( int i = 0; i < sampler.nodesR(); ++i )
	{
		out.inside[ static_cast<std::size_t>( i ) ] = sampler.located( i, 0 ) ? 1 : 0;
		out.extrapolated[ static_cast<std::size_t>( i ) ] = sampler.wasExtended( i, 0 ) ? 1 : 0;
	}
	return out;
}

std::vector<double> meq::Run::safetyFactorKnots() const
{
	if ( stage == Stage::Fresh || stage == Stage::Failed )
		throw std::logic_error( "meq::Run::safetyFactorKnots(): prepare() first; the knots follow the mesh" );
	// The loop's own, once it has run.
	if ( !impl->toroidalLabels.empty() )
		return impl->toroidalLabels;
	// ON A FREE EDGE OR A CONFINED SOURCE THE KNOTS FOLLOW THE PLASMA, which
	// the loop's opening solve decides (runToroidalLoop()).
	if ( impl->config->getBoundary().limiter.given || impl->config->getBoundary().limiter.surfaceAttribute > 0
	     || impl->config->getBoundary().xpoint.given || impl->config->getSource().confinesToPlasma() )
		throw std::logic_error( "meq::Run::safetyFactorKnots(): on a free edge or a confined source the "
		                        "knots follow the plasma, which the loop's opening solve decides; solve() "
		                        "first" );
	mfem::Mesh const *mesh = impl->domain ? &impl->domain->computational() : impl->solveMesh;
	if ( mesh == nullptr )
		throw std::logic_error( "meq::Run::safetyFactorKnots(): there is no mesh" );
	meq::MHDParameters const &mhd = impl->config->getSource().getMHD();
	return meq::toroidalKnotLabels( mhd.toroidalKnotCount > 0
		? static_cast<std::size_t>( mhd.toroidalKnotCount )
		: meq::toroidalKnotCount( meq::plasmaCells( *mesh ), impl->config->getDiscretisation().polynomialDegree ) );
}

std::shared_ptr<meq::Dataset const> meq::Run::fluxSurfaces( std::string const &file )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::fluxSurfaces(): there is no solved state" );
	if ( !impl->writtenSurfaces )
	{
		impl->ensurePostProcessed();
		if ( impl->config->getSource().supportIsBox() )
			impl->writeMirrorSurfaces( file );
		else
			impl->writeFluxSurfaces( file );
	}
	return impl->writtenSurfaces;
}

meq::Run::MirrorSurfaces meq::Run::mirrorSurfacesAt( std::vector<double> const &labels,
                                                     std::string const &label,
                                                     std::string const &file )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::mirrorSurfacesAt(): there is no solved state" );
	if ( !impl->config->getSource().supportIsBox() )
		throw std::logic_error( "meq::Run::mirrorSurfacesAt(): the open field lines are a box "
		                        "mirror's, and this support is not a box" );
	meq::MirrorLabel which = meq::MirrorLabel::SqrtPsiN;
	try
	{
		which = meq::mirrorLabelNamed( label );
	}
	catch ( std::invalid_argument const &error )
	{
		throw std::domain_error( error.what() );
	}
	fluxSurfaces( file );
	meq::MirrorGeometry const &family = *impl->writtenMirror;
	for ( double const value : labels )
		if ( !family.covers( value, which ) )
		{
			// The ends in the label asked for: a label line's own R_midplane is
			// its label point's only to the solve's error (MIRROR-BAND-PLAN.md
			// MB-3), and psi_n 0 and 1 name the label lines exactly.
			if ( family.lines.empty() )
				throw std::domain_error( "meq::Run::mirrorSurfacesAt(): the family has no lines" );
			char ends[ 96 ];
			std::snprintf( ends, sizeof ends, "[ %.17g, %.17g ]",
			               meq::MirrorGeometry::label( family.lines.front(), which ),
			               meq::MirrorGeometry::label( family.lines.back(), which ) );
			char asked[ 32 ];
			std::snprintf( asked, sizeof asked, "%.17g", value );
			throw std::domain_error( "meq::Run::mirrorSurfacesAt(): " + label + " = " + asked
			                         + " is outside the family's lines, " + label + " in " + ends
			                         + " from psi_n = 0 to 1: refused, not extrapolated. The label lines "
			                           "themselves are psi_n = 0 and 1" );
		}

	// EACH LABEL'S OWN LINE, read off the band at its psi_N: no interpolation
	// across the family's lines.
	meq::Run::InverseBandResult const &band = *impl->solvedBand;
	MirrorSurfaces out;
	out.s = family.s;
	std::vector<meq::MirrorFieldLine> lines;
	for ( double const value : labels )
	{
		// A family line's own label is that line, to the bit.
		auto const own = std::find_if( family.lines.begin(), family.lines.end(),
		                               [ & ]( meq::MirrorFieldLine const &line )
		                               {
			                               return meq::MirrorGeometry::label( line, which ) == value;
		                               } );
		if ( own != family.lines.end() )
		{
			lines.push_back( *own );
			continue;
		}
		double const psiN = meq::bandLabelToPsiN( band.solution, family, which, value, band.ends );
		meq::MirrorGeometry const one = impl->bandFamily( { psiN }, family.bandPsiNodes, family.bandSigmaNodes,
		                                                  family.bandSigmaDomains, family.s.size() );
		lines.push_back( one.lines.front() );
	}
	for ( meq::MirrorLineColumn const &column : meq::mirrorLineColumns() )
	{
		std::vector<double> values;
		for ( meq::MirrorFieldLine const &line : lines )
			values.push_back( column.of( line ) );
		out.lines.emplace_back( column.name, std::move( values ) );
	}
	for ( meq::MirrorNodeColumn const &column : meq::mirrorNodeColumns() )
	{
		std::vector<double> values;
		for ( meq::MirrorFieldLine const &line : lines )
			values.insert( values.end(), ( line.*column.member ).begin(), ( line.*column.member ).end() );
		out.nodes.emplace_back( column.name, std::move( values ) );
	}
	return out;
}

std::vector<std::pair<std::string, std::vector<double>>>
meq::Run::fluxSurfacesAt( std::vector<double> const &labels, std::string const &file )
{
	if ( impl->config && impl->config->getSource().supportIsBox() )
		throw std::logic_error( "meq::Run::fluxSurfacesAt(): a box support's field lines are "
		                        "open, with no closed surface to average on: "
		                        "mirrorSurfacesAt() serves them" );
	fluxSurfaces( file );
	meq::FluxSurfaceFamily const &family = *impl->writtenFamily;
	using Of = double ( * )( meq::FluxSurface const & );
	std::vector<std::pair<char const *, Of>> quantities = {
		{ "V_prime", []( meq::FluxSurface const &s ) { return s.vPrime; } },
		{ "volume", []( meq::FluxSurface const &s ) { return s.volume; } },
		{ "cross_section_area", []( meq::FluxSurface const &s ) { return s.crossSectionArea; } },
		{ "arc_length", []( meq::FluxSurface const &s ) { return s.arcLength; } },
		{ "surface_area", []( meq::FluxSurface const &s ) { return s.surfaceArea; } },
		{ "inverse_R_squared", []( meq::FluxSurface const &s ) { return s.inverseRSquared; } },
		{ "grad_psi_squared_over_R_squared",
		  []( meq::FluxSurface const &s ) { return s.gradPsiSquaredOverRSquared; } },
		{ "abs_grad_psi", []( meq::FluxSurface const &s ) { return s.absGradPsi; } },
		{ "grad_psi_squared", []( meq::FluxSurface const &s ) { return s.gradPsiSquared; } } };
	if ( family.safetyFactorAvailable )
		quantities.push_back( { "safety_factor",
		                        []( meq::FluxSurface const &s ) { return s.safetyFactor; } } );

	std::vector<std::pair<std::string, std::vector<double>>> out;
	std::vector<double> normalised, psi;
	for ( double const label : labels )
	{
		if ( !family.covers( label ) )
			throw std::domain_error( "meq::Run::fluxSurfacesAt(): rho = " + std::to_string( label )
			                         + " is outside the family's cut, rho in [ "
			                         + std::to_string( family.innerLabel() ) + ", "
			                         + std::to_string( family.outerLabel() )
			                         + " ]: refused, not extrapolated" );
		normalised.push_back( label*label );
		psi.push_back( meq::fluxAtNormalised( label*label, family.psiAxis, family.psiBoundary ) );
	}
	out.emplace_back( "rho", labels );
	out.emplace_back( "normalised_flux", normalised );
	out.emplace_back( "psi", psi );
	for ( auto const &quantity : quantities )
	{
		std::vector<double> values;
		for ( double const label : labels )
			values.push_back( family.at( label, quantity.second ) );
		out.emplace_back( quantity.first, std::move( values ) );
	}
	return out;
}

std::shared_ptr<meq::Dataset const> meq::Run::dataset() const
{
	if ( !impl->written )
		throw std::logic_error( "meq::Run::dataset(): nothing has been written; "
		                        "write() or writeRestart() first" );
	return impl->written;
}

bool meq::Run::supportIsBox() const
{
	if ( !impl->config )
		throw std::logic_error( "meq::Run::supportIsBox(): the run is not prepared" );
	return impl->config->getSource().supportIsBox();
}

int meq::Run::writeRestart( std::string const &stem )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::writeRestart(): there is no solved state to write" );
	// The optional formats off and the stem this call's, put back however the
	// write ends: this is not write(), and leaves the run as it found it.
	struct Restore
	{
		Impl &impl;
		bool gridFunctions;
		bool vtk;
		~Restore()
		{
			impl.wantGridFunctions = gridFunctions;
			impl.wantVtk = vtk;
			impl.restartStem.clear();
		}
	} const restore{ *impl, impl->wantGridFunctions, impl->wantVtk };
	impl->wantGridFunctions = false;
	impl->wantVtk = false;
	impl->restartStem = stem;
	int const code = runPhase( [ this ]() { return impl->write(); } );
	return code == TargetsNotMet ? Solved : code;
}

int meq::Run::write()
{
	advance( Stage::Solved, "write" );
	int const code = runPhase( [ this ]() { return impl->write(); } );
	stage = ( code == Solved || code == TargetsNotMet ) ? Stage::Written : Stage::Failed;
	return code;
}

/*
 * THE SOURCE, FROM THE CONFIGURATION AND THE TABLES THE RUN HOLDS: what
 * configure() builds once and resolve() builds again for new tables, so the
 * two cannot drift apart. Sets source, normalised, plasmaSource and, on the
 * q-driven route, toroidalDriven, safetyFactorTarget and the loop's opening
 * g, and the seeds a configuration gives psi_ax and the X-point.
 * Throws as the factories do; configure() and resolve() report it.
 */
/*
 * ROUTE A BESIDE THE SMOOTH LABEL EXTENSION (SMOOTH-LABEL-EXTENSION-PLAN.md
 * SL-3), DECIDED FROM THE RUN'S INPUTS ALONE, so the discrete problem is the
 * same from every start and an unchanged content resolves in no step. It
 * acts at the labels @a acts, where the configuration's tables put a jump in
 * F (the factory's decision, labelExtensionJumps(), read off the source's
 * support: past a label where it extended a density). There every ion's N_s
 * is extended (Density; a positive N_s at a label always is) and omega
 * (Free: its Taylor continuation, a flat omega's a constant), whatever the
 * unknowns' values; the temperatures, tables and so inputs, by the factory's
 * per-profile rule (labelExtensionSides()), unwrapped of the factory's own
 * wrapping and wrapped again here.
 *
 * THE SUPPORT'S RANGE holds the zeros the Newton's iterates move: past each
 * label it acts at, contentExtensionHeadroom times the backstop's width
 * there (Width outside, InnerWidthFraction's inside), a flat N_s's zero. A
 * falling N_s ends within that width, so the headroom is the room a rising
 * one has; an iterate past it is refused (ExtensionBeyondSupportError) and
 * the line search shortens it. The gauge's knots and the start's check
 * against the axis read this range.
 *
 * The rows stay on the band: route A's moments integrate Psi in [ 0, 1 ] and
 * no further, MaNTA's V' < n_s > there, and what lies past the labels is
 * recorded beside them (EquilibriumSnapshot::contentBeyondLabels).
 */
std::shared_ptr<meq::ContentSource> meq::Run::Impl::extendContentSource( std::vector<meq::ContentSpecies> content,
                                                                         meq::ContentSystem const &system,
                                                                         meq::RotatingSource const &tables,
                                                                         std::array<bool, 2> const &acts ) const
{
	meq::LabelExtensionConfig const &e = config->getSource().labelExtension;
	if ( e.labelOrder > 2 )
		throw meq::ConfigError( argument, "source.extension.LabelOrder", "is at most 2 beside route A's contents: "
		                        "the Newton's columns read the extension's derivatives in the unknowns' entries, and "
		                        "LabelOrder 3 reads the label's third derivative, for which a Hermite table gives no "
		                        "weights" );
	for ( meq::ContentSpecies &one : content )
		if ( auto const extended = std::dynamic_pointer_cast<meq::LabelExtensionProfile const>( one.temperature ) )
			one.temperature = extended->inner();
	double const threshold = e.jumpThreshold.value_or( meq::defaultAccuracyTarget );
	meq::LabelExtensionOptions const options = meq::labelExtensionOptions( e );
	for ( meq::ContentSpecies &one : content )
	{
		std::array<bool, 2> const sides = meq::labelExtensionSides( *one.temperature,
			meq::LabelExtensionKind::Temperature, acts, threshold );
		if ( sides[ 0 ] || sides[ 1 ] )
			one.temperature = std::make_shared<meq::LabelExtensionProfile const>( one.temperature,
				meq::LabelExtensionKind::Temperature, options, sides );
	}
	std::vector<std::array<bool, 2>> const sides( system.ions().size() + 1, acts );
	auto out = std::make_shared<meq::ContentSource>( content, psiAxisGuess, tables.mu0(), tables.closure() );
	if ( acts[ 0 ] || acts[ 1 ] )
		out->setPlasmaSupportRange(
			acts[ 0 ] ? -meq::contentExtensionHeadroom*options.width : 0.0,
			acts[ 1 ] ? 1.0 + meq::contentExtensionHeadroom*options.innerWidth.value_or( options.width ) : 1.0 );
	out->setLabelExtension( options, sides );
	return out;
}

void meq::Run::Impl::buildSources()
{
	if ( config->getSource().isNormalised() )
	{
		auto plasma = meq::makeNormalisedSource( config->getSource(), argument, profiles,
		                                         heldCrossingProfile(), &slotTables );
		psiAxisGuess = config->getSource().psiAxisGuess();
		xPointSeedR = config->getBoundary().xpoint.radius;
		xPointSeedZ = config->getBoundary().xpoint.z;

		if ( config->getSource().type == meq::SourceType::MHD
		     && !config->getSource().getMHD().safetyFactorFile.empty() )
		{
			meq::MHDParameters const &mhd = config->getSource().getMHD();
			toroidalDriven =
				std::dynamic_pointer_cast<meq::NormalisedMHDSource>( plasma );
			if ( !toroidalDriven )
				throw meq::ConfigError( argument, "source.SafetyFactorFile",
					"only the \"mhd\" source can be driven by a target q" );

			safetyFactorTarget = std::make_shared<meq::SplineProfile const>(
				meq::SplineProfile::fromFile( mhd.safetyFactorFile ) );

			// THE LOOP OPENS AT A CONSTANT g, g^2 = g0^2 at every knot:
			// gg' = 0 -- the vacuum -- which is the honest statement of
			// what is known before the first equilibrium exists. Under
			// R0B0 that constant is the boundary's own g.
			toroidalOpening = mhd.edgeToroidalField > 0.0
			                  ? mhd.edgeToroidalField : mhd.toroidalFieldGuess;
		}

		/*
		 * MC-7, ROUTE A: A CONTENT-DRIVEN SESSION's SOURCE (MANTA-EQUILIBRIUM-
		 * PLAN.md section 8.5). The rotating source the configuration makes
		 * gives the species' masses, charges and temperatures; the content
		 * source is that rotating source in the midplane gauge with each
		 * ion's N_s and omega the content system's unknowns, the electrons'
		 * density quasineutrality's, and phi the root at every point.
		 */
		contentSystem.reset();
		if ( !contentsInForce.empty() )
		{
			if ( config->getSource().anisotropy.isClosure() )
				throw std::invalid_argument( "a content-driven session's source is every species' Maxwellian, and "
				                             "[source.anisotropy] Type = \"closure\" is one's that is not" );
			auto const rotating = std::dynamic_pointer_cast<meq::NormalisedRotatingSource>( plasma );
			if ( !rotating || rotating->unnormalised().gauge() != meq::RotatingSource::Gauge::Midplane )
				throw std::invalid_argument( "a content-driven session needs a rotating source in the midplane "
				                             "gauge ([source] Gauge = \"midplane\"): N_s is each line's "
				                             "midplane density, where phi vanishes (MANTA-EQUILIBRIUM-PLAN.md "
				                             "section 8.5.1)" );
			std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
			std::vector<meq::Species> const &species = rotating->unnormalised().species();
			std::vector<meq::ContentSpecies> content;
			std::vector<double> masses, charges;
			for ( std::size_t s = 0; s < species.size(); ++s )
			{
				content.push_back( { named[ s ].name, species[ s ].mass, species[ s ].charge, species[ s ].temperature } );
				masses.push_back( species[ s ].mass );
				charges.push_back( species[ s ].charge );
			}
			auto source = std::make_shared<meq::ContentSource>( content, psiAxisGuess, rotating->unnormalised().mu0(),
			                                                    rotating->unnormalised().closure() );
			std::vector<double> const knots = contentsInForce.begin()->second.x;
			auto system = std::make_shared<meq::ContentSystem>(
				meq::ContentBasis( knots ), masses, charges );
			auto momentsOf = []( meq::BandProfile const &b, std::string const &what )
			{
				b.check( "meq::Run: a content's moments" );
				if ( b.width != 1 )
					throw std::invalid_argument( what + "'s moments are one number a basis function, width one" );
				std::vector<double> out;
				for ( std::size_t i = 0; i < b.size(); ++i )
				{
					out.push_back( b.value[ i ] );
					out.push_back( b.derivative[ i ] );
				}
				return out;
			};
			std::vector<std::vector<double>> moments;
			std::vector<std::string> ionNames;
			for ( std::size_t ion : system->ions() )
			{
				ionNames.push_back( named[ ion ].name );
				auto const found = contentsInForce.find( named[ ion ].name );
				if ( found == contentsInForce.end() )
					throw std::invalid_argument( "a content-driven session states every ion's content; \""
					                             + named[ ion ].name + "\" has none" );
				if ( found->second.x != knots )
					throw std::invalid_argument( "every content is on one set of knots, MaNTA's faces; \""
					                             + named[ ion ].name + "\"'s are not the others'" );
				moments.push_back( momentsOf( found->second, "\"" + named[ ion ].name + "\"" ) );
			}
			if ( contentsInForce.size() != system->ions().size() )
				throw std::invalid_argument( "a content names a species that is no ion of the configuration's: the "
				                             "electrons' content is MEQ's output" );
			if ( angularMomentumInForce.x != knots )
				throw std::invalid_argument( "the angular momentum's moments are on the contents' knots" );
			system->setMoments( moments, momentsOf( angularMomentumInForce, "the angular momentum" ), ionNames );
			/*
			 * THE START, where the session's start holds no unknowns of this
			 * system -- its first content resolve, from a table state: the
			 * table source's own midplane densities and omega at the knots,
			 * values and psi_N-slopes. A start, as a warm start is: the
			 * rows' seed at e^A = 1 is far from a fast rotation's answer,
			 * where a heavy ion's e^A spans many decades along a line, and
			 * the linear unknowns overshoot from it.
			 */
			if ( contentUnknownsWarm.size() != system->size() )
			{
				std::size_t const nb = system->blockSize();
				std::vector<double> u( system->size(), 0.0 );
				auto fill = [ & ]( meq::Profile const &p, std::size_t block )
				{
					for ( std::size_t i = 0; i < knots.size(); ++i )
					{
						double const psi = 1.0 - knots[ i ];
						u[ block*nb + 2*i ] = p( psi );
						u[ block*nb + 2*i + 1 ] = -p.prime( psi );
					}
				};
				for ( std::size_t b = 0; b < system->ions().size(); ++b )
					fill( *species[ system->ions()[ b ] ].density, b );
				if ( meq::Profile const *omega = rotating->unnormalised().omega() )
					fill( *omega, system->omegaBlock() );
				contentUnknownsWarm = u;
			}
			if ( config->getSource().labelExtension.smooth )
				source = extendContentSource( content, *system, rotating->unnormalised(),
					{ rotating->plasmaSupportLower() < 0.0, rotating->plasmaSupportUpper() > 1.0 } );
			contentSystem = system;
			plasma = source;
		}

		// AN-7: A HELD PLASMA'S SOURCE in the rotating one's place, which gives
		// the species their masses and charges.
		if ( heldInForce )
		{
			auto const rotating = std::dynamic_pointer_cast<meq::NormalisedRotatingSource>( plasma );
			if ( !rotating || !config->getSource().supportIsBox() )
				throw std::invalid_argument( "a held plasma is a mirror's: it needs [source] Type = \"rotating\", which names "
				                             "its species, beside SupportShape = \"box\"" );
			plasma = buildHeldSource( rotating->unnormalised() );
		}

		if ( coils )
		{
			plasmaSource = plasma;
			normalised = std::make_shared<meq::CoilAugmentedNormalisedSource>(
				std::move( plasma ), coils );
		}
		else
		{
			normalised = std::move( plasma );
		}

		/*
		 * THE MOVING SUPPORT IS SET ON THE HANDLE THE SOLVER WILL HOLD, AND
		 * IT HAS TO BE SET AFTER THE WRAPPING RATHER THAN BEFORE.
		 *
		 * The coils are OUTSIDE the plasma by construction -- confining them
		 * to it would switch off every coil in the machine -- so the
		 * confinement applies to the plasma term alone, and
		 * meq::CoilAugmentedNormalisedSource::setPlasmaSupport() forwards to
		 * the wrapped source for exactly that reason. That is why
		 * meq::NormalisedSource::setPlasmaSupport() is virtual.
		 *
		 * **AND A FORWARDING OVERRIDE CAN ONLY FORWARD IF IT IS THE OBJECT
		 * YOU CALL.** Setting it on `plasma` before the wrapper exists
		 * confines the plasma term correctly -- f() delegates, so the
		 * pointwise support works -- and leaves the WRAPPER's own flag
		 * false. plasmaSupport() is not virtual, so
		 * GradShafranovSolver::plasmaComponentWanted() reads that false one
		 * and the flood fill never runs: XP-1's connectivity was silently
		 * inert on every run carrying a [[coils]] block, which is every
		 * machine case in this tree. Measured on
		 * examples/diverted-tokamak.toml before the reorder: the config
		 * asked for confinement, the inner source reported it, and the
		 * handle the solver was given reported 0.
		 *
		 * theConnectivityReachesACoilMachine in
		 * tests/convergence/PlasmaConnectivity.cpp is the regression, and it
		 * asserts on the HANDLE rather than on the wrapped source, because
		 * asking the plasma source would have passed throughout.
		 */
		if ( config->getSource().confinesToPlasma() )
		{
			normalised->setPlasmaSupport( true );
			// AND ITS SHAPE, ON THE SAME HANDLE AND FOR THE SAME REASON:
			// the wrapper forwards to the plasma term, and the solver reads
			// the handle's shape to decide whether the connectivity fill
			// runs. One-sided is the default and resets nothing.
			normalised->setPlasmaSupportShape(
				supportShapeOf( config->getSource().supportShape ),
				config->getSource().axialEdge );
			// A BOX WHOSE ENDS THE GENERATOR MESHED is bounded axially by
			// element, the elements beyond its ends excluded on the solver
			// below, and not by the pointwise test |z| <= AxialEdge
			// (EDGE-NEWTON-PLAN.md section 1.9, assumption 2).
			if ( meq::boxEndsMeshed( *config ) )
				normalised->setAxialBoundByElement( true );
			// THE SMOOTH EXTENSION'S RANGE, which the factory set on the
			// plasma source: onto the handle too, for the reason the shape is
			// (SMOOTH-LABEL-EXTENSION-PLAN.md section 3).
			if ( config->getSource().labelExtension.smooth )
			{
				auto const *held = dynamic_cast<meq::NormalisedSource const *>( plasmaSource.get() );
				if ( held == nullptr )
					held = normalised.get();
				normalised->setPlasmaSupportRange( held->plasmaSupportLower(), held->plasmaSupportUpper() );
				// THE FIXED RULE WHERE THE EXTENSION ACTS: the exact cut rule
				// cuts at the labels, where F is continuous with the extension,
				// and F's kinks are at the zeros, which no cut rule cuts at
				// (SMOOTH-LABEL-EXTENSION-PLAN.md SL-2, not built). The box's
				// default gives way to it; a CutRule = true the file wrote is
				// refused by name.
				if ( extensionActs() )
				{
					int const order = 2*config->getDiscretisation().polynomialDegree
					                  + config->getSource().labelExtension.quadratureExtraOrder;
					if ( order > 25 )
						throw meq::ConfigError( argument, "source.extension.QuadratureExtraOrder", "puts the fixed "
							"source rule at order " + std::to_string( order ) + ", 2k plus it, and MFEM's triangle "
							"rules are exact with positive weights to order 25 only "
							"(GradShafranovSolver::setSourceQuadratureOrder())" );
				}
				if ( extensionActs() && config->getDiscretisation().cutRule )
				{
					if ( config->getDiscretisation().cutRuleGiven )
						throw meq::ConfigError( argument, "discretisation.CutRule", "is the exact cut rule at "
							"the labels, and [source.extension] acts at a label here, where F is continuous and "
							"its kinks lie at the extension's zeros, which the cut rule does not cut at: the run "
							"takes the fixed rule there (SMOOTH-LABEL-EXTENSION-PLAN.md SL-2). Remove the key" );
					std::printf( "MEQ: [source.extension] acts at a label: the source is integrated on the fixed "
					             "rule, 2k + %d, in place of the box's exact cut rule\n",
					             sourceOrderInForce().value_or( meq::GradShafranovSolver::defaultSourceQuadratureExtraOrder ) );
				}
			}
		}

		source = normalised;
	}
	else
	{
		auto plasma = meq::makeSource( config->getSource(), argument, profiles,
		                               heldCrossingProfile() );

		if ( coils )
		{
			plasmaSource = plasma;
			source = std::make_shared<meq::CoilAugmentedSource const>(
				std::move( plasma ), coils );
		}
		else
		{
			source = std::move( plasma );
		}
	}
}

int meq::Run::Impl::configure()
{
	/*
	 * THE DEVICE, BEFORE ANYTHING ELSE ALLOCATES.
	 *
	 * mfem::Device decides where every Vector constructed after it lives, so it
	 * has to be first and it has to outlive the solve. Held by unique_ptr and
	 * not by value because "no device" has to remain the default: constructing
	 * mfem::Device( "cpu" ) is nearly inert but it is not nothing, and a driver
	 * run without the flag should be byte-for-byte the run it always was.
	 *
	 * IT IS FOR CORRECTNESS FIRST AND FOR THE ARITHMETIC SECOND, AND THE SECOND
	 * HALF IS REAL RATHER THAN ASPIRATIONAL. MEQ compiles five of its own
	 * translation units through nvcc -- DeviceNPCDevice.cpp,
	 * DeviceQuadratureDevice.cpp, DeviceRowsDevice.cpp, PointLocatorDevice.cpp
	 * and SourceViewDevice.cpp -- so the source evaluators, the NPC operator
	 * that feeds them to upstream's seam, the bordered row mirrors, the
	 * plasma-current quadrature and the point locator all carry kernels of
	 * MEQ's own, and MFEM's batched entry points carry the element-local
	 * dense algebra, the whole NPC traversal and the trace assembly. What the
	 * library takes is REPORTED and not inferred: `--profile` on
	 * machine-f-diiid under --device cuda reads device integrand YES, batched
	 * nonlinear residual and gradient YES, batched local solve YES, whole NPC
	 * traversal YES, condensation cache YES, trace assembly batched YES --
	 * against a --device cpu run of the same file where the integrand, the
	 * local solve and the traversal all read NO. Face assembly is serial on
	 * both by DELIBERATE choice, because its kernels accumulate through
	 * AtomicAdd and that is what would destroy "cuda reproduces cpu to every
	 * printed digit".
	 *
	 * WHAT IT COSTS IS MEASURED PER CASE AND DOES NOT GENERALISE:
	 *
	 *   soloviev-nstx   plain, dF/dpsi=0   1 -> 1 step
	 *   mhd-rectangle   plain Newton       5 -> 5 steps
	 *   limited-tokamak bordered          12 -> 12 steps
	 *   machine-f-diiid bordered           2 -> 2 steps, the host's every digit
	 *
	 * and on machine-f-diiid the SOLVE leg is at parity with the host-threaded
	 * default -- 4.53 / 4.75 / 4.75 s against 4.46 / 4.85 / 4.94 over three
	 * interleaved rounds on a quiet machine. The 1.07x to 1.13x that is left on
	 * the WALL is entirely the OUTPUT stage: MixedSystemForm::Reconstruct() gives up
	 * its host threading under a Device, and a thread count says so rather than
	 * a guess -- the device output leg is flat in OMP_NUM_THREADS where the
	 * host one falls by better than two. MEASUREMENTS.md M-223.
	 *
	 * EVERY APPARENT DEVICE COST ON THAT LIST RESOLVED AS A DEFECT, AND THAT IS
	 * THE DURABLE FINDING RATHER THAN A HISTORY OF THE TABLE. machine-f-diiid
	 * once read "the bordered Newton FAILS, the ladder catches it, 13 steps,
	 * and psi_ax moves in its sixth digit": real, reproducible, and NOT the
	 * device, but two unsynced reads -- one in prepare()'s alias seeding and
	 * one on GetEssentialTrueDofs() -- MEASUREMENTS.md M-130. mhd-rectangle
	 * read 5 -> 9 for as long as mfem::MixedSystemNPCOperator carried an unsynced
	 * BlockVector block, and the member was `b_tr` rather than the `x_loc` this
	 * project's own report named: right about the symptom, the idiom and the
	 * file, and wrong about the member. *A reproduction is not a diagnosis.*
	 * MEASUREMENTS.md M-207 and M-223. And one hypothesis was measured and
	 * killed on the way and is worth not re-deriving: the count does NOT rise
	 * "where dF/dpsi is non-zero", because mhd-rectangle has non-zero dF/dpsi
	 * and pays nothing.
	 *
	 * SO THE STANDING ADVICE IS: A DEVICE ROW THAT LOOKS LIKE A COST IS A
	 * SUSPECT, NOT A DATUM. Reach for --device debug and walk it before
	 * writing it down. What debug CANNOT see is a stale copy behind honest
	 * flags -- it faults on a raw access to the wrong location, not on a read
	 * of the wrong copy -- and MEQ_STAGE_CHECKSUM is the instrument for that
	 * one, printing each stage's validity flags before it reads.
	 *
	 * AND AT OMP_NUM_THREADS=8 A DEVICE STILL ABORTS ON THE PLAIN PATH --
	 * "host pointer is not registered", from several threads at once inside
	 * MultNL's own OpenMP region -- while the bordered path survives it. That
	 * is why this is a flag and not a [solver] key: it exists so a physical
	 * case can be CHECKED, and so that `--device debug` can be pointed at
	 * one.
	 *
	 * `--device debug` IS THE INSTRUMENT. It has device memory semantics with
	 * host arithmetic and mprotects the host page, so a raw host read of a
	 * device-valid buffer is a named fault with a backtrace rather than a wrong
	 * number. Reach for it before a debugger on anything device-shaped.
	 */
	/*
	 * THE DEVICE IS CONSTRUCTED WHERE SETUP ENDS, NOT HERE.
	 *
	 * Setup is meshing -- the background mesh, the level-set marking, the
	 * transfer paths, the submesh -- and it is host work on every arm, so it
	 * is threaded for every arm. Under a configured mfem::Device it could
	 * not be: MFEM switches its host threading off whenever a Device is
	 * configured, because its memory manager is not thread safe, and so does
	 * meq::hostLoopsAreSafe(). Setup allocates nothing a kernel reads before
	 * the solver exists, so the Device is configured after it, and what setup
	 * needs to know about the Device it reads off the name below.
	 */
	deviceWanted = deviceGiven && deviceName != "cpu";
	auto deviceNamed = [ & ]( std::initializer_list<char const *> backends )
	{
		std::size_t from = 0;
		while ( from <= deviceName.size() )
		{
			std::size_t const comma = deviceName.find( ',', from );
			std::string const token = deviceName.substr(
				from, comma == std::string::npos ? std::string::npos : comma - from );
			for ( char const *backend : backends )
				if ( token == backend )
					return true;
			if ( comma == std::string::npos )
				break;
			from = comma + 1;
		}
		return false;
	};
	// mfem::Backend::CUDA_MASK and DEVICE_MASK, asked of the name: every
	// backend string MFEM's Device::Configure() maps onto them.
	namedCuda = deviceWanted
		&& deviceNamed( { "cuda", "ceed-cuda", "occa-cuda", "raja-cuda"
#ifdef MFEM_USE_CUDA
		                  , "gpu", "ceed-gpu", "occa-gpu", "raja-gpu"
#endif
		                } );
	namedDevice = deviceWanted
		&& ( namedCuda
		     || deviceNamed( { "hip", "ceed-hip", "debug"
#ifdef MFEM_USE_HIP
		                       , "gpu", "ceed-gpu", "occa-gpu", "raja-gpu"
#endif
		                     } ) );
	if ( deviceWanted )
	{
#ifndef MFEM_USE_CUDA
		if ( deviceName.find( "cuda" ) != std::string::npos )
		{
			// REFUSED, not downgraded, and the asymmetry matches AssemblyMode
			// below: a device asked for on the command line is a choice, where
			// one merely inherited from a default would be an accident.
			std::fprintf( stderr,
				"MEQ: --device %s needs an MFEM built with MFEM_USE_CUDA, and\n"
				"     this one is not. It is refused rather than run on the\n"
				"     host, because a device run that silently is not one\n"
				"     answers the question it was asked in the wrong direction.\n",
				deviceName.c_str() );
			return ConfigurationError;
		}
#endif
	}


	/*
	 * THE CLOCK, AND IT IS SPLIT BY PHASE BECAUSE ONE NUMBER IS NOT USEFUL.
	 *
	 * A driver run is three things with different costs and different
	 * remedies: reading the file and building the mesh, source and solver;
	 * the non-linear solve; and writing the same equilibrium three times over
	 * plus, on a machine case, a 129^2 sampling of it. Comparing MEQ against
	 * another code -- which is what this project does constantly -- needs to
	 * know which of the three a second went into, because the other code
	 * writes one file and MEQ writes four.
	 *
	 * steady_clock and not system_clock: this measures an interval, and a
	 * wall-clock adjustment mid-run should not appear as negative time.
	 */
	started = std::chrono::steady_clock::now();
	startedCpu = cpuNow();
	setupSeconds = 0.0;
	solveSeconds = 0.0;
	setupCpuSeconds = 0.0;
	solveCpuSeconds = 0.0;
	/*
	 * THE SUPPORT MOVE BETWEEN SWEEPS, TIMED HERE BECAUSE NOTHING ELSE CAN.
	 *
	 * `StepProfile::componentSeconds` counts the flood fills a NEWTON STEP
	 * takes, deliberately: the leg is charged where the call is known to
	 * belong to a step, since refreshPlasmaComponent() is also reached from
	 * the post-processing. The outer loop's own fill -- the one that MOVES the
	 * support, which solve() is forbidden to do -- is therefore outside every
	 * leg, and on a moving-support run it read as an unexplained remainder
	 * between solves. It is the driver's call and this is the driver.
	 */
	supportSeconds = 0.0;
	supportCpuSeconds = 0.0;
	/*
	 * AND BUILDING THE SOLVER, WHICH IS IN THE SOLVE PHASE AND NOT IN SETUP.
	 *
	 * makeSolver() runs LAZILY -- once per adaptive cycle, and on the ordinary
	 * path at the first solve -- so the spaces, the forms, the source and the
	 * warm-start interpolation are all charged to the solve phase while
	 * belonging to none of solve()'s legs. On the diverted machine case that
	 * is most of a leg-free remainder nobody could account for, and the guess
	 * transfer alone is meq::PointLocator inverting the element map at tens of
	 * thousands of points.
	 */
	buildSeconds = 0.0;
	buildCpuSeconds = 0.0;
	/// The driver's own post-solve checks -- CriticalPointFinder::checkAxis()
	/// and checkAxisSource(). Both root the mesh, both are MEQ's, and neither
	/// is inside a solve().
	checkSeconds = 0.0;
	checkCpuSeconds = 0.0;
	/// postProcess(), which is MixedSystemForm::Reconstruct() re-assembling four
	/// integrators at the enriched order per element. It is the price of
	/// reporting psi* rather than psi_h, it is paid once, and it is in the
	/// output phase rather than the solve.
	postSeconds = 0.0;
	postCpuSeconds = 0.0;
	estimateSeconds = 0.0;
	estimateCpuSeconds = 0.0;
	estimateCalls = 0.0;
	bandSolveSeconds = bandSolveCpuSeconds = 0.0;
	bandReadSeconds = bandReadCpuSeconds = 0.0;
	bandTangentSeconds = bandTangentCpuSeconds = 0.0;
	/*
	 * THE TWO THAT NAME `outside solve()`'s UNNAMED REMAINDER.
	 *
	 * `outside solve()` is the solve phase less everything solve() itself
	 * timed, and on the shipped machine case about HALF of it belonged to no
	 * leg at all: the whole is 6.0% of the run and `makeSolver` (1.1%),
	 * `support move` (0.0%) and `axis checks` (1.7%) account for 2.8% of it,
	 * leaving 3.2% with no name. This project's own record says not to
	 * act on an unnamed remainder -- M-126 exists because `otherSeconds()` was
	 * 45% of a step and named nothing, and the work was in const members the
	 * call-site timers could not see -- so the two largest
	 * candidates get a name before anybody decides whether they are worth
	 * doing anything about.
	 *
	 *   * the DRIVER's own prepare(), once per adaptive cycle before the
	 *     support sweeps, which is a full FormLinearSystem(). Separate from
	 *     StepProfile::prepareSeconds, which is the solve's own reprepare().
	 *   * the per-sweep block: everything in the support loop that is neither
	 *     the support move nor the solve -- plasmaComponentElements() twice,
	 *     edgeFluxOf(), the printf and its fflush, and the state copy.
	 *
	 * Instruments, not optimisations. They cost two clock reads per sweep.
	 */
	driverPrepareSeconds = 0.0;
	driverPrepareCpuSeconds = 0.0;
	sweepOverheadSeconds = 0.0;
	sweepOverheadCpuSeconds = 0.0;

	// ---- configuration -------------------------------------------------
	/*
	 * A SECOND HANDLE ON THE SAME OBJECT, AND BOTH ARE NEEDED.
	 *
	 * A source whose profiles are functions of NORMALISED flux
	 * Psi = psi/psi_ax makes psi_ax a functional of the solution, so it is an
	 * UNKNOWN of the non-linear system rather than data, and the solver closes
	 * the pair by a bordered Newton. That path wants a non-const
	 * meq::NormalisedSource, because setNormalisation() is called on the source
	 * before every residual evaluation.
	 *
	 * Everything else here -- the estimator above all -- wants a
	 * meq::Source const &, and a normalised source IS one. So `source` aliases
	 * `normalised` when there is one, and nothing downstream has to know which
	 * kind it was given.
	 */
	/*
	 * THE PLASMA SOURCE BEFORE THE COILS WERE ADDED TO IT, KEPT SEPARATELY.
	 *
	 * With `[[coils]]` blocks present, `source` above is a
	 * meq::CoilAugmentedSource wrapping this one, because the coil current is
	 * part of F and everything that reads F -- the solve and the residual
	 * ESTIMATOR above all -- must see the sum. But the rotating output fields
	 * are recovered by dynamic_cast, and a cast to meq::RotatingSource through
	 * a wrapper fails: without this handle a rotating run with coils would
	 * report "did not produce a rotating source" and write no densities.
	 *
	 * It is null when there are no coils, in which case `source` IS the plasma
	 * source and the cast sites below fall back to it.
	 */
	/// The coils of `[[coils]]`, or null if the file described none.
	///
	/// **NULL ALSO WHEN `[conductors] Model` TOOK THEM OUT OF THE MESH**, and
	/// that is the whole of how the two routes stay apart: a subtracted
	/// conductor must NOT also be a domain source, or its current is counted
	/// twice -- once in `F` and once in `psi_c` -- and the run converges to a
	/// machine carrying double the coil current with every printed diagnostic
	/// looking as it should. `conductorField` below is non-null in exactly the
	/// cases this is null for that reason, and never both.
	/// `[inverse]`'s free circuits, their currents as the file gave them, and
	/// the currents the NEXT solver starts from -- the file's until a cycle
	/// converges, then that cycle's answer. Empty unless the file has
	/// `[inverse]`. See makeSolver() and the retry rung.
	/// Set when the converged answer is a best fit to targets it did not
	/// meet; the run then writes everything and exits TargetsNotMet.
	inverseTargetsShort = false;
	/*
	 * psi_c, THE ANALYTIC CONDUCTOR FIELD, or null when `[conductors]` did not
	 * ask for one.
	 *
	 * GradShafranovSolver::setConductorField() BORROWS, and makeSolver() builds
	 * a fresh solver every adaptive cycle, so this has to outlive all of them --
	 * which is why it is a member here rather than a local of the builder.
	 *
	 * IT IS A FIELD AND NOT A SOURCE, which is the distinction the whole split
	 * rests on: a meq::CoilSet enters `F` and is integrated by the mesh's own
	 * quadrature, a meq::ConductorField is EVALUATED and never discretised at
	 * all.
	 */
	/*
	 * THE CONDUCTOR RECTANGLES' GEOMETRY, WHICHEVER ROUTE CARRIED THEM, AND IT
	 * EXISTS BECAUSE THREE DIAGNOSTICS ARE ABOUT WHERE THE COPPER IS RATHER
	 * THAN ABOUT HOW IT ENTERS F.
	 *
	 * "A plasma has no magnetic axis inside a conductor" is true of the machine
	 * and not of the discretisation, so the axis screen, checkAxis()'s
	 * exclusion and the axis-inside-copper warning must all keep working when
	 * the conductor is subtracted rather than meshed -- psi_c has its own
	 * O-point in the middle of each rectangle exactly as the meshed source
	 * does. Reading `coils` for it would silently switch all three off under
	 * `[conductors]`, which is the shape of defect this campaign is otherwise
	 * about.
	 *
	 * EMPTY UNDER `Model = "filament"`, CORRECTLY: a point has no interior for
	 * a critical point to be inside of.
	 *
	 * Borrowed from whichever of the two above is non-null, both of which
	 * outlive it.
	 */
	conductorGeometry = nullptr;
	/*
	 * psi_ax, CARRIED FORWARD BETWEEN ADAPTIVE CYCLES.
	 *
	 * makeSolver() builds a FRESH solver every cycle -- it must, since the mesh
	 * changes -- and re-arms the source with this value. Re-arming with the
	 * TOML's guess every time would throw away the one thing the previous cycle
	 * established: psi_ax is a physical quantity, converged on the coarser mesh
	 * to within that mesh's discretisation error, and it is the best guess
	 * available for the finer one. It used to be described here as the warm start
	 * the FIELD could not have; the field has it now, by meq::FieldTransfer a few
	 * hundred lines below, so this is the same idea arriving free for the one
	 * unknown that happens to be a scalar rather than a consolation for its
	 * absence.
	 *
	 * WHAT IT IS MEASURED TO BUY IS NOTHING YET, AND THAT IS WORTH SAYING RATHER
	 * THAN LEAVING FOR SOMEBODY TO REDISCOVER. On examples/rotating-normalised.toml
	 * run adaptively, every cycle takes the same 6 Newton steps whether the
	 * border starts from the file's 0.3 or from the converged 0.354775928 -- and
	 * a one-shot run handed the exact answer as its PsiAxis takes 6 as well. The
	 * iteration is dominated by the FIELD, which starts cold on every cycle
	 * because carrying it forward is the interpolation that is not written. So
	 * this is the right thing to do rather than a fast one, and it will start
	 * paying only when the field is warm too.
	 */
	psiAxisGuess = 0.0;

	/*
	 * THE X-POINT SEED, CARRIED FORWARD FOR psi_ax's REASON AND ONE MORE.
	 *
	 * [boundary.xpoint] makes ( R_X, z_X ) unknowns, so the file's numbers are
	 * an initial value and the answer is wherever the solve left it. A fresh
	 * solver per adaptive cycle re-arms the border, and re-arming it with the
	 * file's seed would throw away the located null and start the search again
	 * from a point the coarse mesh has already improved on.
	 *
	 * AND THE SECOND REASON IS SHARPER THAN psi_ax's. The X-point border follows
	 * ONE saddle -- the seed is what selects it, exactly as the axis constraint's
	 * guess selects one O-point -- so a cycle restarting from the file's number
	 * could converge to a DIFFERENT null than the previous cycle did, and the
	 * refinement study would then be comparing two equilibria.
	 */
	xPointSeedR = 0.0;
	xPointSeedZ = 0.0;

	/*
	 * THE I_p PROFILE SCALE, CARRIED FORWARD FOR THE SAME REASON, AND IT HAS TO
	 * GO TO THE SOLVER.
	 *
	 * With [source] PlasmaCurrent the scale is a border unknown, and a fresh
	 * solver starts it at one and TELLS THE SHARED SOURCE SO before its first
	 * residual -- so a scale left on the source by the cycle before, by the
	 * Picard pre-stage or by a restart's file is overwritten unread. One is the
	 * profile tables' own amplitude, which the current then corrects, and
	 * starting there throws away what was established: the field handed on is
	 * the previous answer only together with the scale it was solved at.
	 * makeSolver() puts this on every bordered solver it builds, through
	 * setPlasmaCurrentScaleInitial(), consumed by that solver's first solve.
	 *
	 * SET BY a restart's file, by the Picard pre-stage's estimate, and by each
	 * converged cycle; a retry within a cycle starts from the cycle's, as it
	 * does from the cycle's currents. Empty is one. MEASUREMENTS.md M-312:
	 * reset to one, tables twice the size cost limited-tokamak two Newton
	 * steps in every adaptive cycle after the first, and DIII-D after one
	 * Picard sweep crawls, fails the retry rung too and exits 2; carried,
	 * both take the shipped tables' steps to the same psi_ax.
	 */

	/*
	 * ROADMAP.md ITEM 10: THE q-DRIVEN ROUTE, AND WHAT IT CARRIES ACROSS
	 * ADAPTIVE CYCLES.
	 *
	 * With [ source ] SafetyFactorFile the toroidal field is an OUTPUT: an
	 * outer Newton on the coefficients of `g^2` wraps the whole solve, one
	 * equilibrium per map evaluation. The coefficients are carried between
	 * cycles for exactly the reason psi_ax is -- a refined mesh starting the
	 * outer loop again from the vacuum guess would throw away every solve the
	 * coarse one paid for, and the loop is the expensive thing here.
	 *
	 * `toroidalDriven` is the PLASMA source rather than whatever handle the
	 * solver holds. A [[coils]] block wraps it, and setGGPrime() has to reach
	 * the object that evaluates the profiles -- the same trap
	 * setPlasmaSupport() is virtual for, met by keeping the inner pointer
	 * instead.
	 */

	try
	{
		if ( restartFrom.empty() )
			config = configText.empty()
				? std::make_unique<meq::Configuration>( argument )
				: std::make_unique<meq::Configuration>(
					meq::Configuration::fromString( configText, argument, baseDirectory ) );
		else
		{
			// A RE-SOLVE: the same document, [initialguess] the previous
			// state's .nc, and input paths resolved as the first solve's were.
			toml::value document = configText.empty()
				? meq::Configuration::documentFromFile( argument )
				: meq::Configuration::documentFromString( configText, argument );
			toml::table guess;
			guess.emplace( "Type", toml::value( std::string( "gridfunction" ) ) );
			guess.emplace( "File", toml::value( restartFrom ) );
			document.as_table()[ "initialguess" ] = toml::value( std::move( guess ) );
			std::string const directory = configText.empty()
				? std::filesystem::path( argument ).parent_path().string()
				: baseDirectory;
			config = std::make_unique<meq::Configuration>(
				meq::Configuration::fromDocument( document, argument, directory ) );
			// Under [adaptivity] the re-solve resumes on the file's mesh
			// only where setUp() can rebuild its domain from the file's
			// refined background, and is refused there otherwise.
		}

		// [source.extension]'s inner width, a fraction of the room the
		// vacuum leaves past the inner label, read off the [[coils]] before
		// any start is made, so every start takes the same width.
		if ( config->getSource().labelExtension.smooth )
			config->setInnerExtensionRoom( meq::innerExtensionRoom( *config ) );

		// THE MIRROR EXTRACTION'S GIVEN DECISIONS, checked before any work:
		// a box's, on its band, each count bandFamily() takes.
		if ( !mirrorDecisions.lines.empty() || !mirrorDecisions.outputLines.empty() || mirrorDecisions.nodes != 0
		     || mirrorDecisions.bandPsiNodes != 0 || mirrorDecisions.bandSigmaNodes != 0
		     || mirrorDecisions.bandSigmaDomains != 0 || mirrorDecisions.fieldDegree != 0 )
		{
			std::vector<double> const &lines = mirrorDecisions.lines;
			char const *refusal = nullptr;
			if ( !config->getSource().supportIsBox() )
				refusal = "they are a box mirror's open field lines, and this support is not a box";
			else if ( lines.size() == 1 )
				refusal = "a family has at least two lines";
			else if ( mirrorDecisions.nodes != 0
			          && ( mirrorDecisions.nodes < 3 || mirrorDecisions.nodes % 2 == 0 ) )
				refusal = "the node count is odd and at least 3, or 0 to derive it";
			else if ( mirrorDecisions.fieldDegree > meq::bandFieldDegreeCap )
				refusal = "the degree of B's fit is at most 64, or 0 to derive it";
			for ( std::size_t i = 0; refusal == nullptr && i < lines.size(); ++i )
				if ( !( lines[ i ] >= -meq::bandEdgeAbscissaTolerance
				        && lines[ i ] <= 1.0 + meq::bandEdgeAbscissaTolerance )
				     || ( i > 0 && !( lines[ i ] > lines[ i - 1 ] ) ) )
					refusal = "the lines' psi_n are strictly ascending in the band, the whole plasma\n"
					          "     [ 0, 1 ], to bandEdgeAbscissaTolerance";
			std::vector<double> const &values = mirrorDecisions.outputLines;
			for ( std::size_t i = 0; refusal == nullptr && i < values.size(); ++i )
				if ( !( values[ i ] >= -meq::bandEdgeAbscissaTolerance
				        && values[ i ] <= 1.0 + meq::bandEdgeAbscissaTolerance )
				     || ( i > 0 && !( values[ i ] > values[ i - 1 ] ) ) )
					refusal = "the values-only lines' psi_n are strictly ascending in the band, the whole\n"
					          "     plasma [ 0, 1 ], to bandEdgeAbscissaTolerance";
			if ( refusal != nullptr )
			{
				std::fprintf( stderr, "MEQ: the mirror extraction's decisions handed in are refused: %s.\n",
				              refusal );
				return ConfigurationError;
			}
		}

		// THE BAND TABLES, on the whole plasma, before anything reads the
		// profiles -- the fingerprint included, which then covers what the
		// source reads.
		bandsInForce = bandProfiles;

		/*
		 * THE INPUTS A SESSION OPENS AT (RunOptions::opening), taken as
		 * resolve() takes them -- a species' Maxwellian into its band
		 * slots, each replacing the table of its slot, and the contents and
		 * angular momentum into force -- so that a session reopened from the
		 * .nc a transport code's state was solved at is that state's exact
		 * restart, its fingerprint the file's (ADAPTIVE-SESSION-PLAN.md
		 * section 2.4). Only beside a restart file: a cold content-driven
		 * first solve is the transport code's continuation's to make.
		 */
		if ( !opening.held.empty() )
			throw std::invalid_argument(
				"a session does not open at a held plasma (RunOptions::opening's held): its pressure table is made "
				"at a solved state. Open it, then resolve() the plasma" );
		if ( !opening.species.empty() || !opening.angularMomentum.x.empty()
		     || !opening.profiles.empty() || !opening.bandProfiles.empty() )
		{
			if ( restartFrom.empty() )
				throw std::invalid_argument(
					"a session opens at given inputs (RunOptions::opening) only from a restart file "
					"(RunOptions::restartFrom): a cold content-driven first solve is a transport code's "
					"continuation from the configuration's tables (meq.manta's continue_to())" );
			std::string refusal;
			meq::SessionInput const taken = bandContent( opening, refusal );
			if ( !refusal.empty() )
				throw std::invalid_argument( "the opening inputs: " + refusal );
			for ( auto const &entry : taken.bandProfiles )
				if ( taken.profiles.count( entry.first ) != 0 || bandProfiles.count( entry.first ) != 0 )
					throw std::invalid_argument( "the slot \"" + entry.first + "\" is given both as a table "
					                             "and as a band table: give one" );
			for ( auto const &entry : taken.profiles )
			{
				bandsInForce.erase( entry.first );
				profiles[ entry.first ] = entry.second;
			}
			for ( auto const &entry : taken.bandProfiles )
			{
				profiles.erase( entry.first );
				bandsInForce[ entry.first ] = entry.second;
			}
			takeContents( taken );
		}
		bandTablesInto( *config, bandsInForce, profiles, bandSummary );
		if ( !bandsInForce.empty() )
			std::printf( "     band tables on psi_N in [ 0, 1 ], label to label: %s\n", bandSummary.c_str() );

		// THE INPUTS' FINGERPRINT, for the .nc and for a restart to compare.
		{
			toml::value const document = configText.empty()
				? meq::Configuration::documentFromFile( argument )
				: meq::Configuration::documentFromString( configText, argument );
			std::filesystem::path const base = configText.empty()
				? std::filesystem::path( argument ).parent_path()
				: std::filesystem::path( baseDirectory );
			inputDocumentText = documentFingerprintText( document, base );
			inputDigest = inputFingerprint( inputDocumentText, profiles, heldCrossing, contentsInForce,
			                                angularMomentumInForce );
		}

		// THE FORMATS BESIDE THE .nc: the file's keys or the command line's,
		// either one asking being enough. OutputConfig says why both are off.
		wantGridFunctions = wantGridFunctions || config->getOutput().gridFunctions;
		wantVtk = wantVtk || config->getOutput().vtk;

		/*
		 * A GENERATED MESH IS A BUILD PRODUCT, AND MEQ WILL NOT SOLVE ONE IT
		 * WAS NOT TOLD IS CURRENT.
		 *
		 * `[mesh.generate]` says the file NAMED under [mesh] File is made from
		 * this file's own geometry. MEQ cannot make it -- it links MFEM and
		 * not gmsh -- so it cannot check it either, and the failure it would
		 * otherwise walk into is the quiet kind this tree refuses everywhere
		 * else: edit a coil, forget to re-mesh, and the run converges at full
		 * order to the machine the PREVIOUS mesh described, with every printed
		 * number looking exactly as it should.
		 *
		 * So the handshake is explicit. `meq-run` generates and passes
		 * --mesh-ready; a person who has just run the generator by hand can
		 * pass it too, and is then making the claim themselves.
		 */
		if ( config->getMesh().generate.given && !meshReady )
		{
			std::fprintf( stderr,
				"MEQ: this configuration carries [mesh.generate], so its mesh\n"
				"     is the file's own build product -- and MEQ cannot make\n"
				"     it, because MEQ links MFEM and not gmsh.\n"
				"\n"
				"     Run it with the wrapper, which makes the mesh and then\n"
				"     runs this:\n"
				"\n"
				"         meq-run %s\n"
				"\n"
				"     or make the mesh yourself with the command that\n"
				"     `meq --mesh-command` prints, and say so by re-running\n"
				"     with --mesh-ready.\n",
				argument.c_str() );
			return ConfigurationError;
		}

		/*
		 * AN INVERSE SOLVE, AND THE TWO PAIRINGS ONLY THE DRIVER CAN SEE.
		 * INVERSE-AND-RECONSTRUCTION-PLAN.md IV-5.
		 *
		 * The configuration has already refused every pairing it can read --
		 * Free without [inverse], targets without Free, a non-normalised
		 * source, a subtracted conductor model, Track without
		 * [boundary.xpoint]. What is left is the build and the solver
		 * options: a configured Device, whose integrand uploads a SNAPSHOT of
		 * the coil current densities that a free current would leave stale
		 * (MEASUREMENTS.md M-239's class), and the border regularisation,
		 * which damps a square corner where an inverse solve's is rectangular
		 * and regularised by [inverse] Gamma instead. Both are refused here,
		 * before a mesh exists, where the library would refuse them at the
		 * first solve and report exit 2 for a configuration error.
		 */
		if ( config->getInverse().given )
		{
			if ( namedDevice )
			{
				std::fprintf( stderr,
					"MEQ: [inverse] is not solved under --device: the device\n"
					"     integrand uploads the coil currents once per operator\n"
					"     build, and a Free current moves between residuals, so\n"
					"     the device would integrate a stale machine. Run it on the\n"
					"     host.\n" );
				return ConfigurationError;
			}
			if ( config->getSolver().borderRegularisation > 0.0
			     || config->getSolver().borderCollinearityRegularisation > 0.0 )
			{
				std::fprintf( stderr,
					"MEQ: [solver] BorderRegularisation damps a SQUARE border\n"
					"     corner, and an inverse solve's is rectangular; its\n"
					"     regularisation is [inverse] Gamma. Remove one.\n" );
				return ConfigurationError;
			}
		}

		// THE CUT RULE UNDER A DEVICE IS meq::DeviceCutRoute's
		// (EDGE-NEWTON-PLAN.md CE-6), on an mhd source's device form, one-sided
		// or boxed. What still reads the cut elements in a host loop is refused
		// here, never switched off by the device: the two rules are two
		// discretisations, and a device run that quietly changed which one
		// would part from the host's answer.
		if ( namedDevice && config->getDiscretisation().cutRule )
		{
			char const *hostOnly = nullptr;
			if ( config->getSource().type != meq::SourceType::MHD )
				hostOnly = "this source has no device form (meq::makePlasmaSourceView()),\n"
				           "     so every element, cut or not, would be the element loop's\n"
				           "     on one host core";
			else if ( !config->getSource().getMHD().safetyFactorFile.empty() )
				hostOnly = "a target q (SafetyFactorFile) reads the cut elements' flux\n"
				           "     integrals in host loops";
			if ( hostOnly != nullptr )
			{
				std::fprintf( stderr,
					"MEQ: [discretisation] CutRule = true is not solved under --device\n"
					"     here: %s, until its device route lands\n"
					"     (EDGE-NEWTON-PLAN.md CE-6). A box support (SupportShape =\n"
					"     \"box\") defaults to the cut rule. To run this case on the\n"
					"     device, set [discretisation] CutRule = false.\n", hostOnly );
				return ConfigurationError;
			}
		}

		// THE LABEL TERMS OF A BOX'S ADAPTIVE LOOP UNDER A DEVICE ARE THE CUT
		// RULE'S (ADAPTIVE-SESSION-PLAN.md AS-5): L1 and L2 are read on the
		// cut elements' rules, on the device for an mhd box. A source with no
		// device form runs there only with CutRule = false, where no element
		// is certified cut and both terms would be zero without a word, so
		// the loop would refine as if the labels carried no error.
		if ( namedDevice && config->getAdaptivity().enabled && config->getSource().supportIsBox()
		     && config->getSource().type != meq::SourceType::MHD )
		{
			std::fprintf( stderr,
				"MEQ: [adaptivity] beside a box is not run under --device for this\n"
				"     source: its label terms (L1, the label jump indicator, and L2,\n"
				"     eta_1 on the cut elements) are read on the exact cut rule,\n"
				"     which this source has no device form for\n"
				"     (meq::makePlasmaSourceView()), and with CutRule = false they\n"
				"     would be zero. Run the adaptive loop on the host, or with an\n"
				"     mhd source (ADAPTIVE-SESSION-PLAN.md AS-5).\n" );
			return ConfigurationError;
		}

		// EVERY ANISOTROPY IS REFUSED UNDER A DEVICE (DEVICE-PLAN.md section
		// 10, M-470): its flux mass is a host coefficient or a flux law whose
		// residual and gradient run in MFEM's host element loop. Refused here,
		// before a mesh exists, where the solver would refuse it at the first
		// solve; `cpu` included, whose defaults (batched assembly) the law is
		// not measured on.
		if ( deviceGiven && config->getSource().anisotropy.given )
		{
			std::fprintf( stderr,
				"MEQ: [source.anisotropy] is not solved under --device: an\n"
				"     anisotropy's flux mass is a host coefficient or a flux law\n"
				"     whose residual and gradient run in MFEM's host element\n"
				"     loop (DEVICE-PLAN.md section 10). Run it on the host.\n" );
			return ConfigurationError;
		}
		// THE SMOOTH LABEL EXTENSION IS A HOST PROTOTYPE
		// (SMOOTH-LABEL-EXTENSION-PLAN.md SL-0): refused under every Device.
		if ( deviceGiven && config->getSource().labelExtension.smooth )
		{
			std::fprintf( stderr,
				"MEQ: [source.extension] Type = \"smooth\" is a host prototype and is\n"
				"     not solved under --device (SMOOTH-LABEL-EXTENSION-PLAN.md SL-0).\n" );
			return ConfigurationError;
		}
		// [discretisation] LabelReading = "post-processed" UNDER A DEVICE: each
		// pass ends in a postProcess() and re-enters the solve, and no device
		// arm of the passes has run (MEASUREMENTS.md M-623 is host only).
		// Refused here, `cpu` included, rather than measured on a device run.
		if ( deviceGiven
		     && config->getDiscretisation().labelReading == meq::LabelReadingType::PostProcessed )
		{
			std::fprintf( stderr,
				"MEQ: [discretisation] LabelReading = \"post-processed\" is not\n"
				"     solved under --device: its passes re-enter the solve and\n"
				"     post-process after each, and that loop has not run on a\n"
				"     device. Run it on the host, or remove the key.\n" );
			return ConfigurationError;
		}
		// A tau THAT FOLLOWS THE REACTION is state dependent, which puts the
		// face constraint on MFEM's live non-linear slot. Its residual and
		// gradient take upstream's device seam where the device integrand
		// does; its border columns' face term, the reconstruction and its
		// tangent, and a rotating source's residual are host loops
		// (DEVICE-PLAN.md section 8). Refused rather than run there.
		if ( namedDevice && config->getDiscretisation().tauFollowsReaction > 0.0 )
		{
			std::fprintf( stderr,
				"MEQ: [discretisation] TauFollowsReaction is not solved under\n"
				"     --device: a state-dependent tau leaves its border columns,\n"
				"     the reconstruction and a rotating source's residual as\n"
				"     host loops, so part of the solve would run on one host\n"
				"     core. Run it on the host, or use a constant Tau.\n" );
			return ConfigurationError;
		}

		coils = meq::makeCoilSet( config->getCoils(),
		                          config->getSource().permeability(), argument );

		/*
		 * `[conductors] Model` -- AND THE COIL SET IS DROPPED WHEN IT IS TAKEN.
		 *
		 * The two routes are exclusive and the exclusion has to be made HERE,
		 * before the source is wrapped, because the wrapping is what would
		 * double count. Under the split the conductor's current is carried by
		 * psi_c and psi_c alone; leaving meq::CoilAugmentedSource in place as
		 * well would put the same amperes into F a second time, and nothing
		 * downstream could see it -- the solve converges, the borders close,
		 * and `coil_current` in the output reports the file's own figure while
		 * the equilibrium carries twice it.
		 *
		 * `coils` is released rather than merely unused, so that every later
		 * `if ( coils )` in this file -- the source wrapping, the
		 * inside-the-mesh check, the conductor guess, the critical-point
		 * screen -- takes the no-coil branch without any of them having to
		 * learn about this key.
		 */
		conductorField = meq::makeConductorField(
			config->getCoils(), config->getConductors(),
			config->getSource().permeability(), argument );
		if ( conductorField )
			coils.reset();

		conductorGeometry = coils ? coils.get()
		                  : conductorField ? &conductorField->coils()
		                                   : nullptr;

		// [inverse]'s circuits and their seeds, read from the set the source
		// will carry. The configuration has refused a subtracted conductor
		// model beside [inverse], so `coils` is the meshed set here.
		if ( config->getInverse().given && coils )
		{
			freeCircuits = meq::makeFreeCircuits( config->getCoils() );
			for ( meq::FreeCircuit const &circuit : freeCircuits )
				inverseSeeds.push_back(
					coils->coil( circuit.coils.front() ).current()
					/circuit.multipliers.front() );
			inverseCurrents = inverseSeeds;
		}

		/*
		 * AND IT SAYS SO, LOUDLY, BEFORE ANYTHING IS SOLVED.
		 *
		 * TWO THINGS CHANGE MEANING UNDER THE SPLIT AND NEITHER IS VISIBLE IN
		 * ANY FILE. The solved field becomes `psi_p = psi - psi_c`, so a stored
		 * `.gf` written by this run is a REMAINDER and a `.gf` handed to it is
		 * read as one -- and the format cannot record which, which is the
		 * whole reason CS-6 makes the `.nc` the restart (CLAUDE_FB.md, *The
		 * `.gf` cannot say it holds a remainder, so the `.nc` is the restart*).
		 * For a `.gf` warm start, the only thing standing between a user and a
		 * silently wrong restart is this paragraph on stdout.
		 *
		 * THE USER KNOWS WHAT THEY ARE DOING, WHICH IS THE POSITION TAKEN
		 * DELIBERATELY: the warm start's meaning is allowed to change rather
		 * than the key being refused alongside a guess. What is not allowed is
		 * for it to change quietly.
		 *
		 * `fflush`, because this is stdout and the exit paths below write to
		 * stderr: interleaved, a warning about a restart can arrive after the
		 * error it explains.
		 */
		if ( conductorField )
		{
			bool const filaments =
				config->getConductors().model == meq::ConductorModel::Filament;
			char const *what = filaments
				? "point filaments at their centres"
				: "rectangles of uniform current density";

			/*
			 * THE BLOCK COUNT AND NOT THE CONDUCTOR COUNT, because a divided
			 * block is several of the second and one of the first -- and the
			 * first is what the author wrote. Reporting "256 conductors" to
			 * somebody who wrote four [[coils]] blocks reads as a parse fault.
			 */
			std::size_t const blocks = config->getCoils().coils.size();

			std::printf(
				"MEQ: [conductors] Model = \"%s\": %d conductor%s taken OUT of\n"
				"     the mesh and evaluated analytically as\n"
				// THE MODEL DESCRIPTION GETS A LINE TO ITSELF, so that neither
				// of the two spellings can push the banner past eighty columns
				// -- which the longer one did when it shared a line.
				"       %s,\n"
				"     carrying %+.6e A in total.  MEQ solves for the\n"
				"     REMAINDER psi_p = psi - psi_c; the conductors are not a\n"
				"     domain source on this run and the mesh need not resolve\n"
				"     them.\n",
				filaments ? "filament" : "subtracted",
				static_cast<int>( blocks ),
				blocks == 1 ? "" : "s",
				what,
				conductorField->totalCurrent() );

			/*
			 * AND THE STACK, WHENEVER IT IS NOT ONE PER BLOCK.
			 *
			 * A SUBDIVIDED RUN IS A DIFFERENT CONDUCTOR MODEL FROM THE DEFAULT
			 * AND NOT A FINER ONE, which is why this is printed rather than
			 * left to the file. MEASUREMENTS.md M-154 reproduces `freegs4e`'s
			 * filament machine to 2.8e-05 BECAUSE the default puts one point at
			 * each rectangle's centre where that code puts its own; a stack
			 * moves MEQ towards the real winding and away from that reference.
			 * M-166 sizes it the other way -- on MAST-U's solenoid the default
			 * is a factor of 5.3 from the rectangle at the plasma -- so neither
			 * setting is the safe one and a run must say which it took.
			 */
			if ( filaments && conductorField->filamentCount() > blocks )
				std::printf(
					"     Each rectangle is DIVIDED: %d blocks as %d filaments,\n"
					"     by [conductors] FilamentSize and [[coils]] FilamentsR\n"
					"     / FilamentsZ.  This is a different conductor model\n"
					"     from one filament per block, not a finer one -- see\n"
					"     MEASUREMENTS.md M-166.\n",
					static_cast<int>( blocks ),
					static_cast<int>( conductorField->filamentCount() ) );

			if ( config->getInitialGuess().type
			         == meq::InitialGuessType::GridFunction
			     && !config->getInitialGuess().fromNetCDF()
			     && config->getInitialGuess().content
			        == meq::GuessContent::Remainder )
				std::printf(
					"MEQ: WARNING: the warm start CHANGES MEANING on this run.\n"
					"     [initialguess] File is read as psi_p, the REMAINDER,\n"
					"     and NOT as psi -- because psi_p is the field this run\n"
					"     solves for. A .gf carries no record of which it holds,\n"
					"     so a guess written by a run WITHOUT [conductors] is read\n"
					"     here as though psi_c had already been taken out of it,\n"
					"     and the solve starts one whole conductor field away from\n"
					"     where it believes it does. The psi this run WRITES is\n"
					"     psi_p for the same reason.\n"
					"     Set [initialguess] Content = \"total\" if that file\n"
					"     holds psi -- a meshed run's answer, say -- and psi_c\n"
					"     will be taken off it as it is read.\n" );

			std::fflush( stdout );
		}

		/*
		 * `[source.anisotropy]`: Delta( Psi, z ) = A f( Psi ) h( z ), its two
		 * tables read as every profile table is. BORROWED by every solver
		 * makeSolver() builds, so built once and kept: a re-solve's
		 * configuration is the same file, and a solver may outlive this call.
		 *
		 * h's support must lie inside the box, |z| < AxialEdge: Delta is
		 * mu0 sum_s ( p_par - p_perp )/B^2, zero where there is no plasma,
		 * and the throat's report reads B as |q| on the box's ends. Ends
		 * fitted to the field are checked on the answer, where the report
		 * reads the largest |Delta| on them.
		 */
		if ( config->getSource().anisotropy.isClosure() && !anisotropy )
		{
			// Its bracket is the source's (meq::makeNormalisedSource()).
			meq::SourceConfig const &posed = config->getSource();
			meq::AnisotropyConfig const &closure = posed.anisotropy;
			std::shared_ptr<meq::ClosureTable const> const pressure
				= meq::loadClosureTable( posed, closure.pressureFile, "PressureFile", argument );
			anisotropy = std::make_unique<meq::TabulatedFieldAnisotropy const>( pressure, closure.fraction );
			if ( !closure.parallelPressureFile.empty() )
				closureParallel = meq::loadClosureTable( posed, closure.parallelPressureFile, "ParallelPressureFile", argument );
			std::vector<meq::SpeciesParameters> const &named = posed.getRotating().species;
			std::printf( "MEQ: [source.anisotropy] a closure for %g of the %s, on abs( z ) up to %g: Delta reads the "
			             "solve's B, the bracket in the gauge that pins the %s\n", closure.fraction,
			             named[ closure.species ].name.c_str(), pressure->axialEdge(),
			             named[ closure.pinnedSpecies ].name.c_str() );
		}
		if ( config->getSource().anisotropy.given && !anisotropy )
		{
			meq::AnisotropyConfig const &posed = config->getSource().anisotropy;
			auto table = [ this ]( std::string const &file, std::string const &key )
			{
				try
				{
					return meq::SplineProfile::fromFile( file );
				}
				catch ( std::exception const &error )
				{
					throw meq::ConfigError( argument, "source.anisotropy." + key,
					                        "could not read the profile file '" + file + "': "
					                        + error.what() );
				}
			};
			meq::SplineProfile flux = table( posed.fluxShapeFile, "FluxShapeFile" );
			meq::SplineProfile axial = table( posed.axialShapeFile, "AxialShapeFile" );
			double const edge = config->getSource().axialEdge;
			std::pair<double, double> const zSupport = axial.domain();
			if ( !( zSupport.first >= -edge && zSupport.second <= edge ) )
				throw meq::ConfigError( argument, "source.anisotropy.AxialShapeFile",
					"spans z = " + std::to_string( zSupport.first ) + " to " + std::to_string( zSupport.second )
					+ ", and the box ends at |z| = AxialEdge = " + std::to_string( edge ) + ": Delta is "
					"mu0 sum_s ( p_par - p_perp )/B^2, zero where there is no plasma. Tabulate h( z ) "
					"inside the box; it is zero outside its first and last knot" );
			auto prescribed = std::make_unique<meq::SeparableAnisotropy const>( posed.amplitude,
				std::move( flux ), std::move( axial ) );
			std::printf( "MEQ: [source.anisotropy] Delta( Psi, z ) = %.6g f( Psi ) h( z ), f on Psi in "
			             "( %g, %g ) and h on z in ( %g, %g ), zero outside\n", posed.amplitude,
			             prescribed->psiSupport().first, prescribed->psiSupport().second,
			             prescribed->zSupport().first, prescribed->zSupport().second );
			anisotropy = std::move( prescribed );
		}

		buildSources();

		if ( config->getBoundary().type == meq::BoundaryDataType::Exact )
		{
			std::fprintf( stderr,
				"MEQ: [boundary] Type = \"exact\" needs the source's closed-form\n"
				"     solution, which meq::Source does not carry -- it is a\n"
				"     convergence-study device and lives in the test fixtures.\n"
				"     Use Type = \"zero\" for the fixed-boundary problem.\n" );
			return ConfigurationError;
		}
	}
	catch ( std::exception const &error )
	{
		std::fprintf( stderr, "MEQ: %s\n", error.what() );
		return ConfigurationError;
	}

	// REFUSED RATHER THAN IGNORED, as a second configuration file is: a cap
	// on a loop the run does not have would read as having bounded something.
	if ( qIterationCap && !toroidalDriven )
	{
		std::fprintf( stderr,
			"MEQ: --q-iteration-cap caps the q-driven outer loop, and %s has\n"
			"     none: it names no [source] SafetyFactorFile.\n",
			argument.c_str() );
		return ConfigurationError;
	}

	/*
	 * ---- the two performance keys, resolved before any work is done ----
	 *
	 * [solver] AssemblyMode and TraceSolver are the only keys in the file whose
	 * validity depends on how MFEM was BUILT rather than on what the file says.
	 * Config parses the spelling and stops there, deliberately: it is one of the
	 * four translation units CI compiles without MFEM at all, so it cannot ask
	 * whether this build has OpenMP, or PARDISO, or cuDSS.
	 *
	 * So the question is asked here, and asked ONCE, before a mesh is built or a
	 * source is assembled -- a run that is going to be refused for its build
	 * should be refused in milliseconds and not after the first cycle. That also
	 * means setAssemblyMode() and setTraceSolver() inside makeSolver() cannot
	 * throw, which matters because makeSolver() runs once per adaptive cycle and
	 * an exception there would be indistinguishable from a failed solve.
	 *
	 * Exit code 1, because an unavailable solver is a configuration fault: the
	 * file asks for something this binary cannot do. The message names the CMake
	 * option rather than the symptom, since the fix is a rebuild.
	 */

	assemblyMode =
		( config->getSolver().assemblyMode == meq::AssemblyModeType::Batched )
			? AM::Batched
		: ( config->getSolver().assemblyMode == meq::AssemblyModeType::Threaded )
		? AM::Threaded : AM::Serial;

	/*
	 * ON A DEVICE, AN UNSTATED ASSEMBLY MODE IS **BATCHED**: UNDER A DEVICE
	 * NOTHING RUNS ON ONE HOST CORE THAT A KERNEL CAN DO.
	 *
	 * AssemblyMode::Batched puts the element matrices and the interior-face
	 * potential term through upstream's kernels (HDGElementMassBatched,
	 * HDGElementDivBatched, HDGFaceScatterBatched) instead of a host call per
	 * element and per face. Serial there is one core under a Device, because
	 * MFEM switches its host threading off whenever a Device is configured;
	 * on fixed-f-diiid at 102,840 triangles the two serial loops are 71% of
	 * the first assembly, 2.42 s of an A100 run's 22.5 (MEASUREMENTS.md
	 * M-319).
	 *
	 * **IT IS NOT BIT-REPRODUCIBLE, AND THAT IS NOT A REQUIREMENT OF A DEVICE
	 * RUN.** The face kernel's `D` accumulation goes through AtomicAdd from
	 * three or four faces per element, so the arrival order shows in the last
	 * bit, 3.5e-16 to 4.7e-16. No run is converged in the physics to
	 * that, and *"--device cuda reproduces --device cpu"* is checked on
	 * printed digits, which a reordered sum does not reach. Bit-exactness is
	 * a TEST instrument: a test, or a caller bisecting a device fault to the
	 * bit, names `AssemblyMode = "serial"` and gets the per-element and
	 * per-face host loops, in element order.
	 *
	 * **AND NOT Threaded, THE HOST DEFAULT.** A Device and a host OpenMP
	 * region that touches MFEM memory are mutually exclusive -- MEQ's own
	 * M-188 -- so `Threaded` under `--device` is REFUSED above one thread a
	 * few lines down.
	 *
	 * ONLY WHERE THE FILE SAID NOTHING. A configuration that names a mode has a
	 * reason and gets what it named -- the same line `[solver] AssemblyMode`
	 * already draws between an asked-for mode, which is refused when it cannot
	 * be honoured, and an inherited one, which is downgraded.
	 *
	 * AND TWO OF THE THREE AXES MOVE ON A DEVICE, NOT ONE. LocalFactorMode
	 * joins it, and the argument that used to keep it off everywhere has
	 * expired rather than been overruled: CanCacheCondensation() refused
	 * outright under LocalFactorMode::Batched -- "the batched factorisation
	 * owns AiBt and the Schur complement itself and handing them in would be
	 * two owners of one buffer" -- so the key BOUGHT a batched factorisation
	 * and PAID the condensation cache. Upstream has since handed
	 * FactorElementsBatched() the cache's own buffer, and the DIII-D machine
	 * case now reports `condensation cache yes` on both rows. The trade is
	 * gone and what is left is the gain.
	 *
	 * ON A DEVICE IT IS ALSO THE ROUTE, WHICH THE HOST MEASUREMENT CANNOT SEE.
	 * The batched local factorisation and the batched local solve are what
	 * reach BatchedLinAlg, whose GPUBlas backend is the one linked here; with
	 * the key off, CanBatchLocalSolve() refuses on lfac_mode alone and the
	 * element-local dense algebra -- upstream's group 1 -- stays on the host
	 * under --device. Measured on machine-f-diiid, ComputeH is 1.97x faster on
	 * the host and 1.54x under CUDA with it on, and psi_ax does not move.
	 * MEASUREMENTS.md M-185.
	 *
	 * THE HOST DEFAULT STAYS Serial, and that is not an inconsistency. The
	 * whole-run gain there is about 1.5%, inside the spread of two runs of one
	 * binary, and it is a mode this tree has never asserted bit-for-bit against
	 * the other -- so it is not a reason to move a default a device run has a
	 * reason to move. TraceAssemblyMode is no longer off anywhere: it is ON BY DEFAULT,
	 * host and device alike, because it is the one axis of the three measured
	 * to pay -- 7 to 9 per cent of the DIII-D solve at OMP = MKL = 8, in every
	 * round of an interleaved cross, MEASUREMENTS.md M-99. It is still the one
	 * mode here that is not bit exact, so a caller comparing two runs to the
	 * bit names `TraceAssemblyMode = "serial"` and gets it.
	 */
	onDevice = namedDevice;
	if ( onDevice && !config->getSolver().assemblyModeWasGiven )
		assemblyMode = AM::Batched;

	localFactorMode =
		( config->getSolver().localFactorMode == meq::LocalFactorModeType::Batched )
			? LFM::Batched : LFM::Serial;
	if ( onDevice && !config->getSolver().localFactorModeWasGiven )
		localFactorMode = LFM::Batched;

	traceSolver = TS::UMFPack;
	switch ( config->getSolver().traceSolver )
	{
		case meq::TraceSolverType::UMFPack: traceSolver = TS::UMFPack; break;
		case meq::TraceSolverType::Pardiso: traceSolver = TS::Pardiso; break;
		case meq::TraceSolverType::cuDSS:   traceSolver = TS::cuDSS;   break;
	}

	/*
	 * cuDSS IS THE TRACE SOLVER UNDER CUDA -- DEVICE-PLAN.md section 3.3
	 * ITEM 6, AND IT IS THE STEP THAT SPENDS THE BIT-EXACTNESS INSTRUMENT.
	 *
	 * **WHAT IT BUYS IS RESIDENCY AND NOT A TRACE-SOLVE SPEEDUP**, which is
	 * the half that was not obvious until it was measured.
	 * Probed at the flush under PARDISO, all 168 bordered columns of a
	 * twelve-step run are `H+ D-`: host-valid
	 * and device-invalid, never on the device at all. `NPCReduce` and
	 * `NPCRecover` are both kernels; the host direct solve BETWEEN them is what
	 * lands the answer on the host. *A leg's residency is a property of what
	 * produces its data, not of what consumes it* -- so every MEQ kernel that
	 * reads the state is paying an upload, and item 4's `dotAll()` gate, which
	 * is a predicate on `Memory::DeviceIsValid()`, cannot open while a host
	 * solver produces the columns. **This is the one change that can open it,
	 * and it opens it without a line of item 4 being touched.**
	 *
	 * **CUDA_MASK AND NOT DEVICE_MASK, WHICH IS NOT A DETAIL.**
	 * `DEVICE_MASK = CUDA_MASK | HIP_MASK | DEBUG_DEVICE`, so `--device debug`
	 * is a Device by that test -- and it is a Device with no GPU execution in
	 * the process at all, where a CUDA library has nothing to run on. The two
	 * keys above are right to use DEVICE_MASK, because batching is about
	 * memory and about which route the library takes; this one is about a
	 * vendor library actually executing, and the masks are different questions.
	 *
	 * **AND IT REPRODUCES TO THE BIT.** cuDSS 0.8.0 is deterministic only in
	 * its deterministic mode, which it supports for one right-hand side, so
	 * the trace solver walks MEQ's N + 4 columns one solve at a time on one
	 * factorisation (Columnwise, MEASUREMENTS.md M-546): five runs of the
	 * limited tokamak in single read the same digits, where the blocked solve
	 * spread psi_ax by 4.8e-5.
	 *
	 * Inherited only. A file naming a trace solver gets the one it named, on a
	 * device as anywhere else -- *an inherited default has to be honourable in
	 * the configuration that inherits it, and a stated one is not a default at
	 * all.* And `traceSolverAvailable()` because a build without
	 * MFEM_USE_CUDSS must keep PARDISO rather than reach a package it lacks.
	 */
	onCuda = namedCuda;
	if ( onCuda && !config->getSolver().traceSolverWasGiven
	     && meq::GradShafranovSolver::traceSolverAvailable( TS::cuDSS ) )
		traceSolver = TS::cuDSS;

	// [solver] CompensatedResidual: asked for, it is refused until MFEM's
	// SetCompensatedResidual() is in the install, since the half of it that
	// matters is MFEM's (MEASUREMENTS.md M-481).
	if ( config->getSolver().compensatedResidual.value_or( false )
	     && !meq::GradShafranovSolver::compensatedResidualAvailable() )
	{
		std::fprintf( stderr,
			"MEQ: [solver] CompensatedResidual = true needs MFEM's\n"
			"     MixedSystemHybridization::SetCompensatedResidual(), which this MFEM\n"
			"     does not have: it is requested upstream and has not landed.\n"
			"     Take the key out, or build against an MFEM that has it.\n" );
		return ConfigurationError;
	}
	// [solver] CompensatedAssembly, refused the same way where MFEM has no
	// SetCompensatedAssembly().
	if ( config->getSolver().compensatedAssembly.value_or( false )
	     && !meq::GradShafranovSolver::compensatedAssemblyAvailable() )
	{
		std::fprintf( stderr,
			"MEQ: [solver] CompensatedAssembly = true needs MFEM's\n"
			"     MixedSystemHybridization::SetCompensatedAssembly(), which this MFEM\n"
			"     does not have. Take the key out, or build against an MFEM\n"
			"     that has it.\n" );
		return ConfigurationError;
	}

	if ( !meq::GradShafranovSolver::assemblyModeAvailable( assemblyMode ) )
	{
		/*
		 * ASKED FOR IS REFUSED; INHERITED IS DOWNGRADED. The default is
		 * "threaded" and most builds of MFEM have neither MFEM_USE_OPENMP nor
		 * MFEM_THREAD_SAFE, so refusing unconditionally would make every
		 * example in this repository fail on a stock build -- including the one
		 * CI compiles. A file that says nothing has expressed no preference and
		 * gets the mode that works.
		 *
		 * A file that SAYS "threaded" is a different matter and is refused, for
		 * the reason the trace solver is refused two paragraphs down: a caller
		 * naming a mode has a reason, and silently doing something else would
		 * be invisible in the answer, both modes reaching the same equilibrium.
		 */
		if ( config->getSolver().assemblyModeWasGiven )
		{
			std::fprintf( stderr,
				"MEQ: [solver] AssemblyMode = \"threaded\" needs an MFEM built with\n"
				"     both MFEM_USE_OPENMP and MFEM_THREAD_SAFE, and this one has at\n"
				"     least one of them off. MFEM aborts rather than falling back to\n"
				"     the serial loop, so this is refused here instead.\n"
				"     Use AssemblyMode = \"serial\", or rebuild MFEM.\n" );
			return ConfigurationError;
		}
		assemblyMode = AM::Serial;
	}

	/*
	 * AND A DEVICE REFUSES "threaded" ABOVE ONE THREAD, BECAUSE MFEM'S MEMORY
	 * MANAGER IS NOT THREAD SAFE AND THE FAILURE NAMES NOTHING.
	 *
	 * Under an mfem::Device the lazy registrations in Memory<T>::MakeAlias(),
	 * SetDeviceMemoryType() and the device arms of Read/Write/ReadWrite insert
	 * into general/mem_manager.cpp's `maps->memories` and `maps->aliases` --
	 * two bare std::unordered_maps with no mutex, no critical section and no
	 * atomic anywhere in the file. MixedSystemForm's assembly element loops are
	 * `#pragma omp parallel`, so with a Device configured those insertions come
	 * from every thread at once and the container corrupts. WITHOUT a Device
	 * those arms are never taken at all, which is why host threaded assembly
	 * has always been safe and why this is a device-only refusal.
	 *
	 * MEASURED with a thread count rather than argued, same binary and same
	 * file: OMP_NUM_THREADS=1 exits 0 and reproduces the host's own 7 / 3 / 2
	 * Newton counts, OMP_NUM_THREADS=8 aborts in
	 * MemoryManager::CheckHostMemoryType_ with "alias pointer is not
	 * registered". --device debug at 8 threads aborts identically with no GPU
	 * arithmetic anywhere, which is what rules out the CUDA driver and names
	 * the map. DEVICE-PLAN.md section 3.3, item 7.
	 *
	 * IT IS KEYED ON THE THREAD COUNT AND NOT ON THE MODE, because one thread
	 * provably works and refusing it would refuse a configuration this project
	 * has measured. Unset counts as unsafe: OpenMP then takes the core count.
	 *
	 * AND THE ABORT IT DESCRIBES IS A PROPERTY OF THE INSTALLED MFEM, NOT OF
	 * MFEM. ../mfem/install predates MixedSystemHybridization::ThreadHostLoops(),
	 * which meq-integration carries and which DECLINES this combination with a
	 * one-time warning and runs the loops serially. Once the install is
	 * refreshed the crash stops and this refusal rests on MEQ's own rule
	 * instead -- a mode the FILE asked for and that cannot be honoured is
	 * refused, where only an inherited default is silently downgraded, which is
	 * exactly the asymmetry the check above this one implements. THE MESSAGE IS
	 * WHAT WILL NEED REVISITING THEN, not the exit code. MEASUREMENTS.md M-188.
	 *
	 * AND IT IS A REFUSAL RATHER THAN A DOWNGRADE because reaching here with
	 * Threaded means the FILE asked for it -- an inherited default was already
	 * moved to Batched above, on a device. It costs residency nothing either
	 * way: MFEM's own ThreadHostLoops() returns false whenever a Device is
	 * configured, so the library turns its host threading off by design and
	 * the collision is only ever with MEQ's own.
	 */
	if ( onDevice && assemblyMode == AM::Threaded )
	{
		char const *const ompEnv = std::getenv( "OMP_NUM_THREADS" );
		int const ompCount = ompEnv ? std::atoi( ompEnv ) : 0;
		if ( ompCount != 1 )
		{
			std::fprintf( stderr,
				"MEQ: [solver] AssemblyMode = \"threaded\" cannot be combined with\n"
				"     --device above one thread. MFEM registers buffers lazily in its\n"
				"     memory manager once a device is configured, and those maps are\n"
				"     not thread safe, so the threaded assembly loop corrupts them and\n"
				"     the run aborts inside MemoryManager::CheckHostMemoryType_ with a\n"
				"     message naming neither this key nor --device.\n"
				"     Use AssemblyMode = \"batched\", which is the device route anyway,\n"
				"     or drop --device. OMP_NUM_THREADS=1 is also honoured.\n" );
			return ConfigurationError;
		}
	}

	/*
	 * THE CONFIG-FILE ROUTE TO cuDSS IS REFUSED EVEN WHERE THE BUILD HAS IT,
	 * AND THE REASON IS NOT THAT cuDSS IS UNIMPLEMENTED. IT IS THAT A FILE
	 * NAMING IT IS ASKING MEQ TO CONFIGURE A DEVICE FOR ONE LEG OF THE SOLVE.
	 *
	 * A device solver is only worth having if the data STAYS on the device.
	 * MFEM's own plan for this -- doc/HDG-DEVICE-OFFLOAD.md on the branch MEQ
	 * builds from -- divides the element-local work into four groups and
	 * measures their shares:
	 *
	 *     group 1  local dense linear algebra     7-10% of an NPC step
	 *     group 2  the integrators               46-53%
	 *     group 3  the scatter into the matrix   12-17%
	 *     group 4  THE TRACE SOLVE               26-31%   <- this is cuDSS
	 *
	 * and it gates the whole thing on group 2, in its own words: "Two of the
	 * four groups are nearly free and doing only those is worse than doing
	 * nothing. Groups 1 and 4 leave the integrators on the host, so every
	 * iteration would copy the local blocks host-device around host-side
	 * integrator work -- plausibly slower than staying on the host throughout."
	 *
	 * THAT SENTENCE DESCRIBES THE CONFIGURATION A CONFIG-FILE cuDSS REACHES,
	 * WHICH IS WHY IT STILL DECIDES THIS GATE -- AND IT NO LONGER DESCRIBES
	 * --device cuda. The route the other three groups needed is not a
	 * partial-assembly rewrite and never was: PA's economic case is sum
	 * factorisation on tensor-product elements and MEQ is triangles
	 * everywhere, so no amount of it would apply here. What carries them is
	 * MFEM's BATCHED element and face kernels, reached through [solver]
	 * AssemblyMode, LocalFactorMode and TraceAssemblyMode, together with MEQ's
	 * own five nvcc-compiled translation units for the integrand it owns.
	 * Asked of the library on machine-f-diiid, --device cuda takes the device
	 * integrand, the batched nonlinear residual and gradient, the batched
	 * local solve, the whole NPC traversal, the condensation cache and the
	 * batched trace assembly; the same file on --device cpu takes none of the
	 * first three. MEASUREMENTS.md M-223.
	 *
	 * So exposing cuDSS from a config file is precisely the group-4-alone case
	 * FOR THE PROCESS THAT WOULD REACH IT, which is a process with no
	 * mfem::Device in it until this key made one: MEQ would configure a Device
	 * on the strength of a trace-solver name, every Vector in the process
	 * would allocate through it, none of the batched routes above would be
	 * asked for, and each Newton iteration would pay a round trip for a leg
	 * that MEQ's own profile puts at 20.1% of a threaded step
	 * (MEASUREMENTS.md M-126). The gate below is therefore about the DEVICE
	 * and not about the solver: a caller who has already asked for one on the
	 * command line is not in that case at all, and gets cuDSS.
	 *
	 * THERE IS ALSO AN IMMEDIATE FAILURE, and it is what made the refusal
	 * urgent rather than merely principled. Without a Device, CuDSSSolver does
	 * not fall back: it reads its matrix through SparseMatrix::ReadI/ReadJ/
	 * ReadData and its vectors through Read()/Write(), which hand back HOST
	 * pointers, and it aborts inside CUDA with
	 * `cudaMemcpyDeviceToDevice ... invalid argument` -- a message with nothing
	 * in it about the key that caused it.
	 *
	 * The LIBRARY still offers cuDSS and should: it is how correctness on the
	 * device path is checked at all. tests/performance/TraceSolverScaling.cpp
	 * constructs the Device first, and the `cuDSSTraceSolver` ctest pins cuDSS
	 * against UMFPACK. What is refused here is only the config-file route, and
	 * `--device cuda` is what opens it.
	 */
	/*
	 * SO THE GATE IS `WITHOUT A DEVICE` RATHER THAN `ALWAYS`, because --device
	 * changes which half of the argument above applies.
	 *
	 * The refusal has two reasons and they are not equally durable. The
	 * IMMEDIATE one -- CuDSSSolver reads host pointers through the
	 * device-aware accessors and aborts inside CUDA -- is a statement about a
	 * process with no mfem::Device in it, and `--device cuda` removes it.
	 * The STANDING one -- the trade, and the reproducibility -- is a statement
	 * about what a FILE may decide on the reader's behalf, and that is
	 * untouched by the rest of the solve having reached the device.
	 *
	 * What the trade argument actually says is that MEQ should not CONFIGURE a
	 * device in order to reach cuDSS. It does not say that a caller who has
	 * already configured one, deliberately, on the command line, and who is
	 * therefore already paying for every Vector to live on the device, must
	 * then be denied the one part of the solve that can use it. For that caller
	 * cuDSS is the cheap option rather than the expensive one, and refusing it
	 * would leave the device path measurable only from the library.
	 *
	 * So the config file alone still cannot reach cuDSS -- which is what
	 * theDriverRefusesASolverItCannotHonour pins, and it runs without the flag.
	 */
	if ( traceSolver == TS::cuDSS && !deviceWanted )
	{
		std::fprintf( stderr,
			"MEQ: [solver] TraceSolver = \"cudss\" needs a device, and this run\n"
			"     configured none. Add --device cuda to ask for one.\n"
			"\n"
			"     It is not reachable from the configuration file alone, and\n"
			"     that is withheld rather than unimplemented. A device solver\n"
			"     is only worth having if the data stays on the device, and a\n"
			"     file that names no device reaches none of the batched routes\n"
			"     that put it there -- so this key alone would configure a\n"
			"     device for the trace solve and nothing else, copying the\n"
			"     system across the bus once per iteration to accelerate a leg\n"
			"     worth about a fifth of a step. Asking for the device makes\n"
			"     the rest of the solve resident with it.\n"
			"\n"
			"     Without --device this would not fall back either: CuDSSSolver\n"
			"     reads host pointers through the device-aware accessors and\n"
			"     aborts inside CUDA with a message naming cudaMemcpy and\n"
			"     nothing about the key that caused it.\n"
			"\n"
			"     Use \"umfpack\" or \"pardiso\", or pass --device cuda.\n" );
		return ConfigurationError;
	}

	if ( !meq::GradShafranovSolver::traceSolverAvailable( traceSolver ) )
	{
		/*
		 * ASKED FOR IS REFUSED; INHERITED IS DOWNGRADED, exactly as for
		 * AssemblyMode above and for the same reason. The default is "pardiso"
		 * and most builds of MFEM have no MFEM_USE_MKL_PARDISO, so refusing
		 * unconditionally would make every example in this repository fail on a
		 * stock build. A file that says nothing has expressed no preference and
		 * gets the solver that is there.
		 *
		 * The downgrade is to UMFPack unconditionally rather than to whatever
		 * the library's defaultTraceSolver() would pick, because that function
		 * has already picked -- it is what put PARDISO here. UMFPack is the
		 * fallback in both places, and a build with neither package does not
		 * configure: MEQ needs UMFPack or PARDISO on the host.
		 */
		if ( config->getSolver().traceSolverWasGiven )
		{
			char const *needs =
				( traceSolver == TS::Pardiso ) ? "MFEM_USE_MKL_PARDISO"
				: ( traceSolver == TS::cuDSS ) ? "MFEM_USE_CUDSS" : "MFEM_USE_SUITESPARSE";
			std::fprintf( stderr,
				"MEQ: [solver] TraceSolver names a solver this build does not have;\n"
				"     it needs %s. It is refused rather than\n"
				"     silently replaced, because a caller naming a solver has a\n"
				"     reason -- and all three reach the same equilibrium, so the\n"
				"     substitution would be invisible in the answer.\n", needs );
			return ConfigurationError;
		}
		traceSolver = TS::UMFPack;
	}

	/*
	 * AND A WARNING ABOUT THE THREAD COUNTS, WHICH IS THE ONE COMBINATION A USER
	 * CAN REACH BY ACCIDENT AND WHICH IS CATASTROPHIC RATHER THAN MERELY SLOW.
	 *
	 * MKL suppresses its own threading inside an active OpenMP parallel region,
	 * so under AssemblyMode::Threaded the element-local dgetrs and dgemm cost
	 * the same whatever MKL_NUM_THREADS says -- which is what makes PARDISO's
	 * threads spendable at all. But a team of ONE thread does not get that
	 * suppression: measured on the isolated kernels, OMP_NUM_THREADS=1 with
	 * MKL_NUM_THREADS=8 cost 12.4 s against 0.069 s serial at k = 3.
	 *
	 * This is a warning and not a refusal, because it is a run-time environment
	 * question rather than a fault in the file, and because a user who has
	 * genuinely set both deliberately should not be stopped. It is printed only
	 * when the combination is actually present, which is the standing rule this
	 * file learned from the MKL_THREADING_LAYER warning it used to carry.
	 */
	if ( assemblyMode == AM::Threaded )
	{
		char const *ompEnv = std::getenv( "OMP_NUM_THREADS" );
		char const *mklEnv = std::getenv( "MKL_NUM_THREADS" );
		int const ompCount = ompEnv ? std::atoi( ompEnv ) : 0;
		int const mklCount = mklEnv ? std::atoi( mklEnv ) : 0;
		if ( ompCount == 1 && mklCount > 1 )
			std::fprintf( stderr,
				"MEQ: warning -- AssemblyMode = \"threaded\" with OMP_NUM_THREADS=1\n"
				"     and MKL_NUM_THREADS=%d. A one-thread OpenMP team does not get\n"
				"     MKL's nested-region suppression, and the element-local dense\n"
				"     work then pays full MKL threading per call: measured 12.4 s\n"
				"     against 0.069 s at k = 3. Either raise OMP_NUM_THREADS or set\n"
				"     MKL_NUM_THREADS=1.\n", mklCount );
	}

	return nextPhase;
}

double meq::Run::Impl::followingTheta() const
{
	meq::DiscretisationConfig const &discretisation = config->getDiscretisation();
	if ( discretisation.tauFollowsReaction > 0.0 )
		return discretisation.tauFollowsReaction;
	meq::SourceConfig const &source = config->getSource();
	if ( discretisation.tauGiven || deviceGiven || heldInForce || source.type == meq::SourceType::Soloviev )
		return 0.0;
	return meq::DiscretisationConfig::defaultTauFollowsReaction;
}

namespace
{
	meq::Run::InverseBandResult readInverseBand( meq::StoredEquilibrium const &file,
	                                             meq::MirrorDecisions &decisions );
}

int meq::Run::Impl::setUp()
{
	// ---- set the run up ------------------------------------------------
	/// The exterior coupling of [boundary.exterior]. BORROWED by the solver, so
	/// it is declared out here and outlives every cycle -- and it is the SAME
	/// object at every cycle deliberately: Gamma is fixed while only Gamma_h
	/// climbs toward it, which is what makes the exterior coefficients
	/// comparable across a refinement.
	/// Negative inside Omega, the sign convention every piece of the extension
	/// machinery uses, with its gradient. Built once and shared: buildSubdomain()
	/// and meq::AdaptiveDomain on the adaptive path must be given the SAME
	/// function, or D_h differs between a one-shot run and cycle 0 of an
	/// adaptive one for no reason a user could see.
	/// Curved: D_h is a strict subset of the background mesh, cut by levelSet.
	/// True for [boundary.shape] AND for [boundary.exterior], which are two ways
	/// of describing a Gamma that is not the mesh boundary.
	curved = false;
	// The .nc a guess came from, kept for its whole iterate: an exact restart
	// on the mesh it was solved on starts from ( q, psi, psihat ) and not from
	// psi_h alone. Null for a .gf guess.
	// What the stored guess holds: [initialguess] Content for a .gf, the file's
	// own content attribute for a .nc.
	guessContent = config->getInitialGuess().content;

	/*
	 * REBUILT EVERY ADAPTIVE CYCLE, AND THE LAST ONE IS WHAT THE WRITE PHASE
	 * READS, so these are declared out here and must outlive the loop.
	 *
	 * The ordering inside the loop is the part that is easy to get wrong.
	 * AdaptiveDomain::refine() builds a NEW SubMesh -- element numbering does not
	 * survive a refinement and nothing there pretends it does -- so the transfer
	 * path, the solver and every finite element space built on the old one are
	 * dangling the moment it is called. They are therefore destroyed BEFORE
	 * refine(), and rebuilt after it.
	 * tests/convergence/AdaptiveRefinement.cpp scopes them for the same reason.
	 */
	/// Curved AND adaptive. See the branch below for why this is not the only
	/// construction of D_h.
	/// Curved, adaptive or not; rebuilt with the domain.
	/// Curved and NOT adaptive: the one-shot construction, kept as it was.
	/// Null on the fitted path, which is how everything downstream tells the two
	/// apart -- including whether the estimator has to exclude Gamma_h.
	gammaHMarker = nullptr;
	widened = 0;
	// The mesh actually solved on: D_h on the curved path, the background mesh
	// on the fitted one. Everything downstream uses it.
	solveMesh = nullptr;

	/*
	 * THE PREVIOUS CYCLE'S ANSWER, KEPT ALIVE ACROSS THE TEARDOWN.
	 *
	 * An adaptive cycle destroys its solver before refining -- it must, since
	 * the mesh moves under it -- so the converged potential dies with the space
	 * it lives on unless it is copied out first. These four are that copy, and
	 * they are four rather than one because a GridFunction is only meaningful
	 * beside its space, its collection and its mesh, all of which are about to
	 * be replaced.
	 *
	 * The collection is rebuilt BY NAME from the solver's own, rather than
	 * assumed: MEQ's volume spaces are on the closed Gauss-Lobatto basis, and a
	 * dof-for-dof copy into a Legendre space of the same degree would be a
	 * different function while looking like a successful copy.
	 */

	/// The guess actually handed to the next solver, on ITS space.
	/// setInitialGuess() borrows, so this has to outlive the solve.

	/// THE STATE THE SUPPORT LOOP CARRIES BETWEEN ITS SWEEPS, and out here for
	/// `carried`'s reason: setInitialGuess() BORROWS, so a guess declared inside
	/// the loop would leave the solver holding a dangling pointer the moment the
	/// loop returned. Nothing dereferences it afterwards today, which is exactly
	/// how this tree's SubMesh parent and MixedSystemForm alias defects stayed latent
	/// for months.

	/// The support's outer loop -- [solver] PlasmaSupportSweeps -- and what it
	/// did on the LAST cycle. Out here because the summary that reports them is
	/// outside the adaptive loop that runs them.
	///
	/// GATED ON A NORMALISATION, which Config has already refused a file for
	/// wanting without one; the guard is here so that the loop below reads its
	/// own precondition rather than relying on a check in another file.
	///
	/// AND NEVER ABOVE ZERO UNDER A MIRROR'S BOX, which Config refuses: the
	/// loop's settled test is the fill's component repeating, and the box has
	/// no component -- it would read settled at its second sweep whatever the
	/// labels did.
	supportSweeps =
		normalised ? config->getSolver().plasmaSupportSweeps : 0;

	/// The basin-finding pre-stage -- [solver] PicardSweeps -- and the state it
	/// reached. Outer-scoped for setInitialGuess()'s sake: it BORROWS, so the
	/// guess has to outlive the solve that reads it, which is sweepState's
	/// reason above.
	picardSweeps =
		normalised ? config->getSolver().picardSweeps : 0;

	/// AND THE SOLVER WHOSE SPACE `picardState` LIVES ON, kept alive beside it.
	/// mfem::GridFunction's copy constructor takes the FiniteElementSpace by
	/// POINTER, so a state copied out of a solver that then goes out of scope
	/// is a dangling space -- which surfaces as
	/// "Verification failed: GetLastOperation() == Mesh::REFINE" from inside
	/// MFEM, naming neither the state nor the solver. Assignment is Vector
	/// assignment and keeps this space, which is why one home serves every
	/// sweep: they all share the mesh and the degree.

	sweepsRun = 0;
	supportSettled = false;
	// The longest crawl among the solves that produced the answer -- the
	// first attempt's, or the retry's once it starts -- for the report and
	// the .nc. GradShafranovSolver::longestCrawl() says why it is reported.
	answerCrawl = 0;
	answerLinearTail = meq::LinearTail{};

	/*
	 * THE EDGE THE FIRST ATTEMPT STARTED FROM, so the retry can start there too.
	 *
	 * The support loop freezes the source's plasma edge at every sweep and
	 * leaves the last freeze in force -- deliberately, see the note at the end
	 * of that loop. A sweep that FAILED leaves its freeze in force as well, and
	 * the source is shared by every solver this driver builds, so the retry
	 * rung inherited whatever edge the failed attempt had reached: identically
	 * configured, it closed one machine or not depending on how the attempt
	 * before it had failed. MEASUREMENTS.md M-247. A second attempt is only a
	 * second attempt if it starts where the first did.
	 */
	firstFreezeTaken = false;
	firstFreezeAxis = 0.0;
	firstFreezeBoundary = 0.0;

	adapt = config->getAdaptivity();
	// MaxIterations counts SOLVES, not refinements: a run with MaxIterations = 1
	// is a plain single solve with an estimate printed, and MaxIterations = 10
	// refines at most nine times.
	maxCycles = adapt.enabled ? adapt.maxIterations : 1;

	try
	{
		background = buildMesh( config->getMesh() );
		openingMeshDigest.clear();

		/*
		 * A COIL OUTSIDE THE MESH CONTRIBUTES EXACTLY NOTHING, SILENTLY.
		 *
		 * F is assembled by quadrature over the elements, so a coil the mesh
		 * does not reach is never sampled: the run converges, writes its files,
		 * and describes a machine with that coil switched off. Nothing else in
		 * the output can show it -- the current appears in `coil_current`
		 * whether or not it did any work.
		 *
		 * A WARNING AND NOT A REFUSAL, because the configuration is not wrong
		 * in principle: a coil outside Omega can enter through the exterior
		 * coupling rather than through F (FB-7, docs/free_boundary.rst,
		 * *Conductors*). The driver does not wire that route, so the coil is
		 * inert, and saying so is the honest thing. The test is against the
		 * BACKGROUND box, which is the coarsest true statement on every path:
		 * on the curved path D_h is smaller still, so a coil this check passes
		 * may yet be only partly covered.
		 */
		if ( coils )
		{
			mfem::Vector low, high;
			background.GetBoundingBox( low, high );

			for ( std::size_t i = 0; i < coils->size(); ++i )
			{
				meq::Coil const &one = coils->coil( i );
				bool const overlaps = one.maxRadius() > low( 0 ) && one.minRadius() < high( 0 )
				                   && one.zMax() > low( 1 ) && one.zMin() < high( 1 );
				if ( !overlaps )
					std::fprintf( stderr,
						"MEQ: warning: coil %d spans R [%g, %g], z [%g, %g], which is\n"
						"     entirely outside the mesh box R [%g, %g], z [%g, %g]. Its\n"
						"     current enters F nowhere, so it contributes NOTHING to this\n"
						"     solve.\n",
						static_cast<int>( i ), one.minRadius(), one.maxRadius(),
						one.zMin(), one.zMax(),
						low( 0 ), high( 0 ), low( 1 ), high( 1 ) );
			}
		}

		// The curved path solves on D_h, a SUBSET of the background mesh; the
		// fitted path solves on the background mesh itself. Everything
		// downstream -- the solver, the sampler, the files -- follows this.
		meq::ShapeConfig const &shapeConfig = config->getBoundary().shape;
		meq::ExteriorConfig const &exteriorConfig = config->getBoundary().exterior;
		curved = shapeConfig.type != meq::ShapeType::None || exteriorConfig.given;

		if ( exteriorConfig.given )
		{
			/*
			 * FREE BOUNDARY, AND Gamma IS THE SEMICIRCLE RATHER THAN A FLUX
			 * SURFACE. Config has already refused this alongside
			 * [boundary.shape], so exactly one of the two branches runs.
			 *
			 * THE DOMAIN MUST REACH THE AXIS EXACTLY, and this is where that
			 * is checked rather than discovered. meq::ExteriorDtN is diagonal
			 * because the Gegenbauer separation holds on a semicircle CENTRED
			 * ON THE AXIS; a domain starting at R = 0.05 has a flat side that
			 * is an arbitrary vertical line, the modes do not span its
			 * exterior, and the run would converge at full order to a machine
			 * nobody described. That is FB-A's requirement arriving through
			 * the configuration layer.
			 *
			 * BOTH TESTS ARE AGAINST THE MESH AND NOT AGAINST [mesh] RMin ..
			 * ZMax, AND THAT IS THE WHOLE POINT OF THIS PARAGRAPH. Those keys
			 * describe a box the driver BUILDS; with [mesh] File they are
			 * absent and default to zero, so the axis test passed vacuously on
			 * a mesh nobody had looked at and the radius test compared Gamma
			 * against an R_max of 0 and refused every file outright, with a
			 * message about a box the run does not have. That combination --
			 * a gmsh half-disc with the conductors meshed to, plus the
			 * exterior coupling -- is exactly the one FB-6 needs, and it was
			 * the one path on which neither precondition was enforced.
			 * mfem::Mesh::GetBoundingBox is the coarsest true statement on
			 * every path and reproduces the box keys exactly where they apply.
			 */
			mfem::Vector meshLow, meshHigh;
			background.GetBoundingBox( meshLow, meshHigh );

			if ( meshLow( 0 ) != 0.0 )
				throw std::runtime_error(
					"[boundary.exterior] needs a mesh reaching R = 0 exactly, "
					"and this one starts at R = "
					+ std::to_string( meshLow( 0 ) ) + ": the exterior "
					"expansion is valid only on a semicircle centred on the "
					"axis, and a domain stopping short of R = 0 is not a "
					"slightly worse one -- the Gegenbauer modes do not span "
					"its exterior at all" );

			double const zLow = exteriorConfig.centreZ - exteriorConfig.radius;
			double const zHigh = exteriorConfig.centreZ + exteriorConfig.radius;
			if ( exteriorConfig.radius >= meshHigh( 0 )
			     || zLow <= meshLow( 1 ) || zHigh >= meshHigh( 1 ) )
				throw std::runtime_error(
					"[boundary.exterior] Radius puts Gamma outside or on the "
					"mesh, which spans R [0, "
					+ std::to_string( meshHigh( 0 ) ) + "], z ["
					+ std::to_string( meshLow( 1 ) ) + ", "
					+ std::to_string( meshHigh( 1 ) ) + "]; D_h is cut FROM "
					"that mesh, so Gamma must fit strictly inside it" );

			exterior = std::make_unique<meq::ExteriorDtN>(
				exteriorConfig.centreZ, exteriorConfig.radius,
				exteriorConfig.modes );
			// THE SEMICIRCLE IS NOT A meq::BoundaryShape AND CANNOT BE ONE.
			// That class refuses a surface reaching R <= 0, rightly, since a
			// closed plasma surface through the axis carries a non-integrable
			// 1/R. Gamma here is an ARTIFICIAL boundary whose flat side IS the
			// axis, and the axis half of it is ordinary fitted boundary that
			// SubMesh leaves with its inherited attribute -- so Gamma_h is the
			// arc alone and nothing is ever transferred across R = 0.
			// meq::AdaptiveDomain was relaxed for exactly this geometry.
			levelSet = meq::circleLevelSet( 0.0, exteriorConfig.centreZ,
			                                exteriorConfig.radius );
		}

		if ( shapeConfig.type != meq::ShapeType::None )
		{
			shape = std::make_unique<meq::BoundaryShape>(
				shapeConfig.type == meq::ShapeType::Miller
					? meq::BoundaryShape::miller( shapeConfig.majorRadius,
					                              shapeConfig.centreHeight,
					                              shapeConfig.minorRadius,
					                              shapeConfig.elongation,
					                              shapeConfig.triangularity,
					                              shapeConfig.squareness )
					: meq::BoundaryShape( shapeConfig.majorRadius,
					                      shapeConfig.centreHeight,
					                      shapeConfig.minorRadius,
					                      shapeConfig.elongation,
					                      shapeConfig.cosCoefficients,
					                      shapeConfig.sinCoefficients ) );
			levelSet = meq::shapeLevelSet( *shape );
		}

		if ( curved )
		{
			/*
			 * TWO CONSTRUCTIONS OF D_h, AND THE DIFFERENCE IS NOT COSMETIC.
			 *
			 * A one-shot curved run wants nothing but T_h, and buildSubdomain()
			 * gives it, with the two validations worded in terms of the TOML keys
			 * a user would have to change.
			 *
			 * An adaptive one needs the COMPANION mesh of GS-2 section 3.3 as
			 * well, and that is the whole content of the difference. Refine an
			 * element of T_h and its children are still inside Omega, so Gamma_h
			 * does not move: the gap to Gamma stays where it was while h_loc
			 * halves, and dist/h_loc DOUBLES every cycle -- measured at 0.98,
			 * 1.97, 3.94, 7.88 with the domain held fixed against 0.98, 1.02,
			 * 1.39, 1.36 with the companion update in place. The transfer is only
			 * optimal while that ratio is O(1), so without the companion mesh an
			 * adaptive curved run silently leaves the regime the method is
			 * analysed in. meq::AdaptiveDomain is that update.
			 *
			 * So the non-adaptive path is left exactly as it was rather than
			 * routed through AdaptiveDomain for tidiness:
			 * theDriverSolvesOnACurvedBoundary pins it against the library at
			 * 1.6e-16, and the two differ in the transfer path's search length --
			 * six h against twelve times the largest element, which is the right
			 * number on a graded mesh and a needlessly long one on a uniform.
			 */
			if ( adapt.enabled )
			{
				try
				{
					// Both of the driver's level sets are pure functions of the
					// point; see the marking in buildSubdomain().
					domain = std::make_unique<meq::AdaptiveDomain>( background, levelSet.value,
					                                                1, true );
					Digest opening;
					opening.add( meq::meshText( background ) );
					openingMeshDigest = opening.hex();
				}
				catch ( std::exception const &error )
				{
					throw std::runtime_error(
						std::string( curved && exterior ? "[boundary.exterior] "
						                                : "[boundary.shape] " )
						+ error.what()
						+ " -- either the [mesh] box is too coarse for the surface, "
						"or the surface is not strictly inside it" );
				}
			}
			else
			{
				subdomain = buildSubdomain( background, levelSet,
				                            backgroundCellSize( config->getMesh(),
				                                                background ) );
				solveMesh = subdomain.mesh.get();
				gammaHMarker = &subdomain.gammaHMarker;
				path = std::move( subdomain.path );
				widened = subdomain.widened;
			}
		}

		if ( !curved )
			solveMesh = &background;

		// A closure's tables have a corner at z = 0, and a mesh made elsewhere
		// need not have faces there: [mesh.generate]'s is checked as the file is
		// read.
		if ( config->getSource().anisotropy.isClosure() )
		{
			int straddling = 0;
			for ( int e = 0; e < solveMesh->GetNE(); ++e )
			{
				mfem::Array<int> vertices;
				solveMesh->GetElementVertices( e, vertices );
				double low = std::numeric_limits<double>::infinity(), high = -low, inner = low;
				for ( int v : vertices )
				{
					double const *const at = solveMesh->GetVertex( v );
					inner = std::min( inner, static_cast<double>( at[ 0 ] ) );
					low = std::min( low, static_cast<double>( at[ 1 ] ) );
					high = std::max( high, static_cast<double>( at[ 1 ] ) );
				}
				double const small = 1.0e-9*( high - low );
				straddling += low < -small && high > small && inner < config->getBoundary().limiter.radius ? 1 : 0;
			}
			if ( straddling > 0 )
				std::printf( "MEQ: warning: %d elements inside the outer label's radius lie across z = 0, where\n"
				             "     [source.anisotropy]'s closure has a corner: the order is lost there. Give a mesh\n"
				             "     with faces on z = 0, as [mesh.generate] Symmetric = true makes.\n", straddling );
		}

		// The guess objects are built once. The RAMP is a coefficient and so is
		// valid on every mesh; the GRID FUNCTION is not, and is applied on the
		// first cycle only -- see makeSolver below.
		switch ( config->getInitialGuess().type )
		{
			case meq::InitialGuessType::None:
				break;

			case meq::InitialGuessType::Ramp:
			{
				// psi = 0 in the INTERIOR, not on the boundary. See Config.hpp:
				// every GS-2 section 4.2-4.5 source vanishes at psi = 0, so a
				// homogeneous start is a fixed point of the iteration.
				double const amplitude = config->getInitialGuess().amplitude;
				double const zMin = config->getMesh().zMin;
				double const zMax = config->getMesh().zMax;
				ramp = std::make_unique<mfem::FunctionCoefficient>(
					[ amplitude, zMin, zMax ]( mfem::Vector const &x )
					{
						double const half = 0.5*( zMax + zMin );
						double const span = 0.5*( zMax - zMin );
						return span > 0.0 ? amplitude*( x( 1 ) - half )/span : 0.0;
					} );
				break;
			}

			case meq::InitialGuessType::Conductors:
			{
				/*
				 * THE CONDUCTORS' OWN VACUUM FIELD, FROM THIS FILE'S [[coils]].
				 *
				 * BUILDING A GOOD GUESS IS MEQ'S WORK, and every machine
				 * example in this tree instead hands the solver a .gf that
				 * mkexactguess.py reconstructed -- which is the solver asking
				 * the user to do its convergence work. The information that
				 * guess is made of is already in the file, so this computes it.
				 *
				 * meq::coilPsi() integrates one rectangle analytically by
				 * Carlson's elliptic integrals; the sum is Delta*-harmonic off
				 * the conductors at measured rate 2.00, so it is an exact
				 * solution of the vacuum problem rather than an approximation
				 * of one, and it carries the machine's scale and topology
				 * without any plasma information at all.
				 *
				 * A PLASMA COLUMN ON TOP WHEN ONE IS ASKED FOR. The
				 * conductors say nothing about the core, and the core is what
				 * selects the branch -- so CentreR, CentreZ, RadiusR and
				 * RadiusZ place an elliptical column carrying [source]
				 * PlasmaCurrent, and leaving CentreR out leaves the vacuum
				 * field alone.
				 */
				/*
				 * NULL UNDER `[conductors]`, AND THAT IS THE RIGHT GUESS
				 * RATHER THAN A GAP.
				 *
				 * The vacuum half of this guess IS psi_c -- the same sum of
				 * meq::coilPsi() over the same rectangles -- and under the
				 * split psi_c is subtracted out, so what Newton starts from
				 * has to be a guess at the REMAINDER. Adding the conductors
				 * here as well would hand it psi_c twice over: once as the
				 * field the solver subtracts and once inside the guess for
				 * what is left.
				 *
				 * So the elliptical plasma column below is the whole of the
				 * guess under the split, which is exactly the information the
				 * conductors could never supply anyway -- Config.hpp records
				 * that the vacuum field alone converges to the WRONG BRANCH on
				 * MAST-U, because it says nothing about the core. The split
				 * removes the half that was carrying the machine's scale and
				 * leaves the half that selects the branch.
				 *
				 * `coils.reset()` above is what makes this true; it is written
				 * here as well because a reader of this block would otherwise
				 * have to find that line to know the guess changed.
				 */
				meq::CoilSet const *set = coils.get();
				double const centreR = config->getInitialGuess().centreR;
				double const centreZ = config->getInitialGuess().centreZ;
				double const semiR = config->getInitialGuess().radiusR;
				double const semiZ = config->getInitialGuess().radiusZ;
				// THE PLASMA'S OWN CURRENT, spread over an ELLIPTICAL column
				// about the guessed axis. It is already in the file as
				// [source] PlasmaCurrent, so the guess costs the user ONE
				// geometric number and no flux: CentreZ defaults to 0 and the
				// semi-axes to half of CentreR, and M-124 measures the tuned
				// ellipse and the round default reaching the same psi_ax to
				// every printed digit.
				//
				// AND IT IS NOT FREE, AND THE CONDUCTORS ARE THE EXPENSIVE
				// HALF RATHER THAN THE COLUMN.
				//
				// meq::ellipsePsi() is 66 us a point and reads 0.18% of a
				// MAST-U run. The 23 meq::coilPsi() calls beside it read
				// **93.4%** at the default quadrature order, which is a
				// reference order and not a guess's: 1392 us a point, paid at
				// every nodal point of the potential space AND the trace
				// space. meq::guessCoilQuadratureOrder is the measurement
				// that fixes it, 28x cheaper at a thousandth of psi_ax.
				//
				// THE LESSON IS ABOUT THE ESTIMATE AND NOT THE NUMBER. This
				// comment said "about 6 s of MAST-U's 291 s" and that figure
				// was right about the term it timed and silent about the one
				// standing next to it in the same loop. Time the loop.
				double const plasmaCurrent = config->getSource().plasmaCurrent();
				ramp = std::make_unique<mfem::FunctionCoefficient>(
					[ set, centreR, centreZ, semiR, semiZ, plasmaCurrent ]
					( mfem::Vector const &x )
					{
						// CLAMPED AT THE AXIS, because the mesh REACHES R = 0
						// exactly -- FB-5 requires the half-disc to -- and a
						// node there lands at -1e-17 as often as +1e-17, which
						// meq::coilPsi() refuses outright. psi( 0, z ) is
						// documented as 0.0 bit exactly for both conductor
						// kinds, so clamping is the value rather than a repair
						// of one.
						double const radius = std::max( mfem::real_t( 0.0 ), x( 0 ) );
						double total = 0.0;
						if ( set )
							for ( meq::Coil const &c : set->coils() )
								total += meq::coilPsi(
									c, radius, x( 1 ),
									meq::guessCoilQuadratureOrder );
						// AND THE PLASMA, as an elliptical column carrying
						// all of I_p about the guessed axis.
						//
						// A FILAMENT IS WHAT THIS IS NOT, AND THE DIFFERENCE
						// IS THE WHOLE POINT. psi of a filament diverges
						// logarithmically AT the filament, so I_p on one at
						// the guessed axis is an unbounded spike exactly where
						// locateAxisPoint() has to look -- measured on MAST-U,
						// 6.667e-01 at 3 mm against a reference psi_axis of
						// 9.187e-02, and still climbing. A finite cross-section
						// stays bounded, and an ELLIPSE is the one to use
						// because a rectangle's four corners each carry a
						// logarithm in the second derivatives that nothing in
						// the equilibrium put there.
						if ( plasmaCurrent != 0.0 && centreR > 0.0 )
							total += meq::ellipsePsi( radius, x( 1 ), centreR,
							                          centreZ, semiR, semiZ,
							                          plasmaCurrent );
						return total;
					} );
				break;
			}
			case meq::InitialGuessType::Bump:
			{
				// A CORE, WHICH IS WHAT SELECTS THE BRANCH. See Config.hpp: a
				// free-boundary problem has more than one converged solution and
				// the guess is what says which of them is wanted. A ramp is
				// antisymmetric in z and describes no plasma; this is a
				// paraboloid, positive inside its ellipse and zero outside.
				meq::InitialGuessConfig const &g = config->getInitialGuess();
				double const amplitude = g.amplitude;
				double const centreR = g.centreR;
				double const centreZ = g.centreZ;
				double const radiusR = g.radiusR;
				double const radiusZ = g.radiusZ;
				ramp = std::make_unique<mfem::FunctionCoefficient>(
					[ amplitude, centreR, centreZ, radiusR, radiusZ ]
					( mfem::Vector const &x )
					{
						double const dr = ( x( 0 ) - centreR )/radiusR;
						double const dz = ( x( 1 ) - centreZ )/radiusZ;
						double const t = 1.0 - ( dr*dr + dz*dz );
						return t > 0.0 ? amplitude*t : 0.0;
					} );
				break;
			}
			case meq::InitialGuessType::GridFunction:
			{
				if ( config->getInitialGuess().fromNetCDF() )
				{
					// A .nc MEQ WROTE: its own mesh, read as written (see
					// StoredEquilibrium.hpp for why not refined or reoriented),
					// psi_h on it, and what that field is, from the file.
					storedGuess = std::make_unique<meq::StoredEquilibrium>(
						config->getInitialGuess().file );
					meq::StoredEquilibrium const &stored = *storedGuess;
					std::istringstream meshStream( stored.meshText() );
					guessMesh = std::make_unique<mfem::Mesh>( meshStream, 1, 0, false );
					std::stringstream fieldStream;
					fieldStream.precision( 17 );
					stored.potential().Save( fieldStream );
					guess = std::make_unique<mfem::GridFunction>( guessMesh.get(), fieldStream );
					guessContent = stored.holdsTotal() ? meq::GuessContent::Total
					                                   : meq::GuessContent::Remainder;
					std::printf( "MEQ: warm start from %s: %s on its own %d elements\n",
					             config->getInitialGuess().file.c_str(),
					             stored.content().c_str(), guessMesh->GetNE() );

					/*
					 * A RESTART RESUMES ON THE ADAPTED MESH
					 * (ADAPTIVE-SESSION-PLAN.md section 2.4, the user's
					 * decision): a file from the curved adaptive path carries
					 * the background its mesh was cut from, refined, and this
					 * run's domain is rebuilt from it, so the first cycle
					 * solves on the file's mesh and the restart below takes
					 * the whole iterate -- with no Newton step at the file's
					 * inputs. Only where the file's background refines this
					 * run's own opening one, which its digest says; any other
					 * file is a guess interpolated onto this run's opening
					 * mesh. The configuration's background stays
					 * the opening mesh an adapt starts from (openingDomain()).
					 */
					bool resumed = false;
					if ( domain && stored.hasBackground() )
					{
						if ( stored.openingMeshDigest() == openingMeshDigest )
						{
							resumed = true;
							std::istringstream backgroundStream( stored.backgroundMeshText() );
							mfem::Mesh const refined( backgroundStream, 1, 0, false );
							domain = std::make_unique<meq::AdaptiveDomain>( refined, levelSet.value,
							                                                1, true );
							std::printf( "     the domain is cut from its refined background, "
							             "%d elements, as the file's was\n",
							             domain->numComputational() );
						}
						else
							std::printf( "     its background refines another opening mesh than "
							             "this run's [mesh], so the guess is interpolated onto "
							             "this run's\n" );
					}

					// A RE-SOLVE (RunOptions::restartFrom) IS EXACT OR REFUSED:
					// under [adaptivity] that is the resumption above, and any
					// other file would be interpolated onto the opening mesh and
					// adapted again, not resolved on the mesh its state was
					// solved on.
					// AND IT SOLVES ONCE, ON THAT MESH, as a session's resolve
					// does (section 2.1: a resolve never remeshes): the loop
					// does not go on from the file's mesh, which would make
					// a re-solve of unchanged tables a refinement and not
					// the answer. A run given the file in its own
					// [initialguess] is a run, and its loop goes on to its
					// target. adapt() refines, from the opening mesh.
					if ( !restartFrom.empty() && resumed )
						remesh = false;
					if ( !restartFrom.empty() && adapt.enabled && !resumed )
						throw std::runtime_error(
							"a re-solve of a configuration with [adaptivity] is refused:\n"
							"     " + config->getInitialGuess().file + "\n"
							"     carries no refined background of this run's [mesh] to\n"
							"     resume on (only the curved adaptive path writes one), so its\n"
							"     mesh would be rebuilt and adapted again and the restart would\n"
							"     not be exact. Solve it once, or take [adaptivity] out and\n"
							"     name the mesh it reached." );
					if ( !conductorField && !stored.holdsTotal() )
						std::printf(
							"MEQ: WARNING: that file holds a REMAINDER, psi - psi_c, and\n"
							"     this run does not subtract its conductors, so the guess\n"
							"     starts one whole conductor field away from psi.\n" );

					/*
					 * AND psi_ax FROM THE SAME FILE, NOT FROM THE TOML. The
					 * bordered unknown starts where the stored field has its
					 * axis, so a restart from a converged answer starts at that
					 * answer rather than one Newton step away from it: [source]
					 * PsiAxis is the starting value for a run that has nothing
					 * better, and a file that solved this problem is better.
					 * Only where the file recorded one -- a normalised run's
					 * psi_axis -- and the run will use it: a box support seeds
					 * its labels from the starting state at its electrodes.
					 */
					if ( stored.hasPsiAxis() && config->getSource().isNormalised()
					     && !config->getSource().supportIsBox() )
					{
						std::printf( "     psi_ax starts at the file's %.12e Wb/rad, "
						             "not [source] PsiAxis = %.12e\n",
						             stored.psiAxis(), psiAxisGuess );
						psiAxisGuess = stored.psiAxis();
					}

					/*
					 * AND THE BORDER'S OTHER UNKNOWNS, BY THE ADAPTIVE LOOP'S
					 * RULE: what one cycle hands the next -- the located null,
					 * the free currents, and the I_p profile scale -- is what a
					 * restart takes from the file. Without them the whole
					 * iterate starts at the answer and the border does not,
					 * which costs the steps it was meant to save. Each only
					 * where this run has that unknown. The scale is a seed and
					 * not the shared source's, since a fresh solver overwrites
					 * the source's; see profileScaleSeed.
					 */
					if ( stored.hasXPoint() && config->getBoundary().xpoint.given )
					{
						xPointSeedR = stored.xPointR();
						xPointSeedZ = stored.xPointZ();
						std::printf( "     the X-point starts at the file's ( %.6f, %.6f )\n",
						             xPointSeedR, xPointSeedZ );
					}
					if ( stored.hasProfileScale() && normalised && !toroidalDriven
					     && config->getSource().plasmaCurrent() != 0.0 )
					{
						profileScaleSeed = stored.profileScale();
						std::printf( "     the I_p profile scale starts at the file's %.12e\n",
						             stored.profileScale() );
					}
					if ( !stored.gSquaredKnots().empty() && toroidalDriven )
					{
						// The file's g^2 at the file's knots; the loop reads it at
						// its own, which follow this mesh.
						try
						{
							auto field = std::make_shared<meq::ToroidalFieldSpline>(
								stored.gSquaredKnots() );
							field->setValues( stored.gSquaredValues() );
							toroidalField = field;
							std::printf( "     the q-driven loop's g^2 starts at the file's, "
							             "at its %zu knots\n", stored.gSquaredKnots().size() );
						}
						catch ( std::exception const &error )
						{
							std::printf( "     the file's g^2 is not usable (%s); the loop "
							             "opens at a constant g\n", error.what() );
						}
					}
					if ( !stored.inverseCurrents().empty() )
					{
						if ( stored.inverseCurrents().size() == inverseCurrents.size() )
						{
							inverseCurrents = stored.inverseCurrents();
							std::printf( "     the %zu free currents start at the file's\n",
							             inverseCurrents.size() );
						}
						else
							std::printf( "     the file has %zu free currents and this run "
							             "%zu; they start at this file's seeds\n",
							             stored.inverseCurrents().size(),
							             inverseCurrents.size() );
					}
				}
				else
				{
					guessMesh = std::make_unique<mfem::Mesh>(
						config->getInitialGuess().meshFile.c_str(), 1, 1 );
					std::ifstream stream( config->getInitialGuess().file );
					if ( !stream )
						throw std::runtime_error( "cannot read [initialguess] File \""
						                          + config->getInitialGuess().file + "\"" );
					guess = std::make_unique<mfem::GridFunction>( guessMesh.get(), stream );
				}

				/*
				 * A STORED TOTAL BECOMES THE REMAINDER HERE, ONCE, ON THE
				 * FILE'S OWN MESH.
				 *
				 * `[initialguess] Content = "total"` says the file holds psi
				 * and this run solves for psi_p, so psi_c comes off it. Doing
				 * it HERE rather than after the transfer is deliberate: the
				 * conversion is a property of the FILE, so it belongs beside
				 * the read, and both consumers below -- the exact restart on a
				 * matching mesh and meq::FieldTransfer on a different one --
				 * then see a guess that already means what they think it does.
				 * The transfer is linear, so subtracting before or after is
				 * the same arithmetic; being before is what makes it
				 * impossible to reach one of them and not the other.
				 *
				 * A NODAL SPACE IS WHAT MAKES THIS EXACT, and the guess is one
				 * by construction -- it is a potential written by a MEQ run,
				 * whose spaces are BasisType::GaussLobatto, so a coefficient
				 * IS the value at its node. On any other basis this would be
				 * an interpolation of psi_c rather than psi_c, which is still
				 * the right O( h^{k+1} ) correction for a GUESS but would want
				 * saying; a guess is not an answer and nothing downstream
				 * treats it as one.
				 *
				 * NOT REACHED WITHOUT A SPLIT: conductorField is null there,
				 * psi_c is identically zero, and the two spellings of Content
				 * describe the same file. Config.hpp says why that is accepted
				 * rather than refused.
				 */
				if ( conductorField
				     && guessContent == meq::GuessContent::Total )
				{
					mfem::FiniteElementSpace const &space = *guess->FESpace();
					mfem::Array<int> dofs;
					thread_local mfem::IsoparametricTransformation transformation;
					double worst = 0.0;

					for ( int e = 0; e < guessMesh->GetNE(); ++e )
					{
						space.GetElementDofs( e, dofs );
						mfem::IntegrationRule const &nodes
							= space.GetFE( e )->GetNodes();
						guessMesh->GetElementTransformation( e, &transformation );

						for ( int i = 0; i < dofs.Size(); ++i )
						{
							mfem::IntegrationPoint const &ip = nodes.IntPoint( i );
							transformation.SetIntPoint( &ip );

							mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
							mfem::Vector position( coordinates, 3 );
							transformation.Transform( ip, position );
							if ( position( 0 ) < 0.0 )
								continue;

							double const shift =
								conductorField->psi( position( 0 ), position( 1 ) );
							int const dof = dofs[ i ] >= 0 ? dofs[ i ]
							                               : -1 - dofs[ i ];
							( *guess )( dof ) -= shift;
							worst = std::max( worst, std::abs( shift ) );
						}
					}

					std::printf(
						"MEQ: [initialguess] Content = \"total\": psi_c taken off the\n"
						"     stored guess at every node of %s,\n"
						"     largest shift %.6e Wb/rad. The file holds psi and this\n"
						"     run solves for psi_p.\n",
						config->getInitialGuess().file.c_str(), worst );
					std::fflush( stdout );
				}
				break;
			}
		}
	}
	catch ( std::exception const &error )
	{
		std::fprintf( stderr, "MEQ: %s\n", error.what() );
		return ConfigurationError;
	}

	/*
	 * A FRESH SOLVER, FROM SCRATCH, AND BOTH CALLERS NEED IT TO BE.
	 *
	 * Every adaptive cycle solves on a different mesh, and GradShafranovSolver
	 * builds its three spaces in its constructor -- MixedSystemForm's hybridization
	 * takes what it finds when EnableHybridization() runs -- so a refined mesh
	 * needs a new solver rather than an Update(). That is what CLAUDE.md records
	 * the deleted Solution::Prolong() and Update() as having been for.
	 *
	 * And the reactive ladder needs it for a different reason: with
	 * MFEM_USE_EXCEPTIONS a failed solve throws from the middle of MFEM -- a NaN
	 * detected inside NewtonSolver::Mult, or deeper still from an element-local
	 * solve -- and leaves its objects as the throw found them. CLAUDE.md is
	 * explicit that a GradShafranovSolver must not be assumed reusable
	 * afterwards, so the retry builds another one.
	 */
	/*
	 * `bordered == false` IS THE PICARD PRE-STAGE'S SOLVER, and what it drops
	 * is every border that makes a functional of the solution an unknown:
	 * psi_ax, psi_bnd, the X-point and the plasma current. What it KEEPS is
	 * the exterior coupling, because that is the boundary condition rather
	 * than a constraint -- its Gegenbauer coefficients are unknowns of the
	 * same system and always were, FB-5 predating all four of the others.
	 *
	 * With the normalisation frozen by the caller, a meq::NormalisedSource is
	 * an ordinary meq::Source -- F( R, z, psi ), no unknowns in it -- so this
	 * is the unbordered semi-linear problem MEQ has solved since stage 4.
	 */
	/*
	 * THE TOTAL FLUX AT A POINT OF A STATE: the field's polynomial there, and
	 * psi_c evaluated EXACTLY there under a subtracting conductor model -- the
	 * remainder plus the conductors, which is how the label rows themselves
	 * read a point. False where the point is not in the mesh.
	 *
	 * ONE IMPLEMENTATION for every place the driver reads a label off a state
	 * before the solver has one of its own: the support loop's and the Picard
	 * pre-stage's edge estimate, and the starting psi_bnd a mirror's solver is
	 * seeded with. A copy per caller is how two of them come to disagree about
	 * whether psi_c is in the number. Mesh::FindPoints is
	 * O( elements ) per point and not reentrant, which is fine for the single
	 * points it is asked here, outside any parallel region.
	 */
	totalFluxAt = [ & ]( mfem::GridFunction const &field, double radius,
	                     double z, double &out ) -> bool
	{
		mfem::DenseMatrix point( 2, 1 );
		point( 0, 0 ) = radius;
		point( 1, 0 ) = z;
		mfem::Array<int> elements;
		mfem::Array<mfem::IntegrationPoint> local;
		if ( field.FESpace()->GetMesh()->FindPoints( point, elements, local ) < 1
		     || elements[ 0 ] < 0 )
			return false;
		// psi_c is exactly zero with nothing subtracted, so it is added
		// unconditionally. ConductorField::psi is even in R and answers on the
		// axis, so a point on R = 0 is not a refusal here.
		out = field.GetValue( elements[ 0 ], local[ 0 ] )
		      + ( conductorField ? conductorField->psi( radius, z ) : 0.0 );
		return true;
	};

	makeSolverBody = [ & ]( mfem::Mesh &mesh, bool firstCycle,
	                        bool bordered = true )
		-> std::unique_ptr<meq::GradShafranovSolver>
	{
		// SCOPE-BOUND, because this lambda returns from more than one place.
		struct BuildTimer
		{
			double &seconds;
			double &cpuSeconds;
			double t0;
			double c0;
			~BuildTimer()
			{
				seconds += std::chrono::duration<double>(
					std::chrono::steady_clock::now().time_since_epoch()
					).count() - t0;
				timespec now = {};
				if ( clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &now ) == 0 )
					cpuSeconds += static_cast<double>( now.tv_sec )
					              + 1.0e-9*static_cast<double>( now.tv_nsec )
					              - c0;
			}
		} const buildTimer{ buildSeconds, buildCpuSeconds,
			std::chrono::duration<double>(
				std::chrono::steady_clock::now().time_since_epoch() ).count(),
			cpuNow() };

		/*
		 * A RESOLVE'S FIRST SOLVER IS THE SPARE, WHERE THERE IS ONE: configured
		 * by this lambda for this run already, so only what changes is set --
		 * the source, rebound by replaceSource(), which resets what the last
		 * solve left (GradShafranovSolver::resetSolveHistory()), the support
		 * unfrozen as a fresh solver's is, and the seeds, below, as on a fresh
		 * solver. The fallback rungs, which build their own, never reach here
		 * with one.
		 */
		// A reused solver keeps its rules, so a resolve whose source moves
		// where the extension acts (and with it the rule) takes a fresh one.
		// Nor does a held plasma's take a scalar source's, nor give its own:
		// their forms differ.
		if ( reusable && firstCycle && bordered && sessionWarm
		     && ( reusable->pressureSource() != nullptr ) == ( heldInForce != nullptr )
		     && reusable->cutPlasmaEdge().enabled == cutRuleInForce()
		     && reusable->sourceQuadratureOrder()
		        == sourceOrderInForce().value_or( meq::GradShafranovSolver::defaultSourceQuadratureExtraOrder ) )
		{
			std::unique_ptr<meq::GradShafranovSolver> reused = std::move( reusable );
			if ( normalised )
				reused->replaceSource( *normalised, psiAxisGuess );
			else
				reused->replaceSource( *source );
			reused->setContentSystem( contentSystem );
			if ( contentSystem && contentUnknownsWarm.size() == contentSystem->size() )
				reused->setContentUnknowns( contentUnknownsWarm );
			// The new source's support, which a resolve may move past the
			// labels, under the gauge.
			layMidplaneGauge( *reused );
			reused->setPlasmaSupportFrozen( false );
			reused->setStallLimit( config->getSource().supportIsBox() ? sessionStallLimit : crawlWarning );
			if ( traceSolver == TS::Pardiso )
				reused->setTraceAnalysisRetained( true );
			if ( normalised && config->getSource().plasmaCurrent() != 0.0 && profileScaleSeed )
				reused->setPlasmaCurrentScaleInitial( *profileScaleSeed );
			seedFromSession( *reused );
			// The moment points the last solver laid last (makeSolverBody()'s
			// fresh solver takes them too).
			if ( cacheDonor )
				reused->adoptMomentPoints( *cacheDonor );
			return reused;
		}

		auto fresh = std::make_unique<meq::GradShafranovSolver>(
			mesh, config->getDiscretisation().polynomialDegree,
			config->getDiscretisation().tau );
		/*
		 * GIVE UP ON A BORDERED NEWTON THAT HAS STOPPED MOVING, WHERE A RUNG
		 * STANDS BEHIND IT. Eight steps in a row below 1/64 of the Newton step
		 * have moved the iterate less than an eighth of one step, and the retry
		 * rung reaches the same fixed point by another iteration. DIII-D
		 * shaped's cold start crawled 188 steps to the cap at 1e-3 before the
		 * rung converged in 15. runRetryRung() turns it off for itself, and a
		 * box support has no rung (M-277), so there it stays off: the library's
		 * own suite has bordered solves that crawl 69 steps and then converge.
		 * A resolve that would reject a crawling answer anyway asks for its own
		 * (SessionInput::stallLimit).
		 */
		if ( !config->getSource().supportIsBox() )
			fresh->setStallLimit( crawlWarning );
		else
			fresh->setStallLimit( sessionStallLimit );
		// Before any source, so before the forms can exist; a mesh reaching
		// R < 0 is refused here with the solver's own message.
		if ( config->getDiscretisation().tauScaling == meq::TauScalingType::Diffusion )
			fresh->setTauScaling( meq::GradShafranovSolver::TauScaling::Diffusion,
			                      config->getDiscretisation().tauFloorRadius );
		if ( followingTheta() > 0.0 )
			fresh->setTauFollowsReaction( followingTheta() );
		// [discretisation] CutRule and [discretisation.cut]: the exact cut
		// rule at the plasma edge, true by default beside a box support
		// (EDGE-NEWTON-PLAN.md CE-8) and refused elsewhere until CE-5, and
		// its parameters, so a value the rule cannot build is refused here,
		// by the solver.
		{
			meq::DiscretisationConfig const &discretisation = config->getDiscretisation();
			meq::CutPlasmaEdge cut = fresh->cutPlasmaEdge();
			cut.enabled = cutRuleInForce();
			cut.interfaceOrder = discretisation.cutInterfaceOrder;
			cut.volumeDegree = discretisation.cutVolumeDegree;
			cut.maximumDepth = discretisation.cutMaximumDepth;
			cut.interfaceTolerance = discretisation.cutInterfaceTolerance;
			cut.orderLadder = discretisation.cutOrderLadder;
			// The orders and R5's tolerance follow [accuracy] Target where
			// [discretisation.cut] does not give them (CutRule.hpp).
			cut.accuracyTarget = config->getAccuracy().target;
			// PROBE: MEQ_PROBE_DOUBLY_CUT_DAMPS, the diagnostic that rejects a
			// trial meeting a doubly cut element rather than stopping.
			if ( std::getenv( "MEQ_PROBE_DOUBLY_CUT_DAMPS" ) )
				cut.doublyCutStops = false;
			fresh->setCutPlasmaEdge( cut );
			fresh->setContentMomentRule( discretisation.contentMomentOrder, discretisation.contentMomentInterfaceOrder,
			                             discretisation.contentMomentQuadtree );
		}

		if ( gammaHMarker )
			fresh->setExtension( *path, *gammaHMarker );

		// The bordered Newton, or the plain one. psiAxisGuess is the TOML's
		// value on the first cycle and the previous cycle's answer afterwards;
		// see its declaration.
		if ( normalised && bordered )
			fresh->setSource( *normalised, psiAxisGuess );
		else
			fresh->setSource( *source );
		fresh->setContentSystem( contentSystem );
		if ( contentSystem && contentUnknownsWarm.size() == contentSystem->size() )
			fresh->setContentUnknowns( contentUnknownsWarm );
		// On every solver, the unbordered one included, which the library
		// then refuses: a Delta in Psi has no labels to read without the
		// bordered Newton.
		if ( anisotropy )
			fresh->setAnisotropy( *anisotropy );

		/*
		 * THE OTHER TWO BORDERS. Both are unknowns of the SAME bordered Newton
		 * psi_ax already lives in -- N + 2 borders against one factorisation --
		 * so the order they are set in does not matter and neither costs a
		 * second solve.
		 *
		 * ORDER AGAINST setSource() DOES MATTER, though, and it is why these sit
		 * here rather than beside setExtension() above: setBoundaryFluxPoint()
		 * makes psi_bnd an unknown of a NORMALISATION that has to exist first.
		 */
		meq::LimiterConfig const &limiterConfig = config->getBoundary().limiter;
		if ( !bordered )
			;                                  // see the note above makeSolver
		else if ( limiterConfig.surfaceAttribute > 0 )
			// THE CURVE. psi_bnd = max psi_h over the meshed limiter surface,
			// with the contact found rather than prescribed. Config refuses
			// this beside R/Z, so the two branches are exclusive here by
			// construction rather than by precedence.
			fresh->setLimiterSurface( limiterConfig.surfaceAttribute );
		else if ( limiterConfig.given )
			fresh->setBoundaryFluxPoint( limiterConfig.radius, limiterConfig.z );
		else if ( config->getBoundary().xpoint.given )
			/*
			 * XP-3: THE X-POINT IS TWO MORE UNKNOWNS OF THIS SAME BORDER, not a
			 * third pinning of psi_bnd. The two rows q_r = q_z = 0 join
			 * psi_bnd - psi_h( R_X, z_X ) = 0 and all three close on one
			 * factorisation per step -- and the two new columns are exactly
			 * zero, so they cost no backsolve. See setXPointBoundary().
			 *
			 * THE SEED IS THE CARRIED ONE AND NOT THE FILE'S, which is the
			 * difference between a value and an unknown; see its declaration.
			 * Config refuses this beside [boundary.limiter], so the branches are
			 * exclusive by construction rather than by precedence.
			 */
		{
			fresh->setXPointBoundary( xPointSeedR, xPointSeedZ );

			// `[solver] XPointMeritWeight` -- how heavily those two rows count
			// in the LINE SEARCH and in nothing else. Set beside the rows it
			// weights, and refused by Config without them.
			fresh->setBorderRegularisation(
				config->getSolver().borderRegularisation,
				config->getSolver().borderCollinearityRegularisation );
			fresh->setTopologyRetry( config->getSolver().topologyRetry );
			fresh->setUpDownSymmetry( config->getSolver().upDownSymmetry );
			fresh->setXPointMeritWeight( config->getSolver().xPointMeritWeight );
		}

		/*
		 * THE INNER LABEL AT A PRESCRIBED POINT, AxisConstraint::
		 * PrescribedPoint, the twin of the limiter point above: a mirror's
		 * psi_inner at [boundary.electrode], or a tokamak's axis pinned by
		 * [source.axis]. The setter refuses a point outside this mesh, which
		 * the caller turns into exit 1: the file named a point the mesh does
		 * not reach.
		 */
		meq::AxisPointConfig const &axisPoint = config->getSource().axisPoint;
		if ( bordered && axisPoint.given )
			fresh->setAxisFluxPoint( axisPoint.radius, axisPoint.z );

		/*
		 * `[discretisation] LabelReading = "post-processed"`: EVERY LABEL AT A
		 * POINT READ FROM psi*, by the solver's defect-correction passes --
		 * the located axis, and the prescribed points above. Only on the
		 * bordered solver: the Picard pre-stage's has no label, the
		 * normalisation being frozen there, and the solver refuses the passes
		 * without one. Config refuses the key without Normalised = true, and
		 * configure() under a Device, so on this solver a label exists.
		 */
		if ( normalised && bordered
		     && config->getDiscretisation().labelReading == meq::LabelReadingType::PostProcessed )
			fresh->setLabelReading( meq::GradShafranovSolver::LabelReading::PostProcessed );

		/*
		 * THE THIRD BORDER, AND THE FILE SPEAKS AMPERES WHERE THE SOLVER SPEAKS
		 * mu0 I_p. setPlasmaCurrent() takes mu0 I_p deliberately -- everything
		 * inside the solver already does, Ampere's law reads the flux integral
		 * as -mu0 I_p and the constraint is assembled as int F/R which IS
		 * mu0 I_p -- and a solver that took amperes would need a mu0 of its own,
		 * which could disagree with the source's and scale two terms of one
		 * equation differently.
		 *
		 * THE CONFIGURATION LAYER HAS NO SUCH PROBLEM AND SO TAKES THE UNIT A
		 * USER HAS. The file names exactly one mu0, under [source], and it is
		 * the same one [[coils]] uses for its Current -- SourceConfig
		 * ::permeability() exists for precisely that sharing. So the conversion
		 * happens here, once, against the only mu0 in the file.
		 */
		/*
		 * NOT ON A q-DRIVEN RUN, where PlasmaCurrent is the outer loop's scale
		 * pin instead: a border here would rescale p' and g g' together, so
		 * the loop would fit a g^2 the equilibrium does not have and a
		 * pressure would be solved that nobody gave (MEASUREMENTS.md
		 * M-356). See runToroidalLoop.
		 */
		if ( bordered && config->getSource().plasmaCurrent() != 0.0 && !toroidalDriven )
		{
			fresh->setPlasmaCurrent( config->getSource().permeability()
			                         *config->getSource().plasmaCurrent() );
			// AND WHERE ITS SCALE STARTS: see profileScaleSeed.
			if ( profileScaleSeed )
				fresh->setPlasmaCurrentScaleInitial( *profileScaleSeed );
		}

		/*
		 * `[source] ExcludeAttributes` -- THE REGION THAT CANNOT BE PLASMA.
		 *
		 * Set on the SOLVER and not on the source, because it is about the mesh:
		 * it names element attributes, and the source has no mesh. It is read
		 * once here and rebuilt from the mesh whenever the adjacency is, so an
		 * adaptive cycle keeps it.
		 *
		 * AN ATTRIBUTE THE MESH DOES NOT CARRY IS REFUSED RATHER THAN IGNORED.
		 * A silently-empty exclusion is the worst outcome available: the run
		 * converges, reports nothing unusual, and describes a machine with a
		 * current channel behind its own wall -- which is the failure this key
		 * exists to stop. A mesh and a file that disagree about an attribute is
		 * a fact about the PAIR, so the check belongs here and not in either.
		 */
		if ( !config->getSource().excludeAttributes.empty() )
		{
			mfem::Array< int > excluded;
			for ( int const attribute : config->getSource().excludeAttributes )
				excluded.Append( attribute );
			fresh->setPlasmaExclusion( excluded );

			if ( fresh->excludedElementCount() == 0 )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: [source] ExcludeAttributes names attributes no element of\n"
					"     this mesh carries, so nothing would be excluded and the\n"
					"     plasma would be free to form behind the wall this key is\n"
					"     meant to keep it out of. The mesh has attributes" );
				std::vector< int > present;
				for ( int e = 0; e < mesh.GetNE(); ++e )
				{
					int const attribute = mesh.GetAttribute( e );
					if ( std::find( present.begin(), present.end(), attribute )
					     == present.end() )
						present.push_back( attribute );
				}
				std::sort( present.begin(), present.end() );
				for ( std::size_t i = 0; i < present.size(); ++i )
					std::fprintf( stderr, "%s %d", i ? "," : "", present[ i ] );
				std::fprintf( stderr, ". Nothing has been written.\n" );
				throw RunExit{ ConfigurationError };
			}

			std::printf( "MEQ: %d of %d elements are excluded from the plasma by "
			             "attribute\n",
			             fresh->excludedElementCount(), mesh.GetNE() );
		}

		/*
		 * A MIRROR BOX'S ENDS, MESHED: the generator tagged the
		 * vacuum beyond them meq::beyondThroatAttribute, and the source's
		 * axial bound is those elements (setAxialBoundByElement() above). A
		 * mesh without the tag is not the one [mesh.generate] describes, and
		 * the box would have no axial end: refused.
		 */
		if ( meq::boxEndsMeshed( *config ) )
		{
			mfem::Array< int > beyond;
			beyond.Append( meq::beyondThroatAttribute );
			fresh->setPlasmaExclusion( beyond );
			if ( fresh->excludedElementCount() == 0 )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: the mesh carries no element of attribute %d, the vacuum beyond\n"
					"     the box's ends, so the box would have no axial end. It is a\n"
					"     build product of [mesh.generate]: remake it with meq-run.\n"
					"     Nothing has been written.\n", meq::beyondThroatAttribute );
				throw RunExit{ ConfigurationError };
			}
			std::printf( "MEQ: the box's ends are the mesh's, the planes |z| = AxialEdge: %d of %d elements "
			             "lie beyond them\n", fresh->excludedElementCount(), mesh.GetNE() );
		}


		// `[solver] LineSearchMerit` -- which quantity Armijo compares. Not what
		// is solved and not when it stops.
		fresh->setLineSearchMerit(
			config->getSolver().lineSearchMerit == meq::LineSearchMeritChoice::Field
			? meq::GradShafranovSolver::LineSearchMerit::Field
			: meq::GradShafranovSolver::LineSearchMerit::Augmented );

		if ( exterior )
			fresh->setExteriorCoupling( *exterior );

		/*
		 * IV-5: THE INVERSE PROBLEM, ON EVERY SOLVER THIS BUILDS -- the first
		 * attempt, the retry rung and each adaptive cycle -- so a retry is the
		 * same problem as the attempt it follows.
		 *
		 * THE COIL SET IS SHARED STATE AND IS PUT BACK FIRST. A solve moves the
		 * currents in the set the source carries, so a failed attempt leaves
		 * its last trial there; the retry starts from the currents the attempt
		 * STARTED from -- `inverseCurrents`, which only a converged cycle moves.
		 * The rule the plasma edge's first freeze already keeps: a second
		 * attempt is only a second attempt if it starts where the first did.
		 * The Picard prestage's unbordered solvers get the seeds too, and no
		 * inverse: they have no border to carry one.
		 */
		if ( !freeCircuits.empty() )
		{
			meq::setCircuitCurrents( *coils, freeCircuits, inverseCurrents );
			if ( normalised && bordered )
				meq::poseInverse( *fresh, coils, config->getCoils(),
				                  config->getInverse() );
		}

		/*
		 * psi_c, AND IT GOES ON EVERY FRESH SOLVER BECAUSE THE MESH CHECK IS
		 * PER MESH.
		 *
		 * setConductorField() refuses a mesh with a node or a vertex ON a
		 * filament -- a COINCIDENCE test and not a clearance one,
		 * docs/conductors.rst, *Filaments, and a filament on a mesh point* --
		 * so it has to be re-asked on each adaptive
		 * cycle's mesh rather than once at setup. It is the refinement that
		 * introduces new nodes, and a filament sitting exactly on one of them
		 * is not a thing the coarse mesh can rule out.
		 */
		if ( conductorField )
		{
			fresh->setConductorField( *conductorField );
			fresh->setInterpolatedConductorFlux(
				config->getConductors().interpolatedFlux );

			/*
			 * AND THE CACHE, IF A FILE WAS NAMED AND HAS ONE FOR THIS MESH.
			 *
			 * HERE, not after the solve: adopting later would have paid for
			 * the rebuild already. A file that is absent, stale or another
			 * machine's costs a rebuild and changes no number -- every refusal
			 * is reported and then ignored -- which is what lets a coupled
			 * caller name one unconditionally. See src/meq/ConductorStore.hpp.
			 */
			std::string const &cachePath
				= config->getConductors().cacheFile;
			if ( !cachePath.empty()
			     && std::filesystem::exists( cachePath ) )
			{
				try
				{
					std::optional< meq::ConductorCache > const cache
						= meq::readConductorCache( cachePath );
					std::string reason;
					if ( !cache )
						std::printf( "MEQ: [conductors] CacheFile = \"%s\" "
						             "holds no psi_c cache; building one\n",
						             cachePath.c_str() );
					else if ( fresh->adoptConductorCache( *cache, reason ) )
						std::printf( "MEQ: [conductors] psi_c read from %s\n",
						             cachePath.c_str() );
					else
						std::printf( "MEQ: [conductors] %s does not apply to "
						             "this run, so psi_c is rebuilt:\n"
						             "     %s\n",
						             cachePath.c_str(), reason.c_str() );
				}
				catch ( std::exception const &error )
				{
					// A CACHE MAY NEVER FAIL A RUN. The file is an
					// optimisation and a corrupt one is a rebuild, not an
					// exit -- but it is said out loud, because a run that
					// silently stopped using its cache is a performance
					// regression nobody can see.
					std::printf( "MEQ: [conductors] %s could not be read, so "
					             "psi_c is rebuilt:\n     %s\n",
					             cachePath.c_str(), error.what() );
				}
			}
		}

		fresh->setBoundaryData( zero );
		// THE KEYS ARE A REQUEST. A file written for a double build asks for
		// 1e-12, which a single build cannot get within seven orders of; the
		// solver stops at the residual's round-off floor instead
		// (GradShafranovSolver::newtonStoppedAtRoundOff()), so the request is
		// passed as written rather than floored here. M-217, M-306.
		fresh->setNewtonControl(
			config->getSolver().newtonRelativeTolerance,
			config->getSolver().newtonAbsoluteTolerance,
		                         config->getSolver().newtonMaxIterations );
		layMidplaneGauge( *fresh );

		// The two performance keys. Availability was checked once at startup,
		// before any mesh was built -- see checkSolverCapabilities() -- so
		// these cannot throw here, and a run that is going to be refused for
		// its build is refused before it does any work.
		fresh->setAssemblyMode( assemblyMode );
		// Absent, both are the q-driven solve's default (meq::
		// SafetyFactorEquilibrium::compensatedByDefault()): on in single where
		// the install has them.
		{
			bool const qDriven = toroidalDriven != nullptr;
			if ( config->getSolver().compensatedResidual.value_or(
				     qDriven && meq::SafetyFactorEquilibrium::compensatedByDefault(
				                    meq::GradShafranovSolver::compensatedResidualAvailable() ) ) )
				fresh->setCompensatedResidual( true );
			if ( config->getSolver().compensatedAssembly.value_or(
				     qDriven && meq::SafetyFactorEquilibrium::compensatedByDefault(
				                    meq::GradShafranovSolver::compensatedAssemblyAvailable() ) ) )
				fresh->setCompensatedAssembly( true );
		}

		// THE OTHER TWO BATCHED AXES. Separate keys, separate setters: they
		// have different preconditions, different measured host costs and --
		// for the trace one -- different bit-exactness, so a run that turns one
		// on can be told from a run that turned another on. Each falls back
		// silently inside MFEM and the summary reports which were taken.
		fresh->setLocalFactorMode( localFactorMode );
		fresh->setTraceAssemblyMode(
			config->getSolver().traceAssemblyMode == meq::TraceAssemblyModeType::Batched
				? meq::GradShafranovSolver::TraceAssemblyMode::Batched
				: meq::GradShafranovSolver::TraceAssemblyMode::Serial );
		fresh->setTraceSolver( traceSolver );
		fresh->setTraceSolverStatistics( wantTraceSolverStats );
		fresh->setTraceSolverReproducible( traceSolverReproducible.value_or(
			config->getSolver().traceSolverReproducible ) );
		fresh->setTraceSolverThreads( config->getSolver().traceSolverThreads );
		if ( traceRefinementCap )
			fresh->setTraceRefinementCap( *traceRefinementCap );
		if ( std::optional<int> const order = sourceOrderInForce() )
			fresh->setSourceQuadratureOrder( *order );

		// Whether the exact restart below started a box's labels at the
		// file's, so the rule that reads them off the starting state does not.
		bool labelsFromFile = false;
		if ( sessionWarm && firstCycle )
		{
			seedFromSession( *fresh );

			// psi_c AS THE LAST SOLVER HELD IT, on the same mesh: a rebuild
			// would change no number and cost the run's most expensive
			// setup step every resolve (M-170).
			if ( conductorField && cacheDonor )
			{
				std::string reason;
				fresh->adoptConductorCache( cacheDonor->conductorCacheSnapshot(), reason );
			}
			// The moment points the last solver laid last, at the state this
			// one starts from where it is warm from that solver's answer.
			if ( cacheDonor )
				fresh->adoptMomentPoints( *cacheDonor );
		}
		else if ( !firstCycle && previousPotential )
		{
			/*
			 * THE INTERPOLATING WARM START, AND THE REASON CYCLES AFTER THE FIRST
			 * DO NOT BEGIN COLD. It is the FULL-ORDER route of docs/running.rst,
			 * through meq::FieldTransfer -- which IS meq::PointLocator, MEQ's own,
			 * so it asks nothing of MFEM_USE_GSLIB -- and it is pinned by
			 * WarmStartConvergence.
			 *
			 * The previous cycle converged on a coarser mesh, so its answer is
			 * the best starting point available for this one: same equilibrium,
			 * one refinement apart. The fallback is the Dirichlet datum, which is
			 * what a cold start would have had at a node the old mesh does not
			 * cover -- on the curved path the computational domain GROWS as it
			 * refines, so there genuinely are such nodes.
			 */
			meq::FieldTransfer transfer( *previousMesh );
			carried = std::make_unique<mfem::GridFunction>(
				fresh->potential().FESpace() );
			if ( previousFlux )
			{
				// THE PATHS THE PREVIOUS CYCLE'S BOUNDARY DATA WAS TRANSFERRED
				// ALONG: the same family, level set and search on the same mesh,
				// so the band's value at a node is that extension's at it.
				previousPath = std::make_unique<mfem::VertexConePath>(
					*previousMesh, previousGammaH, levelSet.value,
					previousSearchLength, 16, 3, 32, 1e-13, 100, false, true );
				previousPath->SetLevelSetGradient( levelSet.gradient );
				transfer.setBandContinuation( previousFlux.get(), previousPath.get(), previousGammaH,
				                              levelSet.value );
			}
			int const missed = transfer.transfer( *previousPotential, zero, *carried );
			fresh->setInitialGuess( *carried );

			std::printf( "MEQ: warm start from the previous cycle: %d of %d nodes "
			             "interpolated, %d fell outside it\n",
			             transfer.queried() - missed, transfer.queried(), missed );
			std::vector<double> ratios = transfer.bandRatios();
			if ( !ratios.empty() )
			{
				std::sort( ratios.begin(), ratios.end() );
				std::printf( "     %zu in the band its Gamma_h left to Gamma, continued with its "
				             "flux: delta/h median %.3g, largest %.3g; %d of them from an end of "
				             "Gamma_h on fitted boundary\n",
				             ratios.size(), ratios[ ratios.size()/2 ], ratios.back(),
				             transfer.endContinued() );
			}
		}
		else if ( config->getInitialGuess().type == meq::InitialGuessType::Ramp
		          || config->getInitialGuess().type == meq::InitialGuessType::Bump
		          || config->getInitialGuess().type
		             == meq::InitialGuessType::Conductors )
		{
			fresh->setInitialGuess( *ramp );
		}
		else if ( config->getInitialGuess().type == meq::InitialGuessType::GridFunction
		          && firstCycle )
		{
			// TWO ROUTES, AND THE MESH DECIDES WHICH. Same mesh, same degree:
			// the EXACT restart, every coefficient. A different mesh: the
			// INTERPOLATING restart of docs/running.rst, through
			// meq::FieldTransfer -- MEQ's own point locator, which is why
			// neither route is gated on MFEM_USE_GSLIB. See the else below.
			//
			// It is a FIRST-CYCLE guess because cycles after the first have a
			// better one available: the previous cycle's converged answer,
			// interpolated onto the refined mesh, which is the branch at the top
			// of this lambda. A stored file is what the FIRST solve starts from,
			// and that coarse first solve is the one at risk -- it is what the
			// ladder below is for.
			// THE SAME MESH AT ANOTHER DEGREE is a different discretisation, so
			// it takes the interpolating route like another mesh: its
			// coefficients are not this run's.
			if ( guessMesh->GetNE() == mesh.GetNE()
			     && guess->FESpace()->GetMaxElementOrder()
			        == fresh->potential().FESpace()->GetMaxElementOrder() )
			{
				// The EXACT restart: same mesh, same degree, every coefficient.
				fresh->setInitialGuess( *guess );

				/*
				 * AND FROM A .nc, THE WHOLE ITERATE: ( q, psi, psihat ) as the
				 * run that wrote it held them, so the solve starts AT that
				 * answer instead of from psi_h with q re-derived and psihat
				 * projected -- which was a Newton step on every restart
				 * (MEASUREMENTS.md M-297, M-298).
				 *
				 * THREE CONDITIONS, EACH A WAY THE ITERATE WOULD BE ANOTHER
				 * PROBLEM'S. The mesh must print as the stored one does, since
				 * the trace is numbered by faces and an equal element count
				 * says nothing about that; the field must be the one this run
				 * solves for, psi_p under a split and psi without one, since
				 * only psi_h is converted between the two; and the exterior
				 * coupling must have as many modes. Failing any, the psi_h
				 * route above stands, and the reason is printed.
				 */
				if ( storedGuess && storedGuess->hasTrace() )
				{
					char const *refusal = nullptr;
					if ( storedGuess->holdsTotal() == static_cast<bool>( conductorField ) )
						refusal = storedGuess->holdsTotal()
						          ? "it holds psi and this run solves for psi - psi_c"
						          : "it holds psi - psi_c and this run solves for psi";
					else if ( meq::meshText( mesh ) != storedGuess->meshText() )
						refusal = "this run's mesh is not the mesh it was solved on";
					if ( !refusal )
					{
						try
						{
							mfem::Vector state;
							storedGuess->wholeState( state );
							fresh->setInitialState( state,
							                        storedGuess->exteriorCoefficients() );
							// THE SAME INPUTS: the state is this problem's answer,
							// and a start under the round-off gate takes no step.
							// Any difference, or a file without a fingerprint, is
							// a changed input, and its first step is taken
							// (MEASUREMENTS.md M-480).
							bool const unchanged = !storedGuess->inputFingerprint().empty()
							                       && storedGuess->inputFingerprint() == inputDigest;
							if ( unchanged )
								fresh->setInitialStateExact();
							std::printf( "     the inputs %s the ones the file's state answers\n",
							             unchanged ? "are" : "are not" );

							// AND psi_bnd AT THE FILE'S, ON THIS ROUTE ONLY. A
							// fresh solver starts it at zero on purpose: a start
							// NEAR the answer drifts or changes branch
							// (CLAUDE_FB.md, *The diverted machine's support*).
							// This is a start AT it, the whole iterate with it,
							// so the border row is satisfied rather than seeded
							// nearby, and the branch is the file's own. M-298
							// measures that it lands there.
							if ( storedGuess->hasPsiBoundary() )
								fresh->setBoundaryFluxInitial( storedGuess->psiBoundary() );

							// AND A BOX'S LABELS AND THE MIDPLANE GAUGE'S KNOTS AT
							// THE FILE'S, EXACTLY, as a session's resolve takes
							// them from its snapshot (seedFromSession()): border
							// unknowns of the same Newton, and re-read off the
							// state at their points they are the file's only to
							// round-off. psi_inner is the file's psi_axis.
							if ( normalised && config->getSource().supportIsBox()
							     && storedGuess->hasPsiAxis() && storedGuess->hasPsiBoundary() )
							{
								fresh->setAxisFluxInitial( storedGuess->psiAxis() );
								labelsFromFile = true;
							}
							fresh->setMidplaneGaugeCrossingsInitial(
								storedGuess->midplaneGaugeCrossings() );
							if ( contentSystem
							     && storedGuess->contentUnknowns().size() == contentSystem->size() )
								fresh->setContentUnknowns( storedGuess->contentUnknowns() );

							// AND THE BAND THE FILE'S STATE SERVED, with the
							// decisions it was solved at where this run has
							// none of its own: served again while the state is
							// the file's (fileBand), so the lines are the
							// file's to the bit.
							fileBand.reset();
							if ( unchanged && config->getSource().supportIsBox()
							     && storedGuess->hasInverseBand() )
							{
								meq::MirrorDecisions decided;
								fileBand = std::make_shared<meq::Run::InverseBandResult const>(
									readInverseBand( *storedGuess, decided ) );
								if ( !mirrorDecisions.complete() && decided.complete() )
								{
									decided.outputLines = std::move( mirrorDecisions.outputLines );
									mirrorDecisions = std::move( decided );
								}
							}

							// THE PROFILE SCALE IS THE FILE'S TOO, through
							// profileScaleSeed, set where the file was read. The
							// answer's iterate at another scale is not the
							// answer: on limited-tokamak, 9.1e-04 off, it is a
							// first field residual 185x the run's last, two
							// Newton steps and psi_ax moved by up to 5.6e-05
							// relative in single. M-305.

							// AND THE FIRST PLASMA FILL SEEDED AT THE FILE'S AXIS,
							// which this fresh solver has not located: its own
							// fallback is an argmax a coil's O-point can win, and
							// the first sweep's support is then not the answer's.
							// See setPlasmaAxisSeed().
							if ( storedGuess->hasAxisPoint() )
							{
								try
								{
									fresh->setPlasmaAxisSeed( storedGuess->axisPointR(),
									                          storedGuess->axisPointZ() );
								}
								catch ( std::runtime_error const & )
								{
									// Not reachable on this route -- the mesh prints
									// as the file's, so its axis is in it -- and if it
									// were, the fill's own fallback is what a restart
									// without the seed had.
								}
							}
							std::printf( "     the whole iterate ( q, psi, psihat ) from that "
							             "file: an exact restart\n" );
						}
						catch ( std::invalid_argument const &mismatch )
						{
							std::printf( "     psi_h alone from that file, not its whole "
							             "iterate: %s\n", mismatch.what() );
						}
					}
					else
						std::printf( "     psi_h alone from that file, not its whole "
						             "iterate: %s\n", refusal );
				}
			}
			else
			{
				// AND A DIFFERENT MESH IS NOT REFUSED. Restarting from a run at
				// another resolution is the ordinary way to use a stored answer,
				// so it interpolates: meq::FieldTransfer locates each node of
				// this mesh in the stored one and evaluates there. Nothing about
				// it needs MFEM_USE_GSLIB, which is what lets a build without
				// that option -- a single-precision one, for instance -- have a
				// warm start at all.
				meq::FieldTransfer transfer( *guessMesh );
				carried = std::make_unique<mfem::GridFunction>(
					fresh->potential().FESpace() );
				int const missed = transfer.transfer( *guess, zero, *carried );
				fresh->setInitialGuess( *carried );

				// AND THE RANGE OF BOTH FIELDS, BECAUSE A TRANSFER THAT LOSES
				// THE ANSWER LOOKS EXACTLY LIKE ONE THAT KEEPS IT IN THE LINE
				// ABOVE. "0 of 31704 nodes fell outside" is a statement about
				// the SEARCH; whether what was found is the stored field is a
				// different question, and psi_ax is read off the guess so a
				// wrong one poses the whole bordered solve at the wrong place.
				// M-221.
				std::printf( "MEQ: interpolating warm start from %s: %d elements "
				             "to this run's %d, %d of %d nodes fell outside the "
				             "stored mesh\n"
				             "     psi over the stored guess [ %.6e, %.6e ], "
				             "over the transferred one [ %.6e, %.6e ]\n",
				             config->getInitialGuess().fromNetCDF()
				                 ? config->getInitialGuess().file.c_str()
				                 : config->getInitialGuess().meshFile.c_str(),
				             guessMesh->GetNE(), mesh.GetNE(), missed,
				             transfer.queried(),
				             static_cast<double>( guess->Min() ),
				             static_cast<double>( guess->Max() ),
				             static_cast<double>( carried->Min() ),
				             static_cast<double>( carried->Max() ) );
			}
		}

		/*
		 * A MIRROR'S STARTING LABELS ARE READ OFF THE STATE IT STARTS FROM.
		 *
		 * psi_bnd starts every bordered solve at zero on a fresh solver. On a
		 * tokamak that is the right place: a limited machine started NEAR its
		 * answer drifts to the iteration cap, and a diverted one reaches a
		 * different equilibrium -- which is why setBoundaryFluxInitial() is not
		 * a key. On a mirror zero is the wrong side: the first span is then
		 * psi_ax - 0 > 0 where the answer's is negative, and the box sits
		 * around the axis instead of between the labels. MR-4b measured that as
		 * five Newton steps instead of three to the same answer -- a cost, but
		 * one paid for reading the label somewhere other than where the problem
		 * pins it.
		 *
		 * SO IT IS A FIXED RULE AND NOT A KEY: the outer label starts at the
		 * starting state's total flux at its own point, on the box path only.
		 * prepare() is what puts the guess -- whichever route supplied it, the
		 * previous adaptive cycle's included -- into potential(); it costs one
		 * assembly, and solve() repeats it. The Picard pre-stage, which sets
		 * its guess after this lambda returns, is refused beside the box.
		 *
		 * AND THE INNER LABEL, psi_inner, BY THE SAME RULE AT THE ELECTRODE.
		 * It is not a choice either: the electrode's position sets it, and it
		 * floats with the solve from the starting state's flux there. A free
		 * start only selects a branch -- from a file's
		 * PsiAxis = 0.2 the shipped mirror reached a second discrete root
		 * (M-277) -- so [source] PsiAxis is refused beside the box, and
		 * psiAxisGuess, which setSource() was handed above, is the placeholder
		 * this replaces. On an adaptive cycle it is the previous answer, and
		 * the state read here is that answer transferred.
		 */
		// A SESSION'S RESOLVE STARTS BOTH LABELS AT ITS WARM SNAPSHOT'S,
		// seedFromSession() above, and not at the state's flux re-read here.
		if ( bordered && normalised && config->getSource().supportIsBox()
		     && !( sessionWarm && firstCycle ) && !labelsFromFile )
		{
			fresh->prepare();
			meq::LimiterConfig const &outer = config->getBoundary().limiter;
			double seed = 0.0;
			if ( !totalFluxAt( fresh->potential(), outer.radius, outer.z, seed ) )
				throw std::runtime_error(
					"[boundary.limiter] R, Z -- the outer label -- is not inside the mesh" );
			fresh->setBoundaryFluxInitial( seed );

			double inner = 0.0;
			if ( !totalFluxAt( fresh->potential(), axisPoint.radius, axisPoint.z, inner ) )
				throw std::runtime_error(
					"[boundary.electrode] R, Z -- the inner label -- is not inside the mesh" );
			if ( inner == 0.0 || inner == seed )
				throw std::runtime_error(
					"the starting state's flux is the same at [boundary.electrode] and "
					"[boundary.limiter], so the starting span psi_inner - psi_bnd is "
					"zero and the normalised flux is undefined: the starting state has "
					"no field between the two labels. Check [conductors] and "
					"[initialguess]" );
			fresh->setAxisFluxInitial( inner );

			std::printf( "MEQ: psi_inner starts at %.6e, the starting state's flux at "
			             "the electrode ( %g, %g );\n"
			             "     psi_bnd starts at %.6e, the starting state's flux at "
			             "the outer label ( %g, %g )\n",
			             inner, axisPoint.radius, axisPoint.z,
			             seed, outer.radius, outer.z );
			std::fflush( stdout );

			/*
			 * AN INNER EXTENSION PAST THE AXIS UNDER A CROSSING GAUGE. psi = 0
			 * on R = 0, so no surface has Psi above the axis's, -psi_bnd/(
			 * psi_inner - psi_bnd), and a midplane crossing R_0( Psi ) exists
			 * only below it: a support reaching past it leaves the gauge's
			 * knots beyond the axis with no crossing, and the solve cannot
			 * start. The gauge spans the extension's reach (extensionReach()),
			 * which the support never passes. Refused by name on the starting
			 * state's labels; under the
			 * fixed radius the run goes on and the write phase warns
			 * (SMOOTH-LABEL-EXTENSION-PLAN.md section 3, Where the inner
			 * extension ends).
			 */
			if ( extensionActs() && config->getSource().type == meq::SourceType::Rotating
			     && config->getSource().getRotating().gauge != meq::RotatingGaugeType::FixedRadius )
			{
				double const axisPsi = -seed/( inner - seed );
				double const reach = extensionReach().second;
				if ( !( reach < axisPsi ) )
					throw meq::ConfigError( argument, "source.extension", "continues the profiles past the "
						"inner label to Psi = " + std::to_string( reach ) + ", past the "
						"axis's Psi = " + std::to_string( axisPsi ) + " on the starting state (psi = 0 on R = 0), "
						"and the midplane gauge's crossing R_0( Psi ) exists only below the axis's. An inner width "
						"below " + std::to_string( axisPsi - 1.0 ) + " (InnerWidthFraction times the vacuum's "
						"room) ends a profile falling inward before it; a profile flat at the inner label ends at "
						"exactly that width" );
			}
		}

		return fresh;
	};

	setupSeconds = elapsedSince( started );
	setupCpuSeconds = cpuNow() - startedCpu;

	// AND NOW THE DEVICE, with setup done -- see where `device` is declared.
	// Its construction is a driver's start-up (a CUDA context) and was never
	// in any phase, so the clocks are moved past it rather than charging it
	// to the solve.
	if ( deviceWanted )
	{
		auto const deviceStarted = std::chrono::steady_clock::now();
		double const deviceStartedCpu = cpuNow();
		device = std::make_unique<mfem::Device>( deviceName.c_str() );
		device->Print();
		started += std::chrono::steady_clock::now() - deviceStarted;
		startedCpu += cpuNow() - deviceStartedCpu;
	}

	return nextPhase;
}


/*
 * ETA ON A SOLVED STATE, AS A CYCLE OF THE ADAPTIVE LOOP READS IT, and as an
 * adapt reads the state a session holds before deciding whether to move the
 * mesh (Run::adapt()): one function, so the two cannot read different
 * estimates of one state.
 */
meq::Run::Impl::StateEstimate meq::Run::Impl::estimateState( meq::GradShafranovSolver &solved )
{
	solved.postProcess();
	double const estimateStart = elapsedSince( started );
	double const estimateStartCpu = cpuNow();
	meq::ResidualEstimator estimator( solved, *source );

	/*
	 * ON THE EXTENSION PATH eta_5 HAS TO LEAVE Gamma_h OUT, AND THE DRIVER
	 * SAYS SO RATHER THAN LEAVING THE USER TO FIND OUT.
	 *
	 * On such a face psihat_h is not the condition that was imposed: phi_h
	 * is, and the trace dofs there are pinned to zero because nothing
	 * references them. So eta_5 compares the potential against zero and the
	 * difference is O( dist( Gamma_h, Gamma ) ) = O( h ), not O( h^(k+2) ).
	 * Unmitigated that gives eta = 4.09e-1 where eta_1 = 2.12e-3, converging at
	 * about 0.5 -- the loop would run, produce plausible pictures and refine
	 * the WRONG ELEMENTS, which is the quietest possible way for this to fail.
	 *
	 * THAT WAS AN OMISSION AND IT IS NOW A REPAIR, so the paragraph above is
	 * history rather than current behaviour. eta_5 is rebuilt on the datum
	 * actually imposed -- GradShafranovSolver::transferredDatum(), which is
	 * mfem::TransferredDatumCoefficient -- so those faces are IN, compared
	 * against phi_h instead of against a zero standing in for it. Measured on
	 * the extension benchmark at k = 2, eta_5 drops from 4.07e-1 to 9.6e-5 on
	 * the coarsest mesh and converges at 2.78 rather than 0.40, and eta keeps
	 * its rate. theTransferredDatumRestoresEtaFive has the table.
	 *
	 * IT IS REBUILT EVERY CYCLE ON PURPOSE. The datum is a lifting of the
	 * SOLVED FLUX along the transfer paths, so it goes stale the moment the
	 * solver is solved again -- and in this loop it is, on a new mesh with a
	 * new path family. Hoisting it out of the loop would compare psi* against
	 * the previous cycle's boundary condition, which is exactly the class of
	 * quiet error this whole block is about.
	 */
	std::unique_ptr<mfem::Coefficient> datum;
	if ( gammaHMarker )
	{
		/*
		 * THE DATUM ON THE TRUE GAMMA, AND ON THE COUPLED PATH IT IS NOT
		 * ZERO. transferredDatum()'s default `g` is the zero function, which
		 * is right for every fixed-boundary case in this tree -- Gamma
		 * carries psi = 0 there -- and WRONG the moment [boundary.exterior]
		 * is present, where Gamma carries the Gegenbauer trace
		 * `sum a_n C_n` that setExteriorDatum() deposits as a load.
		 *
		 * LEFT AT ZERO, eta_5 COMPARES psi* AGAINST A CONDITION NOBODY
		 * IMPOSED, and the term does not merely become inaccurate -- it
		 * DIVERGES. eta_5^2 carries an h_e^-1 weight, so an O(1) per-face
		 * mismatch contributes one copy of its square per face and eta_5
		 * grows as sqrt( faces ): measured under near-uniform refinement,
		 * 2.864e-01, 4.262e-01, 6.151e-01, 8.787e-01 over 71, 142, 282, 570
		 * faces, a ratio settling on 1.429 against sqrt( 2 ) = 1.414. Passing
		 * the datum takes eta_5 from 2.864e-01 to 1.554e-04 -- a factor of
		 * 1844 -- and eta from RISING ( 3.100e-01 -> 5.519e-01 ) to falling
		 * ( 1.186e-01 -> 7.530e-02 ) over the same three cycles.
		 *
		 * AND IT WAS CORRUPTING THE MARKING, NOT ONLY THE NUMBER. The loop
		 * spent its budget crowding Gamma_h against an indicator measuring
		 * nothing: 33 and 68 elements marked against 13 and 29 once repaired.
		 * That is the "refines the wrong elements" failure Estimator.hpp
		 * warns about, in production.
		 *
		 * Rebuilt every cycle for the reason above: `a` moves with the
		 * Newton, so a hoisted lambda would carry the previous cycle's trace.
		 *
		 * AND UNDER [conductors] THE DATUM IS THE REMAINDER'S, `sum a_n C_n
		 * - psi_c`, BECAUSE THAT IS WHAT THE LOAD CARRIES. The modal sum is
		 * the PHYSICAL flux on Gamma, and prepare() transfers it less psi_c
		 * since the solved field is psi_p (CS-3's Dirichlet half). Left
		 * physical, eta_5 compares psi*_p against a trace the solve never
		 * imposed, off by psi_c on Gamma, and it is the divergence above
		 * again: on examples/mirror-rotating.toml with three adaptive
		 * cycles, eta_5 read 2.68, 3.58, 4.49 against eta_1's 1.48e-02, so
		 * eta ROSE, the marking chased eta_5's faces, and eta_1 to eta_4
		 * did not move in the fifth digit. Shifted, eta_5 is 2.0e-05.
		 * RotatingMirrorAdaptive is the regression, MEASUREMENTS.md
		 * M-279. conductorPsi() is EXACTLY ZERO without a split, so every
		 * other run builds the datum it always built.
		 */
		if ( exterior )
		{
			meq::ExteriorDtN const *dtn = exterior.get();
			std::vector<double> const *a = &solved.exteriorCoefficients();
			meq::GradShafranovSolver const *state = &solved;
			datum = solved.transferredDatum(
				[ dtn, a, state ]( mfem::Vector const &x )
			{
				double total = 0.0;
				for ( std::size_t m = 0; m < a->size(); ++m )
					total += ( *a )[ m ]*dtn->basis(
						meq::ExteriorDtN::firstMode() + static_cast<int>( m ),
						x( 0 ), x( 1 ) );
				return total - state->conductorPsi( x( 0 ), x( 1 ) );
			} );
		}
		else
		{
			datum = solved.transferredDatum();
		}
		estimator.setTransferredBoundary( *gammaHMarker, datum.get() );
	}
	if ( exterior )
		estimator.setExteriorCoupling( exterior.get() );

	StateEstimate out;
	out.local = estimator.GetLocalErrors();
	out.eta = estimator.GetTotalError();
	out.label = estimator.labelIndicator();
	out.labelEstimate = estimator.labelEstimate();
	out.fieldNorm = estimator.fieldNorm();
	labelDeviceCut += estimator.deviceCutElements();
	labelHostCut += estimator.hostCutElements();
	{
		mfem::Vector const &field = estimator.localFieldSquares();
		std::vector<double> const fraction =
			solved.elementMaterials( meq::buildMaterialTable( config->getCoils() ) ).plasmaFraction;
		// Each element's ratio on its own (threaded), then summed in element
		// order, so the bits do not change with the thread count.
		int const elements = out.local.Size();
		std::vector<double> ratio( static_cast<std::size_t>( elements ), -1.0 );
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elements; ++e )
			if ( fraction[ static_cast<std::size_t>( e ) ] >= 1.0 && out.label( e ) == 0.0 && field( e ) > 0.0 )
				ratio[ static_cast<std::size_t>( e ) ] = out.local( e )*out.local( e )/field( e );
		double sum = 0.0;
		long count = 0;
		for ( double const r : ratio )
			if ( r >= 0.0 )
			{
				sum += r;
				++count;
			}
		out.interior = count > 0 ? std::sqrt( sum/static_cast<double>( count ) )
		             : out.fieldNorm > 0.0 ? out.eta/out.fieldNorm : std::numeric_limits<double>::infinity();
	}
	if ( exterior )
	{
		out.boundary = estimator.localSquares( meq::ResidualEstimator::Term::Transmission );
		for ( int e = 0; e < out.boundary.Size(); ++e )
			out.boundary( e ) = std::sqrt( out.boundary( e ) );
	}
	estimateSeconds += elapsedSince( started ) - estimateStart;
	estimateCpuSeconds += cpuNow() - estimateStartCpu;
	estimateCalls += 1.0;
	return out;
}


/*
 * A SOLVED ANSWER COPIED OUT ONTO ITS OWN MESH, the warm start of the next
 * solve on another mesh: the adaptive loop's next cycle, and an adapt's
 * first cycle on the opening mesh (Run::adapt()). A deep copy, since the
 * mesh it was solved on may be refined in place or released.
 *
 * Reset in dependency order. previousSpace holds raw pointers to the mesh
 * and the collection, so replacing either first would leave it pointing at
 * freed memory even though nothing reads it in between.
 */
void meq::Run::Impl::keepPreviousAnswer( meq::GradShafranovSolver const &solved, mfem::Mesh const &mesh,
                                         bool withFlux, double searchLength, int gammaH )
{
	previousPath.reset();
	previousFlux.reset();
	previousFluxSpace.reset();
	previousPotential.reset();
	previousSpace.reset();
	previousMesh.reset();
	previousCollection.reset( mfem::FiniteElementCollection::New(
		solved.potential().FESpace()->FEColl()->Name() ) );
	previousMesh = std::make_unique<mfem::Mesh>( mesh );
	previousSpace = std::make_unique<mfem::FiniteElementSpace>(
		previousMesh.get(), previousCollection.get() );
	previousPotential = std::make_unique<mfem::GridFunction>( previousSpace.get() );
	*previousPotential = solved.potential();
	// q_h too, on the curved path, where the refined mesh has nodes in the
	// band this one leaves to Gamma: the warm start continues psi across
	// it with the flux, as the extension carries the datum.
	if ( withFlux )
	{
		mfem::GridFunction const &flux = solved.flux();
		previousFluxCollection.reset( mfem::FiniteElementCollection::New(
			flux.FESpace()->FEColl()->Name() ) );
		previousFluxSpace = std::make_unique<mfem::FiniteElementSpace>(
			previousMesh.get(), previousFluxCollection.get(), flux.FESpace()->GetVDim(),
			flux.FESpace()->GetOrdering() );
		previousFlux = std::make_unique<mfem::GridFunction>( previousFluxSpace.get() );
		*previousFlux = flux;
		previousSearchLength = searchLength;
		previousGammaH = gammaH;
	}
}

int meq::Run::Impl::solve()
{
	// ---- solve, and refine if that is what was asked for ----------------

	// One VTK frame per adaptive cycle, so the refinement can be watched rather
	// than inferred from the table of element counts at the end. Only for an
	// adaptive run: without the loop there is one state and "<stem>" already
	// holds it. See Output.hpp for why this is a separate collection from the
	// answer, and why its frames are not bent onto Gamma.
	//
	// The frames carry psi* at degree k+1, exactly as "<stem>" does, because
	// which FIELD is drawn and which GEOMETRY it is drawn on are separate
	// questions. The geometry stays as solved -- Gamma_h, faceted, unbent --
	// since bending mid-loop would hand the next refinement a domain the
	// estimator never saw. The field is the better one either way, and a series
	// whose last frame disagreed with the answer for no stated reason would be
	// a small trap of its own.
	//
	// THE RUN'S OWN LOOP'S, the first solve's: a resolve solves once and an
	// adapt's cycles are a session's, whose frames the run does not keep.
	if ( adapt.enabled && wantVtk && remesh && !adaptWarm )
		series = std::make_unique<meq::VtuSeries>(
			config->getOutput().directory + "/" + config->getOutput().prefix,
			config->getDiscretisation().polynomialDegree + 1 );

	/*
	 * THE MAGNETIC AXIS OF A SOLVED EQUILIBRIUM, as the post-solve report asks
	 * for it -- and as the retry ladder asks for it too, which is why this is
	 * one lambda: a run that converges with NO interior extremum is an observed
	 * failure for a diverted case (see the ladder), and the question the ladder
	 * asks must be exactly the one the report answers, or the two could
	 * disagree about whether a run has an axis.
	 *
	 * NOT ASKED OF A PRESCRIBED POINT, WHICH IS A LABEL AND NOT AN AXIS, and
	 * so std::nullopt: whether to ask is part of the question, and is decided
	 * here for both callers. checkAxis() asks whether psi_ax is the flux at a
	 * magnetic axis, and under AxisConstraint::PrescribedPoint it is by
	 * definition the flux at the point the file named. On a mirror there is no
	 * axis at all: with a negative span the search looks for a minimum, finds
	 * none on a vacuum-dominated field and warns of a wall-hugging annulus; a
	 * spurious one would trip the report's refusal with a message -- "psi_ax
	 * is the largest NODAL value" -- that is false of this constraint; and the
	 * ladder would retry a converged answer for lacking something the problem
	 * never asked for. theShippedMirrorSolvesThroughTheDriver is what fails if
	 * a prescribed point is asked.
	 */
	auto checkSolvedAxis = [ & ]( meq::GradShafranovSolver const &solved )
		-> std::optional<meq::AxisAgreement>
	{
		if ( solved.axisConstraint()
		     == meq::GradShafranovSolver::AxisConstraint::PrescribedPoint )
			return std::nullopt;

		// THE FIELD THE SOLVE'S AXIS IS A ROOT OF -- q~_h under
		// setContinuousAxis() -- so the check and the constraint read one
		// point. It shares flux()'s space, so the q_c table below is the same
		// table.
		std::unique_ptr<mfem::GridFunction> const axisFlux =
			solved.continuousAxis() ? solved.continuousAxisFlux() : nullptr;
		meq::CriticalPointFinder finder = axisFlux ? meq::CriticalPointFinder( solved, *axisFlux )
		                                           : meq::CriticalPointFinder( solved );

		// AND THE SOLVER'S q_c TABLE, which it has already built or
		// read from a file. Without this the driver's own finder
		// rebuilds `grad psi_c` at every flux node -- the single most
		// expensive thing in a subtracted-rectangle run -- to answer a
		// question the comment above calls cheap.
		{
			meq::ConductorCache const held
				= solved.conductorCacheSnapshot();
			if ( held.hasCriticalPointTable() )
				finder.adoptNodalConductors(
					meq::criticalTableFromCache( held ) );
		}

		// A PLASMA HAS NO MAGNETIC AXIS INSIDE A CONDUCTOR, and on a
		// machine whose coils are meshed inside Omega one of them can
		// carry a higher psi than the plasma does -- measured on the
		// diverted machine of examples/diverted-tokamak.toml, whose
		// P1L runs at +1.37e+05 A against an I_p of 2.0e+05 A and whose
		// O-point reads a normalised flux of 1.5564. The solver's own axis constraint
		// already drops those candidates; this is the same exclusion for
		// the DIAGNOSTIC, without which every run of such a machine
		// warns that it found a higher O-point than the one it followed,
		// correctly and uselessly.
		if ( conductorGeometry )
			finder.setExcluded(
				[ conductorGeometry = conductorGeometry ]( double radius, double z )
				{
					return conductorGeometry->indexContaining( radius, z ) >= 0;
				} );
		return finder.checkAxis( solved.psiAxis(), solved.psiBoundary() );
	};

	/*
	 * AN ELEMENT BOTH OF A BOX'S LABELS CUT, OR ONE LABEL CUTS INTO MORE THAN
	 * ONE ARC, IS REJECTED FOR REFINEMENT (EDGE-NEWTON-PLAN.md section 1.9,
	 * assumption 1, meq::RefusedCutElementsError): under [adaptivity] the
	 * named elements are refined and the cycle is solved again from its own
	 * initial state -- the cold start on the first, the previous cycle's
	 * answer after -- on the refined mesh. The rounds a cycle may take are
	 * the cut rule's own depth, CutRuleOptions::defaults().maximumDepth: an
	 * element halved that often is the rule's round-off floor.
	 */
	int refusedCutRounds = 0;
	int const refusedCutRoundLimit = meq::CutRuleOptions< mfem::real_t >::defaults().maximumDepth;

	for ( int cycle = 0; cycle < maxCycles; ++cycle )
	{
		// The curved adaptive path rebuilds D_h's dependants every cycle. The
		// other two set these once, in the setup block above. A RESOLVE KEEPS
		// THE PATHS IT FOUND: its mesh is the one they were built on, and the
		// held solver and the spare are built on them, so a rebuild would
		// leave both pointing at freed paths.
		if ( domain && ( remesh || !path ) )
		{
			solveMesh = &domain->computational();
			// TWELVE times the LARGEST element, not the mesh parameter. On a
			// graded mesh the coarse part needs the long search and the fine part
			// is not harmed by being given one; ExtensionConvergence.cpp uses six
			// h on a uniform mesh, where the two are the same number.
			pathSearchLength = 12.0*domain->largestElement();
			path = std::make_unique<mfem::VertexConePath>(
				domain->computational(), domain->gammaHAttribute(), levelSet.value,
				pathSearchLength, 16, 3, 32, 1e-13, 100, false, true );
			path->SetLevelSetGradient( levelSet.gradient );
			widened = path->NumWidened();
			gammaHMarker = &domain->gammaHMarker();
		}

		/*
		 * THE NON-LINEAR PATH THE DRIVER SHIPS: Newton, and on OBSERVED failure
		 * Anderson-Picard into Newton. A REACTIVE ladder, never a predictive one,
		 * and the distinction is load bearing.
		 *
		 * Nothing may be inferred from F about which solver to run, because
		 * nothing can be. The ratio max|dF/dpsi| / lambda_1 is computable from the
		 * black-box interface, dFdPsi being mandatory -- but the GS-2 pressure
		 * pedestal converges at a ratio of 7 where the current hole fails at 26,
		 * which is two points and not a threshold, and the ratio needs the range
		 * of psi, which is not known before solving. A detector calibrated on that
		 * would be fitting noise. Failure is therefore OBSERVED, which needs
		 * nothing from F beyond the existing interface.
		 *
		 * Why this pairing and not a line search: globalising the outer trace
		 * iteration does not globalise the element-local ones, and measured,
		 * KIN_LINESEARCH is WORSE than the undamped iteration on the case that
		 * motivated it -- failing at 18 where plain Newton takes 42, having spent
		 * 1.4M element-local iterations. Anderson-Picard freezes F at the previous
		 * iterate, which leaves every local problem LINEAR, and walks the iterate
		 * into Newton's basin; Newton then supplies the quadratic endgame Picard
		 * structurally cannot. Measured on three cases that plain Newton cannot
		 * reach at coarse resolution, it finishes in 3 to 28 Newton steps.
		 *
		 * It is not cheap -- stage 1 spends 122 to 290 full linear solves -- which
		 * is exactly why it is the fallback and not the default.
		 */
		bool globalised = false;
		char const *rung = "newton";
		try
		{
			// Built here rather than inside the retry so that a configuration
			// which cannot produce a solver at all stays exit 1. That has nothing
			// to do with whether Newton converges.
			solver = makeSolver( *solveMesh, cycle == 0 && !adaptWarm );
		}
		catch ( std::exception const &error )
		{
			std::fprintf( stderr, "MEQ: %s\n", error.what() );
			return ConfigurationError;
		}

		/*
		 * THE q-DRIVEN OUTER LOOP, ROADMAP.md ITEM 10.
		 *
		 * One equilibrium per map evaluation, with ONE solver for all of them:
		 * only gg' changes between steps, so the mesh, the spaces and the forms
		 * are entitled to survive, and NormalisedMHDSource::setGGPrime() is what
		 * lets them. The trace solver's symbolic analysis does NOT: the trace
		 * solver is a local of each solve(), reused across that solve's Newton
		 * steps only -- one reordering per map evaluation, MEASUREMENTS.md
		 * The warm start comes for free with the solver -- each solve begins
		 * from the last one's field, which is what makes the later steps of the
		 * loop cheap.
		 */
		auto runToroidalLoop = [ & ]()
		{
			meq::MHDParameters const &mhd = config->getSource().getMHD();
			double const mu0 = config->getSource().permeability();
			int const order = config->getDiscretisation().polynomialDegree;

			/*
			 * THE KNOTS FOLLOW THE MESH: about two surfaces per element across
			 * the minor radius (meq::toroidalKnotCount()), a knot spacing from
			 * the axis and from the edge (meq::toroidalKnotCut()), so the
			 * delivered q converges to the request as h and k refine and the
			 * part of the request no knot sees vanishes with them
			 * (MEASUREMENTS.md M-393, M-394). [output] FluxSurfaceCount is
			 * the surfaces file's and nothing of the loop's.
			 */
			/*
			 * ON A CONFINED PLASMA THE CELLS ARE THE SUPPORT'S, AND ON A FREE
			 * EDGE THE Psi > 0 REGION'S, not the mesh's:
			 * a limited or diverted plasma sits inside a vacuum region the
			 * knots do not see. With no support decided yet, one opening solve
			 * at the constant g decides it -- and constant g is the same g^2
			 * whatever the knots, so that solve is the loop's own start.
			 */
			bool opened = false;
			bool const freeEdge = solver->boundaryFluxIsAnUnknown();
			if ( ( config->getSource().confinesToPlasma() && solver->plasmaComponentElements() <= 0 )
			     || ( freeEdge && !toroidalField ) )
			{
				opened = true;
				// Or at the carried field, where a previous cycle left one.
				meq::ToroidalFieldSpline opening( meq::toroidalKnotLabels( 6 ) );
				opening.setValues( std::vector<double>( 6, toroidalOpening*toroidalOpening ) );
				toroidalDriven->setGGPrime( toroidalField ? toroidalField->ggPrime() : opening.ggPrime() );
				solver->solve();
			}
			std::size_t const knots = mhd.toroidalKnotCount > 0
				? static_cast<std::size_t>( mhd.toroidalKnotCount )
				: meq::toroidalKnotCount(
					config->getSource().confinesToPlasma() || freeEdge ? meq::plasmaCells( *solver )
					                                                   : meq::plasmaCells( *solveMesh ), order );
			meq::ToroidalKnotCut const cut = meq::toroidalKnotCut( knots );

			meq::SafetyFactorEquilibrium::Options equilibriumOptions;
			// The solver's compensation as the driver set it, key or default.
			equilibriumOptions.compensatedResidual = solver->compensatedResidual();
			equilibriumOptions.compensatedAssembly = solver->compensatedAssembly();
			equilibriumOptions.family.surfaces = cut.surfaces;
			equilibriumOptions.family.innerCut = cut.innerCut;
			equilibriumOptions.family.outerCut = cut.outerCut;
			equilibriumOptions.sign = targetSign( *safetyFactorTarget );
			equilibriumOptions.tracerTolerance = config->getAccuracy().tracer();
			// THE BAND, on the curved path: traced without it, every family of a
			// curved fixed boundary fails at its outer surfaces (M-353).
			if ( gammaHMarker && path )
			{
				equilibriumOptions.gammaHMarker = gammaHMarker;
				equilibriumOptions.path = path.get();
			}

			/*
			 * THE SCALE PIN, AND WITHOUT IT THE PROBLEM HAS NO ANSWER TO FIND.
			 * Equilibria sharing p( Psi ) and q( Psi ) form a one-parameter
			 * family (M-353); Config requires exactly one of the three, each a
			 * row of the system (meq::ScalePin):
			 *
			 *   R0B0           g^2 continued to the boundary;
			 *   ToroidalFlux   the DELIVERED Phi = int_plasma g/R dA (M-362);
			 *   PlasmaCurrent  mu0 I_p, with the profile scale left at one
			 *                  (makeSolver(), M-356).
			 */
			meq::SafetyFactorSystem::Pin pin;
			if ( mhd.edgeToroidalField > 0.0 )
			{
				pin.kind = meq::ScalePin::EdgeField;
				pin.value = mhd.edgeToroidalField;
			}
			else if ( mhd.toroidalFlux != 0.0 )
			{
				pin.kind = meq::ScalePin::ToroidalFlux;
				pin.value = mhd.toroidalFlux;
			}
			else
			{
				pin.kind = meq::ScalePin::PlasmaCurrent;
				pin.value = mu0*config->getSource().plasmaCurrent();
			}
			equilibriumOptions.pin = pin.kind;

			meq::SafetyFactorEquilibrium equilibrium( *solver, *toroidalDriven, equilibriumOptions );
			// And the loop's first solve continues from the opening one.
			if ( opened )
				equilibrium.warmFromSolver();
			std::vector<double> const labels = equilibrium.labels();
			toroidalLabels = labels;

			// THE START: the previous cycle's answer, or the restart's, read at
			// this mesh's knots; else the constant opening g.
			std::vector<double> start( labels.size(), toroidalOpening*toroidalOpening );
			if ( toroidalField )
			{
				std::vector<double> carried;
				for ( double label : labels )
					carried.push_back( ( *toroidalField )( 1.0 - label ) );
				if ( std::all_of( carried.begin(), carried.end(),
				                  []( double v ) { return v > 0.0 && std::isfinite( v ); } ) )
					start = carried;
			}

			meq::Profile const &targetProfile = *safetyFactorTarget;
			meq::SafetyFactorSystem system(
				labels, [ &targetProfile ]( double psi ) { return targetProfile( psi ); }, pin,
				[ &equilibrium ]( meq::ToroidalFieldSpline const &spline, meq::SafetyFactorEvaluation &out )
				{
					return equilibrium.evaluate( spline, out );
				},
				[ &equilibrium ]( meq::ToroidalFieldSpline const &spline, meq::SafetyFactorDerivative &out )
				{
					return equilibrium.differentiate( spline, out );
				},
				// THE FLOOR IS THE INNER SOLVE'S ACCURACY carried through the
				// averages (meq::SafetyFactorSystem::floor()); the solver is
				// converged to the relative tolerance set in makeSolver() or,
				// where the format cannot reach it, to its round-off floor under
				// the ten-eps gate (M-306).
				meq::newtonTolerance( config->getSolver().newtonRelativeTolerance ) );

			meq::LeastSquaresOptions leastSquares;
			if ( qIterationCap )
				leastSquares.maxIterations = *qIterationCap;
			leastSquares.floor = [ &system ]() { return system.floor(); };
			// THE PIN IS MET EXACTLY, and the q rows in least squares at each
			// level of the scale's coordinate: one curve of answers, whichever
			// pin picks from it (meq::SafetyFactorSystem, M-396).
			leastSquares.constraints = 1;
			leastSquares.level = meq::SafetyFactorSystem::scaleGradient;
			leastSquares.epsilon = static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
			leastSquares.tolerance = config->getAccuracy().qSolve();

			/*
			 * AN EXCEPTION OUT OF THE LOOP IS AN OUTER FAILURE TOO, and reaching
			 * the ladder below as anything else gives it the rung: one
			 * equilibrium at whichever g g' the loop last installed, an exit 0,
			 * and a file whose header says g was solved for.
			 */
			std::printf( "  q-driven: g^2 at %zu knots, Psi_N in [ %.4f, %.4f ], pinned by %s\n",
			             knots, cut.innerCut, cut.outerCut,
			             pin.kind == meq::ScalePin::EdgeField ? "R0B0"
			             : pin.kind == meq::ScalePin::ToroidalFlux ? "ToroidalFlux" : "PlasmaCurrent" );
			meq::LeastSquaresResult const outcome = [ & ]
			{
				try
				{
					return meq::solveLeastSquares(
						start,
						[ &system ]( std::vector<double> const &u, std::vector<double> &r )
						{
							return system.residual( u, r );
						},
						[ &system ]( std::vector<double> const &u, std::vector<double> &j )
						{
							return system.jacobian( u, j );
						},
						leastSquares );
				}
				catch ( std::exception const &error )
				{
					throw ToroidalLoopFailed(
						std::string( "the Gauss-Newton on the toroidal field failed: " ) + error.what() );
				}
			}();

			std::printf( "  q-driven outer loop: %s\n", outcome.status.c_str() );
			std::printf( "  %d Gauss-Newton iterations, %d equilibria solved (%d inner Newton "
			             "iterations), %d refused; misfit %.3e at the knots, removable %.3e "
			             "against %.3e, conditioning %.3e\n",
			             outcome.iterations, system.solves(), equilibrium.innerIterations(),
			             system.refusals(), outcome.misfit, outcome.removable,
			             std::max( leastSquares.tolerance, outcome.floor ), outcome.conditioning );
			std::printf( "  removable residual by iteration:" );
			for ( double h : outcome.history )
				std::printf( " %.1e", h );
			std::printf( "\n" );
			std::printf( "  its cost: solves %.1f s, tangents %.1f s, %d extractions %.1f s\n",
			             equilibrium.solveSeconds(), equilibrium.tangentSeconds(),
			             equilibrium.extractions(), equilibrium.extractionSeconds() );
			if ( system.refusals() > 0 )
				std::printf( "  the last refusal: %s\n", equilibrium.refusal().c_str() );

			if ( !outcome.converged )
				throw ToroidalLoopFailed(
					"the outer Newton on the toroidal field did not converge: " + outcome.status
					+ ( system.refusals() > 0 ? "; the last refusal: " + equilibrium.refusal() : std::string() ) );

			auto answer = std::make_shared<meq::ToroidalFieldSpline>( labels );
			answer->setValues( outcome.x );
			toroidalField = answer;
			toroidalIterations = outcome.iterations;
			toroidalResidual = outcome.removable;
			toroidalThreshold = std::max( leastSquares.tolerance, outcome.floor );
			toroidalMisfit = outcome.misfit;
			toroidalConditioning = outcome.conditioning;

			/*
			 * AND THE SOLVER IS LEFT HOLDING THE ANSWER. The loop's last
			 * evaluation may be a rejected trial or a noise measurement's, and
			 * every output reads the solver: one more warm solve, at the answer.
			 */
			std::vector<double> settled;
			if ( !system.residual( outcome.x, settled ) )
				throw std::runtime_error(
					"the q-driven loop converged but its own answer does not "
					"re-solve, so there is no equilibrium to write" );
			toroidalEquilibria = system.solves();

			std::printf( "  recovered g( Psi ) = R B_phi:  %.6f on the boundary, "
			             "%.6f at Psi = 0.5, %.6f on the axis\n",
			             std::sqrt( std::max( ( *answer )( 0.0 ), 0.0 ) ),
			             std::sqrt( std::max( ( *answer )( 0.5 ), 0.0 ) ),
			             std::sqrt( std::max( ( *answer )( 1.0 ), 0.0 ) ) );

			ScaleOfAnswer const scale = scaleOfAnswer();
			std::printf( "  its scale: R0B0 = %.9e T m, ToroidalFlux = %.9e Wb, "
			             "PlasmaCurrent = %.9e A; the run gave %s\n",
			             scale.edgeField, scale.toroidalFlux, scale.plasmaCurrent,
			             pin.kind == meq::ScalePin::EdgeField ? "R0B0"
			             : pin.kind == meq::ScalePin::ToroidalFlux ? "ToroidalFlux"
			             : "PlasmaCurrent" );
		};

		/*
		 * THE SUPPORT'S OWN OUTER LOOP, [solver] PlasmaSupportSweeps: the one
		 * discrete state XP-3 leaves outside the Newton.
		 *
		 * WITH ConfineToPlasma THE SET OF ELEMENTS CARRYING F IS A FUNCTIONAL OF
		 * THE ITERATE, and its derivative is a surface term on a moving edge that
		 * the Jacobian does not carry. Measured, one key changed and nothing
		 * else: the diverted machine's bootstrap stalls at the 200 cap with the
		 * support moving and converges in 21 steps with the confinement off.
		 * MEASUREMENTS.md M-82. So the support is FIXED within a solve and
		 * RE-DECIDED between solves, which is what this loop is.
		 *
		 * BOTH HALVES OF THE FREEZE, because either alone leaves the support
		 * moving. The THRESHOLD insidePlasma() tests against is the source's --
		 * meq::NormalisedSource::freezePlasmaEdge -- and the connected COMPONENT
		 * the fill reaches is the solver's. The mask is element granular, so
		 * freezing it while the pointwise test drifts still moves the edge inside
		 * every element the fill reached.
		 *
		 * AND IT IS A FIXED POINT RATHER THAN A CONVERGENT ITERATION, which is
		 * why the loop stops on the support REPEATING rather than on a tolerance:
		 * the element count is an integer and the honest test is that a sweep
		 * changed nothing. Alternation between two supports is a real possibility
		 * and the cap is what bounds it; a run that
		 * reaches the cap says so rather than reporting the last sweep as an
		 * answer.
		 */

		/*
		 * psi_bnd OF THE ITERATE THE FIRST SWEEP WILL START FROM, which is the
		 * one number the freeze needs and the one the solver cannot yet supply:
		 * psiBoundary() is the CONVERGED value and there is no converged value
		 * before the first solve.
		 *
		 * It is read at the bounding point of whichever border the file named --
		 * the X-point seed, the limiter contact, or the maximum over the meshed
		 * limiter surface, which is what setLimiterSurface() itself computes. A
		 * file with no border at all has psi_bnd fixed at zero and this returns
		 * it, which is correct rather than a fallback.
		 *
		 * **AND A BAD ESTIMATE COSTS SWEEPS RATHER THAN CORRECTNESS**, which is
		 * what makes this an acceptable amount of arithmetic to do here. The
		 * loop is a fixed-point iteration over the support: whatever it starts
		 * from, every sweep after the first re-decides it at the answer just
		 * reached, and the run reports whether it settled. So this only has to
		 * be in the right neighbourhood.
		 *
		 * **AND THE BOUND ABOVE HOLDS ONLY FOR AN ESTIMATE OF psi_bnd, WHICH IS
		 * THE ONE WAY OUT OF IT AND HAS BEEN TAKEN.** "A bad estimate costs
		 * sweeps rather than correctness" is a property of the fixed point over
		 * the SUPPORT: any starting psi_bnd in the neighbourhood is recovered by
		 * the next sweep. An estimate of a DIFFERENT QUANTITY is not in that
		 * neighbourhood, and the loop then converges rather than failing.
		 *
		 * **THE QUANTITY THAT IS EASIEST TO REACH BY MISTAKE IS THE LIMITER
		 * REGION'S MAXIMUM.** "max psi over the meshed limiter surface"
		 * describes the maximum over the region the attribute marks exactly as
		 * well as it describes the maximum over the faces BOUNDING it, and only
		 * the second is what setLimiterSurface() imposes. The region contains
		 * the magnetic axis, so the first IS psi_ax: measured on
		 * examples/limited-tokamak-filament-curve.toml, 7.545003e-02 against a
		 * psiAxisGuess of 7.543374e-02, a span of -1.63e-05 where the true one
		 * is +4.76e-02 -- NEGATIVE, so the support inverts and the run reaches a
		 * wall-hugging annulus from two starting points a whole equilibrium
		 * apart, in every printed digit. MEASUREMENTS.md M-165.
		 *
		 * So the branch below CALLS the constraint rather than restating it, and
		 * meq::limiterPolygonMaximum() is the only implementation there is.
		 */
		/*
		 * AND IT RETURNS THE TOTAL, WHICH UNDER [conductors] Model IS NOT WHAT
		 * THE FIELD HOLDS.
		 *
		 * `field` is the solver's own potential, and with a subtracting
		 * conductor model that is `psi_p`, the REMAINDER. Every consumer of
		 * this function pairs the value with `psi_ax` -- `freezePlasmaEdge(
		 * axis, boundary )` and `setNormalisation( axis, boundary )` -- and
		 * `psi_ax` is a TOTAL, from `[source] PsiAxis` before the first solve
		 * and from `psiAxis()` after it. Returning a remainder beside a total
		 * makes the normalised flux a ratio of two different fields.
		 *
		 * MEASURED, ON machine-f-diiid UNDER Model = "filament": `psi_c` at the
		 * X-point seed is -8.945e-02, so this returned 1.602e-01 where the
		 * physical `psi_bnd` is 7.076e-02 -- a factor of 2.26, and a span
		 * `psi_ax - psi_bnd` 41% short. The support the first sweep freezes is
		 * then cut at a contour well inside the plasma: 517 elements against
		 * the 1159 the answer carries, and Newton spends 114 iterations on it
		 * against the 6, 3 and 2 of the sweeps that follow.
		 * MEASUREMENTS.md M-160.
		 *
		 * IT IS ONLY EVER APPLIED TO A STATE, which is what makes adding a
		 * constant right here and wrong in `rowDot()`. M-154a's
		 * `limiterValue()`/`limiterTotal()` split is the same question answered
		 * for the border, where the Jacobian differences this and the constant
		 * must not survive; there are no directions here.
		 *
		 * AND IT COSTS THE SHIPPED MESHED PATH NOTHING: with no subtracting
		 * model `conductorField` is null and every branch below is unchanged.
		 */
		auto edgeFluxOf = [ & ]( mfem::GridFunction const &field ) -> double
		{
			double value = 0.0;
			meq::LimiterConfig const &l = config->getBoundary().limiter;
			meq::XPointConfig const &x = config->getBoundary().xpoint;

			// totalFluxAt() adds psi_c at the point, exactly; see it.
			if ( x.given && totalFluxAt( field, xPointSeedR, xPointSeedZ, value ) )
				return value;
			if ( l.given && l.surfaceAttribute == 0
			     && totalFluxAt( field, l.radius, l.z, value ) )
				return value;
			if ( l.surfaceAttribute > 0 )
				// THE CURVE, AND IT IS THE CURVE AND NOT THE DISC -- see the
				// note above for what the disc costs and what it measures.
				// meq::limiterPolygonMaximum() is the ONE implementation of the
				// constraint setLimiterSurface() imposes, so this estimate and
				// the border it is an estimate of cannot drift apart.
				return meq::limiterPolygonMaximum( field, l.surfaceAttribute,
				                                   conductorField.get() );
			return 0.0;
		};

		/**
		 * `mu0 I_p` OF A STATE, BY QUADRATURE, AND WHY THE DRIVER OWNS IT.
		 *
		 * `GradShafranovSolver::plasmaCurrent()` answers only where
		 * `setPlasmaCurrent()` made the current an unknown, and the Picard
		 * pre-stage below deliberately has no borders at all -- that is the
		 * whole of what makes its field solve an ordinary one. So the delivered
		 * current has to be measured rather than read, and `int F/R` over the
		 * domain IS `mu0 I_p`, which is the same identity the solver's own
		 * constraint is assembled from.
		 *
		 * THE PLASMA SOURCE AND NOT THE SUM. `source` is a
		 * meq::CoilAugmentedSource wherever the file carries [[coils]], and the
		 * conductors current is not the plasma’s -- integrating it would
		 * rescale the profiles to make the coils' contribution up.
		 * `plasmaSource` is the handle kept for exactly this kind of question.
		 */
		auto plasmaCurrentOf = [ & ]( mfem::GridFunction const &field ) -> double
		{
			meq::Source const &f = plasmaSource ? *plasmaSource : *source;
			mfem::FiniteElementSpace const &space = *field.FESpace();
			mfem::Mesh &mesh = *space.GetMesh();

			double total = 0.0;
			mfem::Vector shape;
			mfem::Array<int> dofs;
			for ( int e = 0; e < mesh.GetNE(); ++e )
			{
				mfem::FiniteElement const &element = *space.GetFE( e );
				// Two orders above the field, as the source integrator itself
				// takes: F is a profile of psi and is not a polynomial in it.
				mfem::IntegrationRule const &rule = mfem::IntRules.Get(
					element.GetGeomType(), 2*element.GetOrder() + 4 );
				mfem::ElementTransformation &map = *mesh.GetElementTransformation( e );
				space.GetElementDofs( e, dofs );
				shape.SetSize( element.GetDof() );

				/*
				 * ON THE SOLVER'S CUT RULE WHERE IT CERTIFIES THE ELEMENT CUT,
				 * the plasma the residual integrates (EDGE-NEWTON-PLAN.md
				 * section 5.1): the inside points read the source ungated, the
				 * outside points what survives there. picardHome is the solver
				 * whose space the field lives on.
				 * TODO(CE-6): K3; the cut path is host-only until then.
				 */
				{
					mfem::Vector elfun( dofs.Size() );
					for ( int i = 0; i < dofs.Size(); ++i )
						elfun( i ) = field( dofs[ i ] );
					meq::CutQuadrature< mfem::real_t > cut;
					if ( picardHome && picardHome->cutRuleAt( e, elfun, cut ) )
					{
						mfem::Vector const levelSet = picardHome->cutRuleField( e, elfun );
						auto const *confined = dynamic_cast< meq::NormalisedSource const * >( &f );
						mfem::IntegrationPoint at;
						for ( auto const *side : { &cut.inside, &cut.outside } )
							for ( auto const &p : *side )
							{
								at.Set2( p.x, p.y );
								map.SetIntPoint( &at );
								element.CalcShape( at, shape );
								mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
								mfem::Vector here( coordinates, mesh.Dimension() );
								map.Transform( at, here );
								double const radius = here( 0 );
								if ( !( radius > 0.0 ) )
									continue;
								double const psi = shape*levelSet;
								double const value
									= side == &cut.outside
									  ? ( confined ? confined->fOutsidePlasma( radius, here( 1 ) ) : f.f( radius, here( 1 ), psi ) )
									  : ( confined && confined->admitsCutEdge()
									      ? confined->fInsidePlasma( radius, here( 1 ), psi )
									      : f.f( radius, here( 1 ), psi ) );
								total += p.weight*map.Weight()*value/radius;
							}
						continue;
					}
				}

				for ( int q = 0; q < rule.GetNPoints(); ++q )
				{
					mfem::IntegrationPoint const &point = rule.IntPoint( q );
					map.SetIntPoint( &point );
					element.CalcShape( point, shape );

					double psi = 0.0;
					for ( int i = 0; i < dofs.Size(); ++i )
						psi += shape( i )*field( dofs[ i ] );

					mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
					mfem::Vector here( coordinates, mesh.Dimension() );
					map.Transform( point, here );
					double const radius = here( 0 );
					if ( !( radius > 0.0 ) )
						continue;          // the axis carries no area anyway
					total += point.weight*map.Weight()
					         *f.f( radius, here( 1 ), psi )/radius;
				}
			}
			return total;
		};

		/**
		 * psi AT THE MAGNETIC AXIS OF A STATE -- a zero of `q_h` OUTSIDE EVERY
		 * CONDUCTOR, and the filter is the point.
		 *
		 * The largest nodal value will not do and the reason is measured: MEQ's
		 * domain is a half-disc that CONTAINS the conductors, where the
		 * reference codes' boxes stop short of them, so a coil carrying current
		 * of the plasma's own sign has an O-point in the same field and can
		 * WIN. On case A's cold guess it does -- 8.24e-02 inside P1L against
		 * 6.02e-02 at the plasma -- and a normalisation taken from it puts the
		 * first frozen support inside the conductor.
		 *
		 * This is the same filter GradShafranovSolver's own located-axis
		 * constraint applies, and for the same reason: a plasma has no magnetic
		 * axis inside a conductor.
		 */
		double axisR = 0.0;
		double axisZ = 0.0;
		auto axisFluxOf = [ & ]( meq::GradShafranovSolver const &from,
		                         double span, double &out ) -> bool
		{
			meq::CriticalPointFinder const finder( from );
			meq::CriticalPointType const wanted =
				span >= 0.0 ? meq::CriticalPointType::Maximum
				            : meq::CriticalPointType::Minimum;

			bool found = false;
			double best = 0.0;
			for ( meq::CriticalPoint const &point : finder.sweep() )
			{
				if ( point.type != wanted )
					continue;
				if ( conductorGeometry
				     && conductorGeometry->indexContaining( point.radius,
				                                            point.z ) >= 0 )
					continue;
				double const score = span >= 0.0 ? point.psi : -point.psi;
				if ( !found || score > best )
				{
					found = true;
					best = score;
					out = point.psi;
					axisR = point.radius;
					axisZ = point.z;
				}
			}
			return found;
		};

		/**
		 * psi AT THE ACTIVE NULL OF A STATE, and why a FIXED point will not do.
		 *
		 * `edgeFluxOf` reads `psi` at the seed the file named, which is exactly
		 * right for a limiter -- the tile is where the drawings say -- and
		 * exactly wrong inside a fixed-point iteration on a DIVERTED machine.
		 * The seed is a target, so it sits somewhere inside the plasma rather
		 * than on its boundary, and `psi` there RISES as the current
		 * concentrates: the core `{ psi > psi_bnd }` then shrinks, which
		 * concentrates the current further. Measured, that runaway takes case
		 * A's pre-stage from `psi_ax 4.5e-02` to `4.6e-01` and an `I_p` of
		 * 4.5e+06 against a target of 2.0e+05 in one sweep, and the sweep after
		 * it finds no O-point at all.
		 *
		 * The separatrix is what bounds the closed surfaces, so the null has to
		 * be FOUND on each iterate. It is the same search XP-3's border does
		 * with a Newton row; here it is a sweep and a nearest-to-the-seed pick,
		 * which is cheap and is all an initialiser needs.
		 */
		auto nullFluxOf = [ & ]( meq::GradShafranovSolver const &from,
		                         double reach, double &out ) -> bool
		{
			if ( !config->getBoundary().xpoint.given )
				return false;

			meq::CriticalPointFinder const finder( from );
			bool found = false;
			double nearest = 0.0;
			for ( meq::CriticalPoint const &point : finder.sweep() )
			{
				if ( point.type != meq::CriticalPointType::Saddle )
					continue;
				double const gap = std::hypot( point.radius - xPointSeedR,
				                               point.z - xPointSeedZ );
				if ( gap > reach )
					continue;
				if ( !found || gap < nearest )
				{
					found = true;
					nearest = gap;
					out = point.psi;
				}
			}
			return found;
		};

		/// One solve, whichever kind this configuration asks for.
		auto runSolve = [ & ]()
		{
			if ( toroidalDriven )
				runToroidalLoop();
			else
				solver->solve();
			answerCrawl = std::max( answerCrawl, solver->longestCrawl() );
			answerLinearTail = solver->linearTail();
		};

		/// The support loop, or the single solve it degenerates to at zero
		/// sweeps -- which is what every file without the key gets, bit for bit.
		/**
		 * PICARD ON THE NORMALISATION, OUTSIDE THE BORDER: find the basin, then
		 * let the Newton have it.
		 *
		 * WHAT IT IS FOR. A free-boundary Grad-Shafranov problem has several
		 * solutions and which one is reported is decided by where the iteration
		 * starts. Measured on freegs4e's TestTokamak from a cold start, MEQ's
		 * bordered Newton converges CLEANLY -- seven steps, then six, then four
		 * -- to psi_ax = 1.41e-01 where the reference has 8.27e-02, at the same
		 * I_p and with psi_bnd right to 3.4%. It is not a failure to converge;
		 * it is the wrong root, and seeding [source] PsiAxis with the
		 * reference's own converged value moves it by not one digit.
		 *
		 * AND THERE IS NO GLOBALISATION TO REACH FOR. solve() refuses every
		 * Globalisation but None once psi_ax is an unknown -- the KINSOL paths
		 * drive a residual of their own and the Picard ones build no Jacobian
		 * to border -- so the bordered loop's Armijo backtracking is all there
		 * is, and it is damping a step that is already leaving the branch.
		 *
		 * SO THE PICARD GOES OUTSIDE. With ( psi_ax, psi_bnd ) HELD FIXED a
		 * normalised source is an ordinary meq::Source, and the field solve is
		 * the unbordered problem MEQ has always been able to solve. Each sweep
		 *
		 *     freezes the normalisation at the current estimate,
		 *     solves that unbordered problem,
		 *     re-reads psi_ax at the located O-point and psi_bnd at the
		 *         bounding point, and rescales the profiles to the target I_p,
		 *
		 * under-relaxed by [solver] PicardBlend. That is freegs4e's own
		 * algorithm, and it converges globally where a Newton converges
		 * locally -- which is why freegs4e reaches these equilibria from a bare
		 * Gaussian with no coil field in it at all.
		 *
		 * IT IS AN INITIALISER. It is not asked to meet a tolerance and its
		 * answer is not the run's; the state it reaches becomes the bordered
		 * solve's initial guess and its psi_ax becomes that solve's starting
		 * value. Globalisation::PicardThenNewton's own documentation draws the
		 * same line for the unbordered problem: "Picard's job here is NOT to
		 * solve the problem."
		 */
		auto runPicardPrestage = [ & ]()
		{
			bool const confinedSource = config->getSource().confinesToPlasma();

			picardHome = makeSolver( *solveMesh, cycle == 0 && !adaptWarm, false );
			picardHome->prepare();
			picardState =
				std::make_unique<mfem::GridFunction>( picardHome->potential() );

			double axis = psiAxisGuess;
			double boundary = edgeFluxOf( *picardState );
			double scale = profileScaleSeed.value_or( 1.0 );
			// A q-driven run's PlasmaCurrent is its loop's pin and not a
			// profile scale; see makeSolver().
			double const target = toroidalDriven ? 0.0
			                      : config->getSource().permeability()
			                        *config->getSource().plasmaCurrent();

			/*
			 * THE AMPLITUDE BEFORE THE FIRST SOLVE, AND WITHOUT IT THE FIRST
			 * SOLVE DOES NOT CONVERGE.
			 *
			 * The profile tables carry the reference's own SHAPE and not the
			 * scale its control system found -- fgsref.py records
			 * `Ip_logic_for_saved_profile: false` and an `Ip_logic_L` of
			 * 3.45e+05 for case A -- so on the bordered path the scale is an
			 * unknown and here it is nothing at all. Solving the unbordered
			 * problem at scale 1 asks for an equilibrium carrying a current
			 * five orders from the one wanted, and it diverges.
			 *
			 * One Picard update of the scale on the GUESS fixes it: `int F/R`
			 * evaluated at the guess is not the delivered current of any
			 * equilibrium, but it is the right order, which is all the first
			 * solve needs.
			 */
			if ( target != 0.0 )
			{
				normalised->setNormalisation( axis, boundary );
				normalised->setCurrentScale( scale );
				if ( confinedSource )
					normalised->freezePlasmaEdge( axis, boundary );
				double const atGuess = plasmaCurrentOf( *picardState );
				if ( std::isfinite( atGuess ) && atGuess != 0.0 )
					scale *= target/atGuess;
			}
			double const blend = config->getSolver().picardBlend;

			std::printf( "MEQ: %d Picard sweep%s on the normalisation before the "
			             "bordered Newton, blend %.2f\n", picardSweeps,
			             picardSweeps == 1 ? "" : "s", blend );
			std::printf( "     %-6s %6s %14s %14s %14s %10s\n", "sweep", "its",
			             "psi_ax", "psi_bnd", "I_p", "move" );
			std::fflush( stdout );

			for ( int sweep = 0; sweep < picardSweeps; ++sweep )
			{
				normalised->setNormalisation( axis, boundary );
				normalised->setCurrentScale( scale );
				if ( confinedSource )
					normalised->freezePlasmaEdge( axis, boundary );

				auto step = makeSolver( *solveMesh, cycle == 0 && !adaptWarm, false );
				// THE GLOBALISATION IS LEGAL HERE AND NOWHERE ELSE IN THIS RUN.
				// solve() refuses anything but None once psi_ax is an unknown;
				// with the normalisation frozen there is no such unknown, so
				// Anderson-accelerated Picard into Newton is available -- which
				// is the whole reason this stage is outside the border.
				step->setGlobalisation(
					meq::GradShafranovSolver::Globalisation::PicardThenNewton );

				/*
				 * A LOOSE TOLERANCE, BECAUSE THIS IS AN INITIALISER.
				 *
				 * The file's is 1e-10, which is right for the answer and wrong
				 * for a stage whose only job is to choose a branch. Measured on
				 * case A: the sweep drops from 8.985e-01 to 1.26e-01 in two
				 * steps and then STALLS at about 1e-03, oscillating in the
				 * fourth digit -- a limit cycle, not a divergence -- so at the
				 * run's own tolerance every sweep "fails" while sitting on a
				 * state that is a 0.1% solve of the problem it was posed.
				 *
				 * 1e-04 relative is three digits of the normalisation, which is
				 * more than a topological question needs.
				 */
				step->setNewtonControl(
					1.0e-4,
					config->getSolver().newtonAbsoluteTolerance,
					std::min( 60, config->getSolver().newtonMaxIterations ) );
				if ( confinedSource )
				{
					step->setPlasmaSupportFrozen( false );
					step->refreshPlasmaComponent( *picardState );
					step->setPlasmaSupportFrozen( true );
				}
				step->setInitialGuess( *picardState );
				bool stalled = false;
				try
				{
					step->solve();
				}
				catch ( std::exception const &error )
				{
					// A SWEEP THAT DOES NOT CONVERGE IS NOT AN ERROR AND IS NOT
					// THE END OF THE LOOP, for the reason
					// Globalisation::PicardThenNewton's stage 1 is neither:
					// this is a globalisation, and the state it has reached is
					// very often already in the right basin. Take it and carry
					// on -- the next sweep re-poses the problem anyway, and a
					// normalisation read off a 1e-03 solve is a better estimate
					// than the one it replaces.
					stalled = true;
					std::printf( "     %-6d %6s  %s\n", sweep, "-",
					             error.what() );
					// THE HISTORY, because "did not converge" on a stage whose
					// whole job is robustness is the one place a reader needs
					// to see whether it was wandering or diverging.
					std::vector<double> const &history = step->newtonResiduals();
					std::printf( "            residuals:" );
					for ( std::size_t i = 0; i < history.size(); ++i )
						if ( i < 4 || i + 4 >= history.size() )
							std::printf( " %.3e", history[ i ] );
						else if ( i == 4 )
							std::printf( " ..." );
					std::printf( "\n" );
					std::fflush( stdout );
				}

				// AFTER THE CATCH AND NOT INSIDE THE TRY. A solve that threw
				// still leaves its last iterate in the solver, which is the
				// state this stage is after; what it does not leave is a
				// converged one, and nothing here claims otherwise.
				//
				// AND THE FIELD IS UNDER-RELAXED WITH THE NORMALISATION, not
				// instead of it. Blending ( psi_ax, psi_bnd ) while taking the
				// field whole leaves the two inconsistent -- the source is
				// evaluated at a normalisation the field it came from never
				// had -- and measured, that is the runaway: I_p goes from
				// 3.2e+05 to 4.4e+06 in one sweep. freegs4e blends psi itself,
				// which is what this is.
				{
					mfem::GridFunction const &latest = step->potential();
					*picardState *= ( 1.0 - blend );
					picardState->Add( blend, latest );
				}
				if ( stalled && !std::isfinite( picardState->Normlinf() ) )
				{
					std::printf( "            the iterate is not finite; "
					             "stopping\n" );
					break;
				}

				double freshAxis = axis;
				if ( !axisFluxOf( *step, axis - boundary, freshAxis ) )
				{
					std::printf( "     %-6d %6d  no O-point outside the "
					             "conductors; stopping\n", sweep,
					             step->newtonIterations() );
					break;
				}
				// THE NULL IF THERE IS ONE WITHIN REACH, else the seed. `reach`
				// is the plasma's own scale -- the seed to the axis -- which is
				// generous enough to follow a null that moves and tight enough
				// not to adopt one of the coils'.
				double freshBoundary = edgeFluxOf( *picardState );
				if ( config->getBoundary().xpoint.given )
				{
					double atNull = freshBoundary;
					double const reach = std::max(
						0.5*std::hypot( xPointSeedR - axisR,
						                xPointSeedZ - axisZ ), 0.1 );
					if ( nullFluxOf( *step, reach, atNull ) )
						freshBoundary = atNull;
				}

				// THE AMPLITUDE, freegs4e's Ip_logic by another name. Without
				// it the tables deliver whatever current their own amplitude
				// gives, which for these cases is out by the very factor the
				// bordered solve exists to find.
				double delivered = 0.0;
				if ( target != 0.0 )
				{
					delivered = plasmaCurrentOf( *picardState );
					// UNDER-RELAXED TOO, and by the same factor: a scale that
					// jumped while the normalisation crept would be the same
					// inconsistency from the other side.
					if ( std::isfinite( delivered ) && delivered != 0.0
					     && target/delivered > 0.0 )
						scale *= std::pow( target/delivered, blend );
				}

				double const move =
					( std::fabs( freshAxis - axis )
					  + std::fabs( freshBoundary - boundary ) )
					/std::max( std::fabs( axis - boundary ), 1.0e-300 );
				axis += blend*( freshAxis - axis );
				boundary += blend*( freshBoundary - boundary );

				std::printf( "     %-6d %6d %14.6e %14.6e %14.6e %10.3e%s\n",
				             sweep, step->newtonIterations(), axis, boundary,
				             delivered/config->getSource().permeability(),
				             move, stalled ? "  (stalled)" : "" );
				std::fflush( stdout );
			}

			// THE ESTIMATE THE BORDERED SOLVE STARTS FROM. psi_ax is an initial
			// value there, so this is the one number the pre-stage exists to
			// produce; the state it reached is the other. AND THE SCALE, AS A
			// SEED: the field it hands on was solved at this scale, and a fresh
			// bordered solver started at one is a solve of the tables' own
			// amplitude from that field. See profileScaleSeed.
			psiAxisGuess = axis;
			if ( target != 0.0 )
				profileScaleSeed = scale;
		};

		/*
		 * THE BORDERED PATH'S RETRY RUNG, BUILT ONE WAY FOR BOTH ITS TRIGGERS.
		 *
		 * REBUILT, for the reason the unbordered rung below rebuilds: a caught
		 * mfem::ErrorException leaves a solver unusable. STARTED FROM WHERE THE
		 * FIRST ATTEMPT STARTED; see firstFreezeTaken. And with the X-point held
		 * near its seed: BS-5, MEASUREMENTS.md M-248, a trial that carries the
		 * null further than a twentieth of Gamma's radius from where the file put
		 * it is halved. HERE AND NOWHERE ELSE, because it is a branch control: on
		 * the first attempt it loses two machines that converge today, and here --
		 * reached only by a run that has already failed or found no axis -- it
		 * closes the two X-point excursions among the cold failures and the two
		 * annuli, and moves nothing. MEASUREMENTS.md M-247.
		 */
		auto runRetryRung = [ & ]()
		{
			solver = makeSolver( *solveMesh, cycle == 0 && !adaptWarm );
			solver->setGlobalisation(
				meq::GradShafranovSolver::Globalisation::BorderedPicardThenNewton );
			// The last rung: nothing stands behind it, so a crawl runs on.
			solver->setStallLimit( 0 );
			answerCrawl = 0;
			answerLinearTail = meq::LinearTail{};
			if ( firstFreezeTaken )
				normalised->freezePlasmaEdge( firstFreezeAxis, firstFreezeBoundary );

			meq::ExteriorConfig const &exterior = config->getBoundary().exterior;
			double const cap = solver->xPointIsAnUnknown() && exterior.given
			                   ? xPointRelocationFraction*exterior.radius : 0.0;
			if ( cap > 0.0 )
			{
				solver->setXPointRelocationCap( cap );
				std::printf( "MEQ: the retry holds the X-point within %.4g m of its "
				             "seed ( %.4f, %.4f ): %.2f of Gamma's radius\n",
				             cap, xPointSeedR, xPointSeedZ, xPointRelocationFraction );
			}
			solver->solve();
			answerCrawl = std::max( answerCrawl, solver->longestCrawl() );
			answerLinearTail = solver->linearTail();
			if ( cap > 0.0 )
				std::printf( "     the cap rejected %ld line-search trials\n",
				             solver->xPointCapRejections() );
		};

		/*
		 * THE SUPPORT LOOP, AND THE RETRY RUNG IS ITS FIRST SWEEP WHEN `retry`.
		 *
		 * A retry that solves once and stops reports the support it froze from
		 * the COLD guess: the edge at the guess's psi_ax and psi_bnd, never
		 * re-decided at the answer. Every target row is met on that answer and
		 * it is a different equilibrium -- 8.2e-03 to 8.5e-03 in the free
		 * currents from the settled one, at every rung of F shaped, and
		 * self-consistent across them, so refining does not show it. A retry
		 * is a different ITERATION and the same problem only if it is swept
		 * like the first attempt.
		 */
		auto runSolveWithSupportLoop = [ & ]( bool retry )
		{
			if ( supportSweeps < 1 )
			{
				if ( retry )
					runRetryRung();
				else
					runSolve();
				return;
			}

			/*
			 * THE FIRST SWEEP'S STATE IS THE INITIAL GUESS, and prepare() is how
			 * it is read. setInitialGuess() only records the guess; what puts it
			 * into potential() is the projection prepare() does, and solve()
			 * would do it a moment later anyway. So this costs one assembly per
			 * cycle and is the only route that works for every guess route --
			 * including the ramp and the bump, which arrive as Coefficients and
			 * have no field to read.
			 */
			if ( !retry )
			{
				double const prepareStart = elapsedSince( started );
				double const prepareStartCpu = cpuNow();
				solver->prepare();
				driverPrepareSeconds += elapsedSince( started ) - prepareStart;
				driverPrepareCpuSeconds += cpuNow() - prepareStartCpu;
			}

			// PER CYCLE, not per run: a refined mesh re-decides its own support
			// from the carried field, and the summary reports the last cycle's
			// loop rather than the sum of every cycle's.
			sweepsRun = 0;
			supportSettled = false;

			// A COPY, because this is handed back to setInitialGuess() and
			// prepare() overwrites potential() from it. Aliasing the two would
			// project a field onto itself while reading it. On a retry it is
			// taken after the rung's own solve, from the rebuilt solver: a copy
			// carries its space by pointer, and the failed solver's is gone.
			if ( !retry )
				sweepState = std::make_unique<mfem::GridFunction>(
					solver->potential() );
			double axis = psiAxisGuess;
			double boundary = retry ? 0.0 : edgeFluxOf( *sweepState );

			std::printf( "MEQ: the plasma support is frozen within each solve and "
			             "re-decided between them, at most %d sweeps%s\n",
			             supportSweeps,
			             retry ? ", the retry rung's solve the first" : "" );
			std::printf( "     %-6s %6s %14s %14s %14s %s\n", "sweep", "its",
			             "psi_ax", "psi_bnd", "X-point", "support" );

			for ( int sweep = 0; sweep < supportSweeps; ++sweep )
			{
				// THE RETRY'S FIRST SWEEP IS THE RUNG, AS IT WAS MEASURED: a
				// rebuilt solver from the first attempt's freeze (M-247, M-248).
				// Its `before` is never read, since the first sweep cannot settle.
				int before = 0;
				if ( retry && sweep == 0 )
				{
					runRetryRung();
					sweepState = std::make_unique<mfem::GridFunction>(
						solver->potential() );
				}
				else
				{
					double const overheadStart = elapsedSince( started );
					double const overheadStartCpu = cpuNow();
					before = solver->plasmaComponentElements();
					sweepOverheadSeconds += elapsedSince( started ) - overheadStart;
					sweepOverheadCpuSeconds += cpuNow() - overheadStartCpu;

					double const supportStart = elapsedSince( started );
					double const supportStartCpu = cpuNow();
					normalised->freezePlasmaEdge( axis, boundary );
					if ( sweep == 0 )
					{
						firstFreezeTaken = true;
						firstFreezeAxis = axis;
						firstFreezeBoundary = boundary;
					}
					// The PUBLIC refresh, which setPlasmaSupportFrozen()
					// deliberately does not suppress: this is the outer loop
					// moving the support, and it is the only thing that may.
					solver->setPlasmaSupportFrozen( false );
					solver->refreshPlasmaComponent( *sweepState );
					solver->setPlasmaSupportFrozen( true );

					if ( sweep > 0 )
						solver->setInitialGuess( *sweepState );
					supportSeconds += elapsedSince( started ) - supportStart;
					supportCpuSeconds += cpuNow() - supportStartCpu;

					runSolve();
				}
				++sweepsRun;

				double const tailStart = elapsedSince( started );
				double const tailStartCpu = cpuNow();

				int const after = solver->plasmaComponentElements();
				std::printf( "     %-6d %6d %14.6e %14.6e", sweep,
				             solver->newtonIterations(), solver->psiAxis(),
				             solver->psiBoundary() );
				if ( solver->xPointIsAnUnknown() )
					std::printf( "  (%6.3f,%7.3f)", solver->xPointR(),
					             solver->xPointZ() );
				else
					std::printf( " %14s", "-" );
				std::printf( "  %d/%d\n", after, solver->plasmaCandidateElements() );
				std::fflush( stdout );

				*sweepState = solver->potential();
				axis = solver->psiAxis();
				boundary = solver->psiBoundary();

				sweepOverheadSeconds += elapsedSince( started ) - tailStart;
				sweepOverheadCpuSeconds += cpuNow() - tailStartCpu;

				// THE SUPPORT REPEATING IS THE FIXED POINT. The count alone
				// would miss a swap of one element for another, so the mask is
				// what the solver compares -- see refreshPlasmaComponent().
				if ( sweep > 0 && after == before )
				{
					supportSettled = true;
					break;
				}
			}

			/*
			 * AND THE FREEZE IS LEFT IN FORCE, DELIBERATELY.
			 *
			 * The answer is the solution of the problem the LAST sweep posed --
			 * that support, that threshold -- and everything downstream reads
			 * the source: the post-processing, the estimator, the flux surfaces
			 * and the axis check. Thawing here would evaluate F on a support the
			 * residual was never driven to zero on, which on a settled loop is
			 * the same support to round-off and on an unsettled one is a
			 * different problem wearing the answer's numbers.
			 *
			 * So the fixed-point question is answered by the loop and reported,
			 * rather than smoothed over by a last refresh nobody solved with.
			 */
		};

		/*
		 * THE VACUUM-MIDPLANE GAUGE'S CURVE, BEFORE ANY SOLVE, so that a profile
		 * set the box cannot carry on it is reported as the configuration error
		 * it is. solve() would install the same curve at its first residual and
		 * throw the same refusal from inside the Newton, where it would read as
		 * a failed solve. Once in the source's life: every later cycle's solver
		 * finds the curve in and installs nothing. [M-281](MEASUREMENTS.md#m-281).
		 */
		if ( normalised && normalised->readsVacuumMidplane() )
		{
			try
			{
				solver->installVacuumGauge();
			}
			catch ( std::exception const &refused )
			{
				std::fprintf( stderr, "MEQ: %s: [source] Gauge = \"vacuum-midplane\": %s\n",
				              argument.c_str(), refused.what() );
				return ConfigurationError;
			}
		}

		try
		{
			// THE BASIN FIRST, WHEN ASKED FOR, AND THE SOLVER IS REBUILT AFTER
			// IT. psi_ax is bound into the bordered solver at construction --
			// setSource( NormalisedSource &, double ) takes it -- so a
			// pre-stage that moved it has to be followed by a fresh one.
			if ( picardSweeps > 0 && normalised )
			{
				runPicardPrestage();
				solver = makeSolver( *solveMesh, cycle == 0 && !adaptWarm );
				if ( picardState )
					solver->setInitialGuess( *picardState );
			}

			firstFreezeTaken = false;
			answerCrawl = 0;
			answerLinearTail = meq::LinearTail{};
			runSolveWithSupportLoop( false );

			/*
			 * A DIVERTED RUN THAT CONVERGES WITH NO MAGNETIC AXIS HAS FAILED,
			 * AND IS RETRIED -- BUT NEVER REPLACED BY SOMETHING WORSE.
			 *
			 * Machine A converges in two Newton steps to a wall-hugging annulus:
			 * every constraint met, no interior extremum, the X-point 1.1 m from
			 * where the file put it. That is an OBSERVED outcome and not a
			 * prediction, so treating it as a failure keeps the ladder reactive;
			 * forced onto the retry rung it converges with an axis 2.9 cm from
			 * the reference's (MEASUREMENTS.md M-247). Asked only where XP-3
			 * carries the X-point and Gamma is set, which is where the rung's cap
			 * exists to help.
			 *
			 * An annulus is still a real thing to look at, which is why a solve
			 * with no axis is otherwise a warning and not a refusal: so if the
			 * retry fails, or ALSO finds no axis, the first answer stands -- its
			 * solver, and the shared source's state, put back exactly as they
			 * were -- and the report warns as it always has.
			 *
			 * A PRESCRIBED POINT IS NOT ASKED, here as in the report: under
			 * [source.axis] checkSolvedAxis() answers std::nullopt, so a run
			 * whose psi_ax is a label is never retried for lacking an axis.
			 * AND A BOX RUN NEVER REACHES THE QUESTION: [boundary.xpoint] is
			 * refused beside [source] SupportShape = "box", so
			 * xPointIsAnUnknown() is false before checkSolvedAxis() is asked.
			 * The mirror's one route to the rung is the failure below, and
			 * that is closed beside the box. theShippedMirrorSolvesThroughTheDriver
			 * and aMirrorWhoseFirstAttemptFailsIsNotRetried assert both.
			 */
			if ( normalised && solver->xPointIsAnUnknown()
			     && config->getBoundary().exterior.given )
			{
				std::optional<meq::AxisAgreement> found;
				bool checked = true;
				try
				{
					found = checkSolvedAxis( *solver );
				}
				catch ( std::exception const & )
				{
					checked = false;
				}
				if ( checked && found && !found->located )
				{
					std::fprintf( stderr,
						"MEQ: the bordered Newton converged with NO interior extremum of\n"
						"     psi_h -- an annulus, not a plasma with an axis. Retrying on\n"
						"     the bordered Picard-then-Newton rung; the first answer stands\n"
						"     if the retry does not find one.\n" );
					// THE FIRST ANSWER'S SUPPORT LOOP TOO, declared before the
					// solver that borrows its state so that it outlives it: the
					// retry runs a loop of its own and the summary reports one.
					std::unique_ptr<mfem::GridFunction> firstState = std::move( sweepState );
					int const keptSweeps = sweepsRun;
					bool const keptSettled = supportSettled;
					std::unique_ptr<meq::GradShafranovSolver> first = std::move( solver );
					double const keptAxis = normalised->normalisation();
					double const keptBoundary = normalised->boundaryNormalisation();
					double const keptScale = normalised->currentScale();
					bool const keptFrozen = normalised->plasmaEdgeIsFrozen();
					double const keptFrozenAxis = normalised->supportAxis();
					double const keptFrozenBoundary = normalised->supportBoundary();

					bool adopted = false;
					bool retryConverged = false;
					try
					{
						runSolveWithSupportLoop( true );
						retryConverged = true;
						std::optional<meq::AxisAgreement> const again
							= checkSolvedAxis( *solver );
						adopted = again && again->located;
					}
					catch ( std::exception const &retry )
					{
						std::fprintf( stderr, "MEQ: the retry did not converge: %s\n",
						              retry.what() );
					}
					if ( adopted )
					{
						globalised = true;
						rung = "bordered-picard-then-newton";
					}
					else
					{
						solver = std::move( first );
						sweepState = std::move( firstState );
						sweepsRun = keptSweeps;
						supportSettled = keptSettled;
						// THE COIL SET IS SHARED STATE TOO: the retry wrote its
						// own currents into it, and the first answer was solved
						// with the first solver's.
						if ( solver->inverseIsPosed() )
							meq::setCircuitCurrents( *coils, freeCircuits,
							                         solver->freeCircuitCurrents() );
						normalised->setNormalisation( keptAxis, keptBoundary );
						normalised->setCurrentScale( keptScale );
						if ( keptFrozen )
							normalised->freezePlasmaEdge( keptFrozenAxis, keptFrozenBoundary );
						else
							normalised->thawPlasmaEdge();
						std::fprintf( stderr, "MEQ: %sthe first answer stands.\n",
						              retryConverged ? "the retry found no axis either; " : "" );
					}
				}
			}
		}
		catch ( std::exception const &firstAttempt )
		{
			reportResiduals( solver->newtonResiduals() );
			if ( wantProfile )
				reportBorderSteps( solver.get() );

			/*
			 * A q-DRIVEN RUN WHOSE OUTER LOOP DID NOT CONVERGE HAS NO ANSWER, AND
			 * THE RUNG IS NOT RUN FOR IT.
			 *
			 * The run is solving FOR g, so the equilibrium it owes is the one
			 * at the g the loop converged to, and there is none. The rung below
			 * re-solves ONE equilibrium at whatever g g' the loop's last map
			 * evaluation installed -- a line-search trial or a differencing
			 * column -- and that is the equilibrium of a different problem: a
			 * prescribed g that nobody asked for. Measured on
			 * examples/q-driven.toml in single under --trace-refinement-cap 2,
			 * where KINSOL's line search stalls at a residual of 1.29e-02 after
			 * 11 iterations: the rung converged in 4 Newton steps, the run exited
			 * 0, and the g^2 it wrote was the guess's, ( 4.84, 0, 0 ) against
			 * the answer's ( 4.84, 2.42, 0.3025 ), with q 21% from the target.
			 *
			 * Nor is the rung a cure that has been withheld. The loop absorbs
			 * every inner failure as a refusal (meq::SafetyFactorSystem), so an
			 * outer failure is the OUTER iteration's -- a stalled line search, a
			 * rank-deficient Jacobian, the iteration cap -- and a different
			 * inner globalisation does not move it. A loop that converges and
			 * whose own answer then fails to re-solve throws an ordinary
			 * exception instead and IS retried: the rung's solve is then at the
			 * converged g, which is the same problem.
			 *
			 * So it exits 2 and writes nothing, as any failed solve does, and
			 * there is no key to accept the last iterate instead: what it would
			 * write is an equilibrium whose q is not the target, under a header
			 * saying g was solved for. DriverAcceptance's
			 * aQDrivenRunWhoseOuterLoopFailsExitsTwo asserts this.
			 */
			if ( dynamic_cast<ToroidalLoopFailed const *>( &firstAttempt ) )
			{
				std::fprintf( stderr,
					"MEQ: the q-driven outer loop did not converge: %s\n"
					"     The run solves FOR g( Psi ), so without a converged g there is\n"
					"     no equilibrium to report. The bordered Picard-then-Newton\n"
					"     retry is not run: it would re-solve one equilibrium at the\n"
					"     g g' the loop last tried, which is a different problem whose q\n"
					"     is not the target. The levers are a [source] ToroidalFieldGuess\n"
					"     nearer the machine's R0 B0, a restart from a nearby answer,\n"
					"     and RESOLUTION.\n",
					firstAttempt.what() );
				return SolveFailed;
			}

			/*
			 * THE BORDERED PATH'S SECOND RUNG, AND IT IS ITS OWN.
			 *
			 * Every OTHER globalisation MEQ has drives a residual of its own:
			 * the KINSOL paths solve oper(x) = 0 through their own adapter, and
			 * the unbordered Picard ones put the potential block on the linear
			 * form and build no Jacobian at all. The border is a row and a
			 * column ON THE NEWTON JACOBIAN, so none of them has anywhere to put
			 * it, and GradShafranovSolver still refuses those combinations.
			 *
			 * Globalisation::BorderedPicardThenNewton is not one of them. It
			 * keeps the border, the elimination, the Armijo loop and the merit,
			 * and changes only which linearisation the FIELD block of the
			 * Jacobian carries -- Picard to a loose target, then Newton from the
			 * state that reached. See meq::FieldLinearisation.
			 *
			 * **AND WHAT IT IS EXPECTED TO BE WORTH IS BOUNDED AND WRITTEN
			 * DOWN.** The fixed point does not move, so it helps only by having
			 * a different basin; MEASUREMENTS.md M-117 classifies the cold
			 * failures into one fatal step, a chronic case and an X-point
			 * excursion, and only the first two are shapes a field-block
			 * preconditioner can address. Do not read a rung that closes half
			 * the failures as a partial success.
			 *
			 * **NOT BESIDE THE BOX, WHICH IS MEASURED.** On the shipped mirror
			 * the rung is reached from four of ten psi_inner starts and
			 * converges from all four, but to the problem's equilibrium from
			 * two: from 0.2 it reaches a second discrete root, well converged,
			 * with one element of the box at -7.9e-02 where the answer's largest
			 * |psi_h| is 6.6e-03, and from 0.5 it stops 5e-02 of that from the
			 * answer because its tolerance is relative to a first residual of
			 * 1e+12. Where the first attempt also converges it agrees to
			 * round-off -- but a fallback that turns an exit 2 into an exit 0
			 * with a different answer is not the same problem solved another
			 * way. Neither of its tokamak reasons is here either: a box run has
			 * no X-point to cap, and the annulus trigger above cannot fire on
			 * one. So the first failure is reported as it is. MEASUREMENTS.md
			 * M-277.
			 */
			/*
			 * AN ELEMENT BOTH OF THE BOX'S LABELS CUT is not integrated, and
			 * one that one label cuts into more than one arc at the state the
			 * solve ends on is refused (EDGE-NEWTON-PLAN.md section 1.9): the
			 * solve names them, and the cure is resolution there.
			 */
			if ( auto const *refused = dynamic_cast< meq::RefusedCutElementsError const * >( &firstAttempt ) )
			{
				bool const doubly = dynamic_cast< meq::DoublyCutElementsError const * >( refused ) != nullptr;
				char const *const what = doubly ? "are cut by both of the box's labels"
				                                : "are cut by one label into more than one arc";
				if ( adapt.enabled && remesh && refusedCutRounds < refusedCutRoundLimit )
				{
					++refusedCutRounds;
					mfem::Array<int> named;
					for ( int const element : refused->elements() )
						named.Append( element );
					std::printf( "MEQ: cycle %d: %d element(s) %s;\n"
					             "     refined, round %d of at most %d, and the cycle solved again\n"
					             "     from its own initial state\n",
					             cycle, named.Size(), what, refusedCutRounds, refusedCutRoundLimit );
					solver.reset();
					path.reset();
					gammaHMarker = nullptr;
					try
					{
						if ( domain )
							domain->refine( named );
						else
							solveMesh->GeneralRefinement( named );
					}
					catch ( std::exception const &error )
					{
						std::fprintf( stderr, "MEQ: the elements the cut rule refused could not be refined: %s\n",
						              error.what() );
						return SolveFailed;
					}
					--cycle;
					continue;
				}
				std::string named;
				for ( std::size_t i = 0; i < refused->elements().size(); ++i )
					named += ( i ? " " : "" ) + std::to_string( refused->elements()[ i ] );
				std::fprintf( stderr,
					"MEQ: %zu element(s) %s, which the cut rule refuses:\n"
					"     %s\n"
					"     %s\n"
					"     %s\n",
					refused->elements().size(), what, named.c_str(), firstAttempt.what(),
					!remesh
						? "A resolve solves on the mesh the session holds: adapt() refines\n"
						  "     the mesh, at a safe point."
					: adapt.enabled
						? ( doubly ? "They were refined as deep as the cut rule refines, and two labels\n"
						             "     still meet in them."
						           : "They were refined as deep as the cut rule refines, and one label\n"
						             "     still cuts them more than once." )
						: "Refine there: [adaptivity] refines them and solves again (set\n"
						  "     Enabled = true under [adaptivity]), or a smaller [mesh.generate]\n"
						  "     PlasmaSize resolves the plasma there." );
				return SolveFailed;
			}
			if ( normalised && config->getSource().supportIsBox() )
			{
				std::fprintf( stderr,
					"MEQ: the bordered Newton did not converge: %s\n"
					"     The bordered Picard-then-Newton retry is not run beside\n"
					"     [source] SupportShape = \"box\": on a mirror it reaches a\n"
					"     different equilibrium from half the starts that reach it, so\n"
					"     this failure is reported as it is. The levers are an\n"
					"     [initialguess] nearer the answer, since both labels start at\n"
					"     its flux at [boundary.electrode] and [boundary.limiter], and\n"
					"     RESOLUTION.\n",
					firstAttempt.what() );
				// The extension's inner end against the last iterate's axis.
				if ( solver && extensionActs() )
				{
					double const axisFlux = solver->psiAxis(), boundaryFlux = solver->psiBoundary();
					double const axisPsi = -boundaryFlux/( axisFlux - boundaryFlux );
					if ( !( normalised->plasmaSupportUpper() < axisPsi ) )
						std::fprintf( stderr,
							"     [source.extension] reaches Psi = %.4g past the inner label, and the\n"
							"     last iterate's axis is at Psi = %.4g: under a crossing gauge no\n"
							"     midplane crossing exists past it. A Width below %.4g ends a profile\n"
							"     falling inward before it.\n",
							normalised->plasmaSupportUpper(), axisPsi, axisPsi - 1.0 );
				}
				// THE HISTORY: whether it wandered, crawled or diverged.
				if ( solver )
				{
					std::vector<double> const &history = solver->newtonResiduals();
					std::fprintf( stderr, "     residuals:" );
					for ( std::size_t i = 0; i < history.size(); ++i )
						if ( i < 6 || i + 4 >= history.size() )
							std::fprintf( stderr, " %.3e", history[ i ] );
						else if ( i == 6 )
							std::fprintf( stderr, " ..." );
					std::fprintf( stderr, "\n" );
				}
				return SolveFailed;
			}
			if ( normalised )
			{
				std::fprintf( stderr,
					"MEQ: the bordered Newton did not converge: %s\n"
					"     Retrying with PICARD in the field block and Newton in the\n"
					"     borders, then Newton throughout for the endgame. This is the\n"
					"     observed-failure fallback and it does not change which\n"
					"     equilibrium a converging run reports -- the fixed point is the\n"
					"     same, only the iteration differs.\n",
					firstAttempt.what() );

				try
				{
					runSolveWithSupportLoop( true );
					globalised = true;
					rung = "bordered-picard-then-newton";
				}
				catch ( std::exception const &secondAttempt )
				{
					if ( solver )
					{
						reportResiduals( solver->newtonResiduals() );
						if ( wantProfile )
							reportBorderSteps( solver.get() );
					}
					std::fprintf( stderr,
						"MEQ: the bordered Picard-then-Newton did not converge either: %s\n"
						"     %d of its iterations ran under the Picard linearisation and it\n"
						"     %s its handoff tolerance.\n"
						"     The levers left are a better [source] PsiAxis guess, an\n"
						"     [initialguess] that puts psi near the right size, and\n"
						"     RESOLUTION.\n",
						secondAttempt.what(),
						solver ? solver->borderedPicardIterations() : 0,
						solver && solver->borderedPicardConverged() ? "reached"
						                                            : "did not reach" );
					return SolveFailed;
				}
			}
			else
			{

			std::fprintf( stderr,
				"MEQ: Newton did not converge: %s\n"
				"     Retrying with Anderson-Picard to reach Newton's basin, then\n"
				"     Newton for the endgame. This is the observed-failure fallback,\n"
				"     and it costs hundreds of linear solves.\n",
				firstAttempt.what() );

			try
			{
				solver = makeSolver( *solveMesh, cycle == 0 && !adaptWarm );
				solver->setGlobalisation(
					meq::GradShafranovSolver::Globalisation::PicardThenNewton );
				solver->solve();
				globalised = true;
				rung = "picard-then-newton";
			}
			catch ( std::exception const &secondAttempt )
			{
				if ( solver )
					reportResiduals( solver->newtonResiduals() );
				std::fprintf( stderr,
					"MEQ: Picard-then-Newton did not converge either: %s\n"
					"     The remedy for a hard source is RESOLUTION -- try a finer\n"
					"     [mesh], a higher [discretisation] Degree, or [adaptivity].\n",
					secondAttempt.what() );
				return SolveFailed;
			}
			}
		}

		// THIS CYCLE'S ANSWER IS THE NEXT CYCLE'S GUESS. See psiAxisGuess's
		// declaration: a fresh solver per cycle would otherwise re-arm the
		// border with the file's original number and discard what the coarser
		// mesh had already established.
		if ( normalised )
			psiAxisGuess = solver->psiAxis();
		if ( solver->xPointIsAnUnknown() && solver->xPointWasLocated() )
		{
			xPointSeedR = solver->xPointR();
			xPointSeedZ = solver->xPointZ();
		}
		// AND THE FREE CURRENTS, for the same reason: the next adaptive cycle's
		// solver starts where this one finished, and a retry within a cycle
		// starts from the seeds this cycle began with, which is what makes it
		// a second attempt.
		if ( solver->inverseIsPosed() )
			inverseCurrents = solver->freeCircuitCurrents();
		// AND THE PROFILE SCALE, which the next cycle's fresh solver would
		// otherwise start at one. See profileScaleSeed.
		if ( normalised && config->getSource().plasmaCurrent() != 0.0 && !toroidalDriven )
			profileScaleSeed = solver->plasmaCurrentScale();

		Cycle record{ solveMesh->GetNE(), solver->numTraceDofs(), 0, widened,
		              -1.0, solver->newtonIterations(), globalised, rung };

		// A RESOLVE NEVER REMESHES: it solves once on the mesh the run holds.
		if ( !adapt.enabled || !remesh )
		{
			history.push_back( record );
			labelIndicator.clear();
			break;
		}

		/*
		 * THE ESTIMATE, ON psi* -- WHICH IT COULD NOT USE UNTIL MFEM WAS FIXED.
		 *
		 * Eq (20) builds four of its five terms on the post-processed potential.
		 * ReconstructFluxAndPot() used to skip its mean-value regularisation
		 * whenever a non-linear potential integrator was merely PRESENT rather
		 * than when it had contributed, so on any element where dF/dpsi vanished
		 * the local problem was singular and was factored anyway -- and psi* there
		 * was a different function, 20x to 64x out. MEQ's Newton path puts every
		 * source on the non-linear form, so that reached every configuration the
		 * driver could be given, and this loop ran on Potential::Raw instead: one
		 * order down at every k, correct but blunt.
		 *
		 * The fix landed as "The postprocessing closes on the element average,
		 * always" -- the close is unconditional now, because the local problem is
		 * a pure Neumann one by construction and there was never anything to
		 * decide. Measured from MEQ's side, the same case that read 20.3, 64.1 and
		 * 61.6 now reads 1.0069 against 1.0048 for elements where dF/dpsi does not
		 * vanish at all: psi* is a post-processing everywhere.
		 * NewtonConvergence.cpp's
		 * thePostProcessedPotentialIsCorrectWhereTheJacobianVanishes is what says
		 * so, and it is what would say if it came back.
		 */
		StateEstimate const estimate = estimateState( *solver );
		mfem::Vector const &local = estimate.local;
		record.eta = estimate.eta;
		record.label = estimate.labelEstimate;
		labelIndicator.assign( estimate.label.GetData(), estimate.label.GetData() + estimate.label.Size() );

		/*
		 * THE STOP. With [accuracy] Target and no TargetError, on the
		 * served-slot estimate in Target's units (ADAPTIVE-SESSION-PLAN.md
		 * AS-2): E = max( the interior's share, the label term ), eta's
		 * local relative error over the plasma (StateEstimate::interior) and
		 * the label lines' pointwise one, each a relative error and never
		 * summed. The loop
		 * aims at rho Target, as an adapt does (section 2.1). With
		 * TargetError, on eta in its own norm as the driver has always
		 * stopped.
		 */
		bool const servesTarget = servedStop();
		double const aim = adapt.sessionMargin*config->getAccuracy().target;
		record.interiorEstimate = estimate.interior;
		double const stopping = stopEstimate( record.eta, record.interiorEstimate, record.label );
		mfem::Array<int> marked;
		bool const lastCycle = cycle + 1 == maxCycles;
		bool const reachedTarget = stopping <= stopAim();
		/// The label term's threshold, the one-shot marking's too (below).
		double labelThreshold = aim;
		// PROBE: MEQ_PROBE_LABEL_THRESHOLD, the label term's threshold given
		// apart from [accuracy] Target, which also sets the cut rule's
		// orders and the band's tolerances: to measure the marking alone.
		if ( char const *probe = std::getenv( "MEQ_PROBE_LABEL_THRESHOLD" ) )
			labelThreshold = std::strtod( probe, nullptr );

		// Against Target, eta marks only while it is above the aim itself:
		// a mesh whose interior already meets it is refined by the label
		// term alone.
		if ( !lastCycle && !reachedTarget && ( !servesTarget || record.interiorEstimate > aim ) )
		{
			markElements( adapt.strategy, adapt.theta, local, marked );

			/*
			 * A SECOND MARKING PASS ON THE BOUNDARY TERM, AND SUMMING IT INTO
			 * eta IS NOT ENOUGH WITHOUT ONE. eta_6 is the transmission residual
			 * of the exterior coupling and it is the only error the paper's five
			 * terms structurally cannot see -- but it is SMALL against them:
			 * measured on FB-5's loop, 8.58e-04 against an eta of 2.51e-01, so
			 * its share of eta^2 is about 1e-5 and a Doerfler competition never
			 * reaches it. Gamma_h kept all 34 of its faces for four cycles with
			 * the term summed in.
			 *
			 * THAT IS NOT A THRESHOLD TO LOWER. The two are different quantities
			 * in different units -- an interior discretisation error and a
			 * boundary functional -- so one sum over both is a comparison with no
			 * meaning however it is weighted. The boundary term marks on its OWN
			 * distribution and the sets are unioned, which makes the loop drive
			 * both errors down rather than whichever happens to be larger.
			 *
			 * Measured with this in place: Gamma_h refines 34 -> 46 -> 57 -> 64
			 * faces and the exterior coefficients' error falls 1.32e-03 ->
			 * 1.53e-04, where the same loop without it leaves them at 1.32e-03
			 * to five digits.
			 *
			 * eta_6 stays IN eta as well, because the STOPPING rule does have to
			 * see it: a loop that halted on the interior error alone would report
			 * success with the boundary unresolved.
			 */
			if ( exterior )
			{
				mfem::Vector const &boundary = estimate.boundary;

				mfem::Array<int> boundaryMarked;
				markElements( adapt.strategy, adapt.theta, boundary, boundaryMarked );

				// local.Size() and not solveMesh->GetNE(): the estimator's own
				// element count is what both marking passes indexed into.
				std::vector<char> already( static_cast<std::size_t>(
					local.Size() ), 0 );
				for ( int i = 0; i < marked.Size(); ++i )
					already[ static_cast<std::size_t>( marked[ i ] ) ] = 1;
				for ( int i = 0; i < boundaryMarked.Size(); ++i )
				{
					std::size_t const e =
						static_cast<std::size_t>( boundaryMarked[ i ] );
					if ( !already[ e ] )
					{
						already[ e ] = 1;
						marked.Append( boundaryMarked[ i ] );
					}
				}
				marked.Sort();
			}
		}

		/// The one-shot marking's origins and the collection it samples them
		/// in, which outlives this cycle's solver.
		std::vector<LabelOrigin> origins;
		std::unique_ptr<mfem::FiniteElementCollection> originCollection;
		if ( !lastCycle && !reachedTarget )
		{
			/*
			 * THE LABEL TERM MARKS ON ITS OWN THRESHOLD, IN THE SERVED SLOTS'
			 * UNITS, and the sets are unioned (ADAPTIVE-SESSION-PLAN.md
			 * section 3.2, The composition): every element a label cuts whose
			 * e_K exceeds rho [accuracy] Target. eta is an energy norm and the
			 * label slots are pointwise on the label lines, where the O( h )
			 * gradient error is the whole error, so a Doerfler competition on
			 * eta passes them by (M-641) and the two are never summed.
			 */
			{
				std::vector<char> already( static_cast<std::size_t>( local.Size() ), 0 );
				for ( int i = 0; i < marked.Size(); ++i )
					already[ static_cast<std::size_t>( marked[ i ] ) ] = 1;
				for ( int e = 0; e < estimate.label.Size(); ++e )
					if ( estimate.label( e ) > labelThreshold && !already[ static_cast<std::size_t>( e ) ] )
					{
						already[ static_cast<std::size_t>( e ) ] = 1;
						marked.Append( e );
						++record.labelMarked;
					}
				marked.Sort();
			}

			/*
			 * AND AGAINST TARGET, IN ONE SHOT (section 3.3): an element the
			 * term marks more than one refinement's worth above its threshold
			 * is refined along the label until the prediction meets it, before
			 * the next solve (refineAlongLabels()), within the refinements the
			 * loop has left. On the curved path the refinement is the
			 * background's (AdaptiveDomain), and an origin is traced through
			 * it from the background element under it, whose vertices are
			 * the computational element's in the same order (SubMesh keeps
			 * them; an origin where they are not is left out). Only under
			 * [adaptivity] OneShot, off by default (M-685).
			 */
			bool const oneShot = servesTarget && adapt.oneShot;
			if ( oneShot && estimate.labelEstimate > labelThreshold )
			{
				origins = labelOrigins( *solver, *solveMesh, estimate.label, labelThreshold, adapt.labelRate );
				if ( domain )
				{
					mfem::Mesh const &background = domain->background();
					mfem::Array<int> const &parent = domain->computational().GetParentElementIDMap();
					std::vector<LabelOrigin> traced;
					for ( LabelOrigin &o : origins )
					{
						int const b = parent[ o.element ];
						mfem::Array<int> mine, theirs;
						solveMesh->GetElementVertices( o.element, mine );
						background.GetElementVertices( b, theirs );
						bool same = mine.Size() == theirs.Size();
						for ( int j = 0; same && j < mine.Size(); ++j )
						{
							double const *x = solveMesh->GetVertex( mine[ j ] );
							double const *y = background.GetVertex( theirs[ j ] );
							same = x[ 0 ] == y[ 0 ] && x[ 1 ] == y[ 1 ];
						}
						if ( !same )
							continue;
						o.element = b;
						traced.push_back( std::move( o ) );
					}
					origins.swap( traced );
				}
				if ( !origins.empty() )
					originCollection.reset( mfem::FiniteElementCollection::New(
						solver->potentialSpace().FEColl()->Name() ) );
			}

			record.marked = marked.Size();
		}
		history.push_back( record );

		// This cycle's frame, written while the solver still owns its fields --
		// a few lines below they are destroyed so the mesh can be refined.
		// postProcess() ran above, for the estimator, so psi* is current here
		// and costs this nothing.
		//
		// AND WHAT EACH ELEMENT IS MADE OF, classified on THIS cycle's solve,
		// so the plasma boundary can be watched moving under refinement
		// (ER-2). The table needs only the geometry
		// here -- the frame carries rows, not currents -- so the file's
		// currents stand in for the solved ones the `.nc` gets.
		if ( series && !adaptWarm )
		{
			mfem::GridFunction cycleField( solver->flux().FESpace() );
			meq::poloidalField( solver->flux(), cycleField );
			meq::MaterialTable const frameTable =
				meq::buildMaterialTable( config->getCoils() );
			meq::ElementCellData const frameCells( *solveMesh, frameTable,
				solver->elementMaterials( frameTable ) );
			series->append( *solveMesh, solver->postProcessedPotential(),
			                cycleField, cycle, static_cast<double>( cycle ),
			                &frameCells );
		}

		if ( reachedTarget )
		{
			if ( servesTarget )
				std::printf( "MEQ: E = max( the interior = %.4e, the label term = %.4e ) is at or below "
				             "SessionMargin x Target = %.4e after %d cycle%s\n", record.interiorEstimate,
				             record.label, stopAim(), cycle + 1, cycle == 0 ? "" : "s" );
			else
				std::printf( "MEQ: eta = %.4e is at or below TargetError = %.4e "
				             "after %d cycle%s\n", record.eta, adapt.targetError,
				             cycle + 1, cycle == 0 ? "" : "s" );
			break;
		}
		if ( lastCycle )
		{
			if ( servesTarget )
				std::printf( "MEQ: reached MaxIterations = %d with E = max( the interior = %.4e, the label "
				             "term = %.4e ) above SessionMargin x Target = %.4e. The answer is the "
				             "finest one computed, not a converged one.\n",
				             maxCycles, record.interiorEstimate, record.label, stopAim() );
			else
				std::printf( "MEQ: reached MaxIterations = %d with eta = %.4e, above "
				             "TargetError = %.4e. The answer is the finest one "
				             "computed, not a converged one.\n",
				             maxCycles, record.eta, adapt.targetError );
			break;
		}
		if ( marked.Size() == 0 )
		{
			std::printf( "MEQ: the marking strategy selected no elements at "
			             "eta = %.4e, so there is nothing to refine\n", record.eta );
			break;
		}

		refusedCutRounds = 0;

		/*
		 * THIS CYCLE'S ANSWER IS COPIED OUT BEFORE ANYTHING IS DESTROYED, so the
		 * next cycle can start from it. On the fitted path solveMesh is refined
		 * IN PLACE, so the coarse mesh ceases to exist a few lines below and a
		 * borrowed pointer would dangle rather than merely go stale -- hence a
		 * deep copy of the mesh and not a reference to it.
		 */
		keepPreviousAnswer( *solver, *solveMesh, domain != nullptr, pathSearchLength,
		                    domain ? domain->gammaHAttribute() : 0 );

		// EVERYTHING BUILT ON THIS MESH DIES FIRST. See the declarations above.
		solver.reset();
		path.reset();
		gammaHMarker = nullptr;

		try
		{
			RefinementPath route;
			if ( domain )
			{
				domain->refine( marked );
				meq::AdaptiveDomain *held = domain.get();
				route.refinementMesh = [ held ]() -> mfem::Mesh const & { return held->background(); };
				route.solveMesh = [ held ]() -> mfem::Mesh & { return held->computational(); };
				route.refinementElement = [ held ]( int e ) { return held->computational().GetParentElementIDMap()[ e ]; };
				route.refine = [ held ]( mfem::Array<int> const &list ) { held->refine( list ); };
			}
			else
			{
				// Conforming refinement, so it propagates beyond the marked set.
				solveMesh->GeneralRefinement( marked );
				mfem::Mesh *held = solveMesh;
				route.refinementMesh = [ held ]() -> mfem::Mesh const & { return *held; };
				route.solveMesh = [ held ]() -> mfem::Mesh & { return *held; };
				route.refinementElement = []( int e ) { return e; };
				route.refine = [ held ]( mfem::Array<int> const &list ) { held->GeneralRefinement( list ); };
			}
			if ( originCollection )
			{
				Cycle &last = history.back();
				last.oneShotPasses = refineAlongLabels(
					route, origins, *originCollection->FiniteElementForGeometry( mfem::Geometry::TRIANGLE ),
					labelThreshold, adapt.labelRate, maxCycles - 2 - cycle, last.oneShotRefined );
			}
		}
		catch ( std::exception const &error )
		{
			/*
			 * A refinement that cannot be carried out ends the run rather than the
			 * loop, and that is a deliberate choice rather than an easy one. The
			 * cycle just completed had converged and been estimated, so there was
			 * a correct answer on a coarser mesh than was asked for -- but the
			 * solver holding it was released above, before the mesh changed,
			 * because it had to be. Nothing is left to write, so exit 2 is the
			 * honest report.
			 */
			std::fprintf( stderr,
				"MEQ: cycle %d could not be refined: %s\n"
				"     The previous cycle had converged, but its solver was released\n"
				"     before the mesh changed -- as it must be -- so there is\n"
				"     nothing left to write. Lower [adaptivity] MaxIterations.\n",
				cycle, error.what() );
			return SolveFailed;
		}
	}

	/*
	 * WHETHER psi_ax IS THE FLUX AT A MAGNETIC AXIS, computed in the report block
	 * below and read again by the writer, which is why it is declared out here.
	 * The `.nc` carries the ratio for the same reason it carries `coil_current`:
	 * a consumer differencing two runs cannot otherwise tell a good psi_axis from
	 * a spurious one.
	 */
	axisChecked = false;
	/// A mirror's axial cutoff and the support's node count, for the same
	/// reason: reported below and written into the `.nc`.
	/// And MR-0's: the fraction of the source the answer puts beyond Gamma.
	/// What each element is made of, and the table its rows index: classified
	/// ONCE, on the converged solve, then reported below and written into the
	/// `.nc` -- one record, so the log and the file cannot disagree.
	// Deferred rather than acted on where it is found, so that the SOURCE
	// check below can speak first: a psi_ax that is not an axis is the
	// CONSEQUENCE of an unbounded axis current and its advice -- look at the
	// guess, look at the mesh -- is wrong when that is the cause.
	axisRefused = false;

	{
		// The background element count is the DOMAIN's after any refinement, not
		// this scope's copy: AdaptiveDomain owns and refines its own.
		int const backgroundElements = domain ? domain->numBackground()
		                                      : background.GetNE();
		if ( shape )
			std::printf( "MEQ: curved Gamma: %d of %d background elements inside, "
			             "%d transfer paths widened\n",
			             solveMesh->GetNE(), backgroundElements, widened );

		/*
		 * THE TOTAL CURRENT IS PRINTED BECAUSE IT IS THE ONE COIL NUMBER A
		 * READER CAN CHECK. FB-2's acceptance identity is
		 * `oint ( 1/R ) dpsi/dn dl = -mu0 I`, a property of the trace alone --
		 * so a sign error in a `[[coils]]` block, a mistake that will be made
		 * at least once, shows up here before anything is plotted.
		 */
		if ( coils )
			std::printf( "MEQ: %d coil%s, total current %+.6e A\n",
			             static_cast<int>( coils->size() ),
			             coils->size() == 1 ? "" : "s",
			             coils->totalCurrent() );
		// The same number under the split, from the field that replaced them,
		// so the identity a reader checks is printed on both routes and not
		// only on the one that happens to hold a meq::CoilSet.
		if ( conductorField )
			std::printf( "MEQ: %d subtracted conductor%s, total current "
			             "%+.6e A\n",
			             static_cast<int>( conductorField->size() ),
			             conductorField->size() == 1 ? "" : "s",
			             conductorField->totalCurrent() );

		// A diffusion-scaled stabilisation is said, because a box support
		// takes the mirror's with no key in the file to show it.
		if ( config->getDiscretisation().tauScaling == meq::TauScalingType::Diffusion )
			std::printf( "MEQ: the HDG stabilisation is tau = %g/max( R, %g m )\n",
			             config->getDiscretisation().tau,
			             config->getDiscretisation().tauFloorRadius );
		if ( followingTheta() > 0.0 )
			std::printf( "MEQ: tau follows the reaction, max( tau_b, %g |K|/( ( k + 1 )|dK| ) (1/R) dF/dpsi )%s\n",
			             followingTheta(),
			             config->getDiscretisation().tauFollowsReaction > 0.0 ? "" : ", the host's default" );

		if ( config->getSource().supportIsBox() && extensionActs() )
		{
			meq::LabelExtensionConfig const &e = config->getSource().labelExtension;
			std::printf( "MEQ: the plasma support is the BOX %.6g < Psi <= %.6g, abs( z ) <= %g, live "
			             "within Newton: the profiles continued smoothly past both labels to their zeros "
			             "(ZeroOrder %d, LabelOrder %d, Blend %g, Width %g, TemperatureFloor %g)\n",
			             normalised ? normalised->plasmaSupportLower() : 0.0,
			             normalised ? normalised->plasmaSupportUpper() : 1.0,
			             config->getSource().axialEdge, e.zeroOrder, e.labelOrder, e.blend, e.width,
			             e.temperatureFloor );
		}
		else if ( config->getSource().supportIsBox() )
			std::printf( "MEQ: the plasma support is the BOX 0 < Psi <= 1, "
			             "abs( z ) <= %g, live within Newton\n",
			             config->getSource().axialEdge );
		else if ( config->getSource().confinesToPlasma() )
			std::printf( "MEQ: the plasma support %s: F = 0 wherever the "
			             "normalised flux is non-positive\n",
			             supportSweeps > 0
			                 ? "is FIXED within each solve and re-decided "
			                   "between them"
			                 : "MOVES" );

		Cycle const &last = history.back();
		/*
		 * WHICH BATCHED PATHS WERE ACTUALLY TAKEN, AND ASKING IS THE POINT.
		 *
		 * All three fall back SILENTLY inside MFEM when their preconditions are
		 * not met -- a nonlinear face constraint, blocks of differing size, a
		 * connectivity that does not suit. MFEM's own documentation says to ask
		 * rather than infer it from a timing, because the run-to-run scatter is
		 * wider than what the modes cost, and it records that the face mode was
		 * unreachable for every caller in its own tree until somebody looked.
		 *
		 * Printed only when one was asked for: a run that wanted none should
		 * not carry a line about them.
		 */
		// THE EFFECTIVE MODES AND NOT THE FILE'S, because on a device BOTH the
		// assembly mode and the local factorisation are Batched by default and
		// the file will not have said so -- and an unreported default is exactly
		// the silent fallback these four predicates exist to make visible.
		if ( solver
		     && ( assemblyMode == AM::Batched
		          || localFactorMode == LFM::Batched
		          || config->getSolver().traceAssemblyMode
		             == meq::TraceAssemblyModeType::Batched ) )
		{
			/*
			 * AVAILABLE, NOT TAKEN, AND THE WORDING IS THE WHOLE POINT.
			 *
			 * All four accessors report MFEM's `CanBatch*` predicates -- what
			 * this configuration WOULD be allowed to batch -- and not what it
			 * asked for. Reading a "yes" as "MEQ is doing this" is wrong in
			 * both directions: it hides a mode that was requested and
			 * refused, and it credits MEQ with a route it never selected.
			 * That misreading has already been made off this very line by a
			 * reader outside this project, who concluded MEQ was on the
			 * batched local factorisation and losing 2.6x on `ComputeH` --
			 * where the HOST default is `LocalFactorMode::Serial`. On a device
			 * it is Batched, which is why the asked-for line is printed from
			 * the resolved mode rather than from the file.
			 *
			 * So both halves are printed: what was asked for, and what the
			 * predicates allow.
			 */
			auto const &sc = config->getSolver();
			std::printf( "MEQ: batched modes asked for: assembly %s, local "
			             "factorisation %s, trace assembly %s\n",
			             assemblyMode == AM::Batched ? "yes" : "no",
			             localFactorMode == LFM::Batched ? "yes" : "no",
			             sc.traceAssemblyMode
			                 == meq::TraceAssemblyModeType::Batched ? "yes" : "no" );
			std::printf( "MEQ:   and what MFEM would ALLOW: face assembly %s, "
			             "local factorisation %s, local solve %s, trace "
			             "assembly %s\n",
			             solver->batchedPotFaceAssemblyTaken() ? "yes" : "NO",
			             solver->batchedLocalFactorTaken() ? "yes" : "NO",
			             solver->batchedLocalSolveTaken() ? "yes" : "NO",
			             solver->batchedTraceAssemblyTaken() ? "yes" : "NO" );
		}

		std::printf( "MEQ: converged in %d Newton iterations on %d elements, "
		             "degree %d%s\n",
		             last.iterations, last.elements,
		             config->getDiscretisation().polynomialDegree,
		             last.globalised ? viaRung( last ) : "" );
		// THE CUT RULE'S HOST SHARE UNDER A DEVICE, PRINTED: the elements K3
		// overflowed and the X-point's patch, each built on the host
		// (EDGE-NEWTON-PLAN.md section 5.3). Silent off the device route.
		if ( solver && solver->cutDeviceEvaluations() > 0 )
			std::printf( "MEQ: the cut rule on the device: %ld evaluations; %ld cut-element builds on the "
			             "host past K3's bound, %ld climbing the order ladder, %ld on the X-point's patch; at most "
			             "%d points on one element\n",
			             solver->cutDeviceEvaluations(), solver->cutDeviceOverflows(), solver->cutDeviceClimbs(),
			             solver->cutHostClassified(), solver->cutDeviceLargestPoints() );

		/*
		 * BOTH NUMBERS, BECAUSE THEY HAVE DIFFERENT UNITS AND EITHER CAN BE
		 * SATISFIED WITHOUT THE OTHER.
		 *
		 * The bordered system is R( lambda, s ) = 0 together with
		 * G( lambda, s ) = s - max psi_h = 0. R is a trace residual and G is a
		 * flux, so the printed ||r|| above is a weighted combination and not a
		 * statement about either half on its own: a run can drive R to round-off
		 * while psi_ax still disagrees with the peak it is supposed to BE, which
		 * is a solved equation for a plasma nobody asked for. So the constraint
		 * is reported separately, in its own units.
		 */
		// The constraint NAMED, since psi_ax is a different functional of the
		// field under each: the peak, or the field at a prescribed point.
		bool const axisPrescribed = normalised && solver
			&& solver->axisConstraint()
			   == meq::GradShafranovSolver::AxisConstraint::PrescribedPoint;
		// A mirror's inner label is psi_inner, the electrode's, in its own name.
		if ( axisPrescribed && config->getSource().supportIsBox() )
			std::printf( "     psi_inner = %.6e Wb/rad, constraint psi_inner - psi_h( %g, %g ) "
			             "= %.3e\n",
			             solver->psiAxis(), solver->axisR(), solver->axisZ(),
			             solver->normalisationResidual() );
		else if ( axisPrescribed )
			std::printf( "     psi_ax = %.6e Wb/rad, constraint psi_ax - psi_h( %g, %g ) "
			             "= %.3e\n",
			             solver->psiAxis(), solver->axisR(), solver->axisZ(),
			             solver->normalisationResidual() );
		else if ( normalised )
			std::printf( "     psi_ax = %.6e Wb/rad, constraint psi_ax - max psi_h "
			             "= %.3e\n",
			             solver->psiAxis(), solver->normalisationResidual() );

		/*
		 * THE CURRENTS AN INVERSE SOLVE CHOSE, AND HOW WELL THE TARGETS FIXED
		 * THEM. A nullity above zero is printed as a warning and not a
		 * failure: the targets were met, and some directions in the currents
		 * were chosen by the minimum norm or by Gamma rather than by anything
		 * the file said -- Lackner's point, which MEASUREMENTS.md M-250 shows
		 * on DIII-D with five targets meeting the shape at currents up to 2.7%
		 * from the machine's.
		 */
		if ( solver->inverseIsPosed() )
		{
			std::vector<double> const solved = solver->freeCircuitCurrents();
			std::vector<double> const residuals = solver->targetResiduals();
			std::vector<double> const sigma = solver->inverseSingularValues();
			double worst = 0.0;
			for ( double v : residuals )
				worst = std::max( worst, std::abs( v ) );
			std::printf( "     inverse: %zu free circuit%s against %zu target "
			             "row%s, corner rank %d nullity %d",
			             solved.size(), solved.size() == 1 ? "" : "s",
			             residuals.size(), residuals.size() == 1 ? "" : "s",
			             solver->inverseRank(), solver->inverseNullity() );
			if ( !sigma.empty() && sigma.back() > 0.0 )
				std::printf( ", condition %.3e", sigma.front()/sigma.back() );
			std::printf( "\n     largest target residual %.3e\n", worst );
			for ( std::size_t k = 0; k < solved.size() && k < freeCircuits.size(); ++k )
				std::printf( "       %-12s %+.10e A  from %+.10e A  ( %+.3f%% )\n",
				             freeCircuits[ k ].name.c_str(), solved[ k ],
				             inverseSeeds[ k ],
				             inverseSeeds[ k ] != 0.0
				             ? 100.0*( solved[ k ] - inverseSeeds[ k ] )/inverseSeeds[ k ]
				             : 0.0 );
			inverseTargetsShort = !solver->inverseTargetsMet();
			if ( inverseTargetsShort )
				std::printf( "     WARNING: THE TARGETS WERE NOT MET. This is the BEST FIT the free\n"
				             "     currents allow, with every other constraint of the equilibrium\n"
				             "     met: an answer to what this machine can do, and not the shape\n"
				             "     asked for. The run exits %d.\n",
				             static_cast<int>( TargetsNotMet ) );
			else
				std::printf( "     the targets are met\n" );
			if ( solver->inverseNullity() > 0 )
				std::printf( "     WARNING: the targets leave %d direction%s in the "
				             "currents undetermined; they\n"
				             "     were chosen by the minimum-norm step%s, not by "
				             "anything this file asked for.\n",
				             solver->inverseNullity(),
				             solver->inverseNullity() == 1 ? "" : "s",
				             config->getInverse().gamma > 0.0 ? " and Gamma" : "" );
		}

		/*
		 * THE EXTERIOR COEFFICIENTS ARE AN ANSWER AND NOT A DIAGNOSTIC, so they
		 * are reported rather than left in the solver. On a free-boundary run
		 * they ARE the boundary condition: psi on Gamma is their sum against the
		 * Gegenbauer basis, and everything outside the mesh is determined by
		 * them. A run that printed only psi_ax would be reporting the interior
		 * of a problem whose whole point is what happens outside it.
		 *
		 * AND THEY ARE WHAT AN ADAPTIVE RUN CANNOT SEE. eta estimates the
		 * INTERIOR error; these are a boundary functional, and FB-5 measured
		 * them frozen to five digits across four refinement cycles while eta
		 * fell by a factor of eight. Printing them per run is the cheapest way
		 * for somebody to notice that before trusting a refinement.
		 */
		/*
		 * THE CURRENT IS REPORTED IN AMPERES, WHICH IS WHAT WAS ASKED FOR, and
		 * beside it the SCALE the border solved for -- because a scale far from
		 * one is the statement that the profiles as written carry a very
		 * different current from the one prescribed, which is a modelling fact a
		 * user wants rather than an internal.
		 */
		if ( config->getSource().plasmaCurrent() != 0.0 && !toroidalDriven )
		{
			double const mu0 = config->getSource().permeability();
			std::printf( "     I_p = %.6e A against the %.6e A asked for, "
			             "profile scale %.6e\n",
			             mu0 != 0.0 ? solver->plasmaCurrent()/mu0 : 0.0,
			             config->getSource().plasmaCurrent(),
			             solver->plasmaCurrentScale() );

			/*
			 * HOW MUCH CURRENT THE SCALE ACTUALLY BUYS, WHICH IS THE ONE THING
			 * A PRESCRIBED-CURRENT RUN CANNOT BE READ WITHOUT.
			 *
			 * A free-boundary equilibrium at fixed coil currents has an
			 * equilibrium current limit: past a point, raising the amplitude
			 * shrinks the plasma faster than it raises the current density and
			 * `I_p( lambda )` turns over. A target at or past that turning
			 * point is a DOUBLE ROOT, and both roots converge quadratically and
			 * both report the current they were asked for -- so nothing else on
			 * this page distinguishes them. The elasticity does: it is about 1
			 * where the row is ordinary and passes through 0 at the fold.
			 *
			 * MEASURED, on the freegs4e benchmark: machine A's target sits
			 * 0.065% below the maximum and its two roots differ by 2.5e-02 in
			 * psi_ax, with which one is reported decided by where [source]
			 * PsiAxis started.
			 */
			double const sensitivity = solver->plasmaCurrentSensitivity();
			if ( std::isfinite( sensitivity ) && mu0 != 0.0 )
			{
				double const perAmp = sensitivity/mu0;
				double const current = solver->plasmaCurrent()/mu0;
				double const elasticity =
					current != 0.0
					? solver->plasmaCurrentScale()*perAmp/current : 0.0;
				std::printf( "     d I_p/d scale = %+.4e A, i.e. %+.4f of "
				             "I_p per unit relative scale\n",
				             perAmp, elasticity );
				if ( elasticity <= 0.0 )
					std::printf(
						"     THIS EQUILIBRIUM IS PAST THE CURRENT LIMIT AND IS NOT\n"
						"     UNIQUE. A NEGATIVE %.3f means more profile would carry\n"
						"     LESS current: the plasma is shrinking faster than its\n"
						"     current density is rising, so I_p( scale ) has turned\n"
						"     over below this scale and a SECOND equilibrium carries\n"
						"     the same %.4e A at a lower one. Which of the two is\n"
						"     reported is decided by where [source] PsiAxis started.\n"
						"     Measured on the freegs4e benchmark's machine A: the two\n"
						"     differ by 2.5e-02 in psi_ax.\n",
						elasticity, current );
				else if ( elasticity < 0.1 )
					std::printf(
						"     THE CURRENT ROW IS NEARLY SINGULAR. %.3f means the\n"
						"     prescribed current is within rounding of the maximum\n"
						"     I_p( scale ) can reach, so its two roots have nearly\n"
						"     merged and the scale is barely determined. Ask for a\n"
						"     little less current, or check the answer against a run\n"
						"     with PlasmaCurrent removed.\n",
						elasticity );
			}
		}

		if ( exterior )
		{
			std::vector<double> const &a = solver->exteriorCoefficients();
			std::printf( "     Gamma at rho = %g, %d Gegenbauer modes:",
			             config->getBoundary().exterior.radius,
			             static_cast<int>( a.size() ) );
			for ( std::size_t m = 0; m < a.size(); ++m )
				std::printf( " a%d=%.4e", static_cast<int>( m ) + 2, a[ m ] );
			std::printf( "\n" );

			/*
			 * IS `Modes` ENOUGH? THE RAW COEFFICIENTS CANNOT SAY, AND THAT IS
			 * WHY THIS IS PRINTED RATHER THAN LEFT TO THE READER.
			 *
			 * The exterior block is diagonal in the weight `dGamma/R` with a
			 * mass `2/( n( n-1 )( 2n-1 ) )`, so `a_n` carries `n^{3/2}` of its
			 * own before any physics: a spectrum that is genuinely DECAYING
			 * reads FLAT in the printed row above, and one that is flat is
			 * growing. The energy-normalised amplitude `|a_n| sqrt( mass( n ) )`
			 * is what decays, and the ratio of the tail to the largest is the
			 * one number that says whether the truncation is converged. Measured
			 * over ten modes the two views differ by a factor of 19.6.
			 *
			 * meq::ExteriorDtN::truncationRatio() takes the larger of the LAST
			 * TWO amplitudes, for a parity reason recorded there: an up-down
			 * symmetric trace has identically zero odd modes, so reading the
			 * last one alone returns an exact zero -- perfect convergence -- for
			 * half of all mode counts.
			 */
			/*
			 * THE THRESHOLD IS CALIBRATED AND NOT CHOSEN. Swept over
			 * `Modes` on both shipped couplings, against the relative move in
			 * `psi_ax` from the most-resolved run of each:
			 *
			 *   tail     6.8e-01  3.7e-01  1.6e-01  1.0e-01  1.5e-02  1.1e-02
			 *   psi_ax   3.1e-02  9.5e-03  2.7e-03  2.0e-03  4.2e-05  2.9e-04
			 *
			 * so a tail of 1e-1 is about a per cent in `psi_ax` and 1e-2 is
			 * a few parts in ten thousand. A first cut advised above 1e-2 and
			 * fired on examples/limited-tokamak.toml at ten modes -- which is
			 * CONVERGED, as the sweep confirms at 2.9e-04. Advice that fires on the
			 * converged production case is noise.
			 */
			double const tail = exterior->truncationRatio( a );
			std::printf( "     the retained spectrum's tail is %.3e of its "
			             "largest mode%s\n", tail,
			             tail > 1.0e-1
			                 ? "; raise [boundary.exterior] Modes" : "" );
			if ( config->getBoundary().limiter.given )
			{
				// THE CONTACT IS AN OUTPUT ON THE CURVE ROUTE AND AN INPUT ON
				// THE POINT ONE, so it is read from the solver where it was
				// found and echoed from the file where it was given. Printing
				// the configured R and z under SurfaceAttribute would report
				// ( 0, 0 ), which is on the axis and is not a limiter.
				bool const located = solver->limiterContactWasLocated();
				std::printf( "     psi_bnd = %.6e Wb/rad at the limiter "
				             "( %g, %g )%s\n", solver->psiBoundary(),
				             located ? solver->limiterContactR()
				                     : config->getBoundary().limiter.radius,
				             located ? solver->limiterContactZ()
				                     : config->getBoundary().limiter.z,
				             located ? ", found on the limiter surface"
				             : config->getSource().supportIsBox()
				                 ? ", the outer label, as prescribed"
				                 : ", as prescribed" );
			}
			if ( solver->xPointIsAnUnknown() )
			{
				/*
				 * THE X-POINT IS AN OUTPUT, which is the whole difference from
				 * the line above: [boundary.xpoint] R and Z are the initial
				 * value of an unknown, so echoing the file would report the
				 * question rather than the answer. HOW FAR IT MOVED is printed
				 * for the same reason XP-2's sweeps print their step -- a null
				 * that has not moved from a seed somebody typed is a null that
				 * was already there, and one that has moved a long way may have
				 * found a different saddle than the one the file meant.
				 */
				std::printf( "     psi_bnd = %.6e Wb/rad at the X-point "
				             "( %.6f, %.6f ), %.3e m from the seed%s\n",
				             solver->psiBoundary(), solver->xPointR(),
				             solver->xPointZ(),
				             std::hypot( solver->xPointR()
				                         - config->getBoundary().xpoint.radius,
				                         solver->xPointZ()
				                         - config->getBoundary().xpoint.z ),
				             solver->xPointWasLocated()
				                 ? "" : "; IT LEFT THE MESH -- the value is the "
				                        "last one inside it" );
			}
			if ( sweepsRun > 0 )
				std::printf( "     the plasma support took %d sweep%s and %s\n",
				             sweepsRun, sweepsRun == 1 ? "" : "s",
				             supportSettled
				                 ? "settled"
				                 : "DID NOT SETTLE -- raise [solver] "
				                   "PlasmaSupportSweeps, and see whether it is "
				                   "alternating rather than converging" );
		}
		// Every bordered run, fixed boundary too, and outside the block above.
		if ( answerCrawl >= crawlWarning )
			std::printf( "     WARNING: the bordered Newton CRAWLED %d steps in a row below "
			             "1/64 of the Newton step\n"
			             "     before converging. A crawl means the step direction or the "
			             "merit is wrong\n"
			             "     somewhere; the answer stands, but the run is a defect report.\n",
			             answerCrawl );
		else if ( answerCrawl > 0 )
			std::printf( "     the bordered Newton's longest crawl below 1/64 of the "
			             "Newton step: %d step%s\n",
			             answerCrawl, answerCrawl == 1 ? "" : "s" );
		// AND THE STALL NO DAMPING SHOWS: whole steps at a constant
		// contraction (GradShafranovSolver::linearTail()). Reported, not
		// refused, where it cost steps over a quadratic tail.
		if ( answerLinearTail.costsSteps() )
		{
			std::fflush( stdout );
			std::fprintf( stderr,
				"MEQ: warning: the bordered Newton converged LINEARLY at the end: %d full steps\n"
				"     from residual %d to %d at %.3e a step, none faster than order %.1f, where a\n"
				"     quadratic tail from the same first step takes %d. Whole steps converging\n"
				"     linearly mean the Jacobian is not the residual's derivative there, or the\n"
				"     residual is not differentiable in the state; the answer stands, but the\n"
				"     run is a defect report.\n",
				answerLinearTail.steps, answerLinearTail.first, answerLinearTail.last,
				answerLinearTail.contraction, meq::linearOrderCeiling, answerLinearTail.quadraticSteps );
		}
		else if ( answerLinearTail.steps > 0 )
			std::printf( "     the bordered Newton's linear tail: %d full step%s, which a quadratic "
			             "one would take too\n",
			             answerLinearTail.steps, answerLinearTail.steps == 1 ? "" : "s" );

		/*
		 * A READ PAST A PROFILE TABLE IS ANSWERED, NOT REFUSED: a table is
		 * continued linearly beyond its ends (meq::SplineProfile), so a
		 * solution that reaches past one -- psi_h undershooting beside a wall,
		 * an overshoot past the axis, a table cut short of the plasma -- is
		 * solved with the continuation there. Said, with how far.
		 */
		{
			meq::TableReach const reach = solver->sourceTableReach();
			if ( reach.relative > meq::tableReachWarning )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: warning: the solution reads a profile table past its ends, by\n"
					"     %.3g of the table's span (%.3g below its first knot, %.3g above\n"
					"     its last, in the table's own argument); past an end the table\n"
					"     continues from its end value and slope and flattens within a\n"
					"     tenth of its span, which is a choice of MEQ's, not the table's\n",
					reach.relative, reach.below, reach.above );
			}
		}

		/*
		 * AND THAT CONSTRAINT CANNOT TELL AN AXIS FROM A SPIKE, WHICH IS WHY THE
		 * LINE ABOVE IS NOT ENOUGH.
		 *
		 * psi_ax is the largest NODAL value of psi_h -- deliberately, since one
		 * nodal value is one entry of the discrete unknown and the bordered
		 * Newton's row is then exactly -e_j. But nothing in that definition says
		 * the largest nodal value is a MAGNETIC AXIS, and G = psi_ax - max psi_h
		 * is satisfied at machine zero by a spurious nodal spike exactly as it is
		 * by an axis. Measured on a free-boundary machine case at k = 2: 17 Newton
		 * steps, the constraint at 0.000e+00, the prescribed current delivered to
		 * seven figures, and psi_ax reported twenty-nine times too large from a
		 * single dof of one element. Every number the run printed was green.
		 *
		 * meq::CriticalPointFinder locates the axis properly, as a zero of q_h --
		 * a SOLVED field carrying the potential's own order rather than a
		 * derivative of one -- and the normalised flux there must be 1, because
		 * that is what Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd ) means at the
		 * axis. So the comparison is in the units the profiles actually consume.
		 *
		 * A WARNING AND NOT A REFUSAL, on the same footing as the coil-outside-
		 * the-mesh one above: the run converged, the files are worth writing, and
		 * the honest thing is to say what was found. It is also opt-in by
		 * accident of scope -- psi_ax is an answer only where the source is
		 * normalised, so on every other path there is nothing to check.
		 *
		 * AND IT IS UNCONDITIONAL BECAUSE IT IS CHEAP, which was measured rather
		 * than assumed: on examples/rotating-normalised.toml it costs 0.041 s over
		 * 768 elements and 0.214 s over 12,288, against solves of 1.0 s and 36 s.
		 * The sweep is two Newtons on a 2x2 system per element and is linear in
		 * the mesh.
		 */
		/*
		 * NOT ASKED OF A PRESCRIBED POINT, WHICH IS A LABEL AND NOT AN AXIS:
		 * checkSolvedAxis() says so by answering std::nullopt, for the reason
		 * given beside it, and the label is reported as what it is instead.
		 */
		if ( normalised )
		{
			try
			{
				double const checkStart = elapsedSince( started );
				double const checkStartCpu = cpuNow();
				std::optional<meq::AxisAgreement> const asked = checkSolvedAxis( *solver );
				checkSeconds += elapsedSince( started ) - checkStart;
				checkCpuSeconds += cpuNow() - checkStartCpu;
				if ( asked )
				{
					axisCheck = *asked;
					axisChecked = true;
				}
				// A mirror's label was reported above as psi_inner, and a mirror
				// has no axis for the check to be about.
				else if ( !config->getSource().supportIsBox() )
					std::printf( "     psi_ax = %.6e at the prescribed point ( %g, %g ), a "
					             "label and not a located magnetic axis: the magnetic-axis "
					             "check does not apply\n",
					             solver->psiAxis(), solver->axisR(), solver->axisZ() );
			}
			catch ( std::exception const &error )
			{
				// A diagnostic that cannot run is not a run that failed. Say so
				// and carry on to the files, which are the answer.
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: warning: the magnetic axis could not be located, so\n"
					"     psi_ax was not checked against one: %s\n", error.what() );
			}
		}

		// WHICH DEFINITION psi_ax WAS CONSTRAINED BY, because the two differ by
		// O( h ) in position and O( h^2 ) in value and a reader comparing runs
		// needs to know which they have. The fallback is not an error -- it is
		// the annulus branch, where there is no closed surface to be an axis of.
		if ( normalised && solver
		     && solver->axisConstraint()
		        == meq::GradShafranovSolver::AxisConstraint::LocatedAxis )
			std::printf( "     psi_ax is constrained at %s ( %.4f, %.4f )\n",
			             solver->axisWasLocated()
			                 ? "the located magnetic axis, a zero of q_h, at"
			                 : "the largest NODAL value: NO O-point was reachable; at",
			             solver->axisR(), solver->axisZ() );

		if ( axisChecked && axisCheck.located )
		{
			std::printf( "     the axis, as a zero of q_h: psi = %.6e at "
			             "( %.4f, %.4f ), normalised flux %.4f\n",
			             axisCheck.axis.psi, axisCheck.axis.radius, axisCheck.axis.z,
			             axisCheck.normalisedFlux );

			/*
			 * AND psi* THERE, WHEN THAT IS WHAT THE LABEL IS. The line above is
			 * psi_h at the zero, which under [discretisation] LabelReading =
			 * "post-processed" is not psi_ax: the label is psi* at the zero,
			 * psi_h + ( psi* - psi_h ), and the file's psi_axis is that. So
			 * psi* is read here at the same point, by the same route the
			 * driver's other point readings take (totalFluxAt(), psi_c
			 * included), and printed beside psi_ax: the two agree to the
			 * passes' tolerance, and the console does not contradict the file.
			 */
			if ( solver && solver->labelReading()
			                   == meq::GradShafranovSolver::LabelReading::PostProcessed )
			{
				double star = 0.0;
				if ( totalFluxAt( solver->postProcessedPotential(), axisCheck.axis.radius,
				                  axisCheck.axis.z, star ) )
					std::printf( "     and psi* there, which LabelReading = \"post-processed\" "
					             "reads the label from: psi = %.6e, psi_ax = %.6e "
					             "(%d passes)\n",
					             star, solver->psiAxis(), solver->labelReadingPasses() );
			}

			/*
			 * ABOVE 1 IS INFORMATIVE UNDER OPTION 3, WHICH IT IS NOT UNDER THE
			 * NODAL MAXIMUM, AND THAT IS WHY THIS IS HERE RATHER THAN IN THE
			 * LIBRARY GUARD.
			 *
			 * checkAxis() is one sided BY DESIGN: psi_ax is the largest NODAL
			 * value under AxisConstraint::NodalMaximum, and the peak of a
			 * polynomial over a closed element is at least that, so a healthy
			 * field approaches 1 FROM ABOVE and only the low side can indicate a
			 * defect.
			 *
			 * Under AxisConstraint::LocatedAxis psi_ax IS the polynomial value at
			 * an O-point, so a healthy reading is 1.0000 and a HIGH one says
			 * something specific: checkAxis() found a DIFFERENT, higher O-point
			 * than the one the constraint followed. That is the branch-selection
			 * risk this constraint carries -- the search is warm started from the
			 * previous iterate's axis, so it follows one extremum rather than
			 * re-picking the largest each step, and on a field with several it
			 * can settle on one that is not the core. Measured on a half-disc
			 * with a limiter: the constraint held psi_ax = 1.176e-01 while an
			 * O-point at 1.351e-01 sat elsewhere, reading Psi = 1.2043.
			 *
			 * A WARNING AND NOT A REFUSAL. Which O-point is the core is not
			 * something MEQ can settle -- an equilibrium with several is a real
			 * thing, and the initial guess is what chooses the branch. What can
			 * be said is that the choice was not the obvious one, and said with
			 * the number that shows it.
			 */
			if ( axisCheck.agrees && solver
			     && solver->axisConstraint()
			        == meq::GradShafranovSolver::AxisConstraint::LocatedAxis
			     && solver->axisWasLocated()
			     && axisCheck.normalisedFlux > 1.10 )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: warning: psi_ax was constrained at the magnetic axis, so the\n"
					"     normalised flux there should read 1 -- and it reads %.4f. A\n"
					"     DIFFERENT O-point of q_h, at ( %.4f, %.4f ), carries psi =\n"
					"     %.6e, which is above the one the solve followed. The axis\n"
					"     search is warm started from the previous iterate, so it\n"
					"     follows one extremum rather than re-picking the largest each\n"
					"     step: on a flux with several, the branch is chosen by the\n"
					"     initial guess. If the core is meant to be the other one, that\n"
					"     is what to change.\n",
					axisCheck.normalisedFlux, axisCheck.axis.radius, axisCheck.axis.z,
					axisCheck.axis.psi );
			}

			/*
			 * AND AN "AXIS" INSIDE A CONDUCTOR IS NOT ONE, WHICH IS THE ONE
			 * NON-CIRCULAR THING THAT CAN BE SAID HERE.
			 *
			 * Found 2026-09-07 while pushing FB-6. On a coarse mesh with a
			 * consistent set of coil currents the solve CONVERGED -- every
			 * border satisfied, the prescribed current delivered -- to
			 * psi_ax = -1.2327e-01 at ( 1.7516, 0.9000 ), which is a coil
			 * centre, with a profile scale of -1.03. The coils carry negative
			 * current, so each has an O-point of its own field there; the span
			 * came out negative, so AxisConstraint::LocatedAxis went looking
			 * for a MINIMUM and found the coil's.
			 *
			 * NOTHING ELSE IN THIS BLOCK CAN SEE IT. checkAxis() reports the
			 * normalised flux at the located axis, which under that constraint
			 * is 1 BY CONSTRUCTION -- it read 1.0000 on that run -- and
			 * checkAxisSource() asks about R = 0 and was clean. Every test that
			 * refers to the plasma is circular at that point, because Psi = 1
			 * there is what the constraint imposes. The conductor GEOMETRY is
			 * outside all of it, and the driver is where it is known.
			 *
			 * A WARNING, on the precedent of the paragraph above: which O-point
			 * is the core is the guess's choice, and refinement cures this one
			 * (both finer meshes found the plasma). What can be said is that
			 * the answer is inside a piece of copper, and said with the number.
			 */
			if ( solver && conductorGeometry && solver->axisWasLocated() )
			{
				for ( std::size_t i = 0; i < conductorGeometry->size(); ++i )
				{
					meq::Coil const &one = conductorGeometry->coil( i );
					if ( solver->axisR() < one.minRadius()
					     || solver->axisR() > one.maxRadius()
					     || solver->axisZ() < one.zMin()
					     || solver->axisZ() > one.zMax() )
						continue;

					std::fflush( stdout );
					std::fprintf( stderr,
						"MEQ: warning: the located magnetic axis ( %.4f, %.4f ) is\n"
						"     INSIDE conductor %zu, which spans R [ %.4f, %.4f ]\n"
						"     z [ %.4f, %.4f ].  A plasma has no magnetic axis inside a\n"
						"     coil, so psi_ax is a coil's own O-point and not this\n"
						"     equilibrium's -- and every profile is normalised by it.\n"
						"     The normalised-flux check CANNOT see this: psi_ax is\n"
						"     constrained at the located axis, so Psi there reads 1\n"
						"     whatever the axis is.  Look at the sign of the profile\n"
						"     scale and at the initial guess; refinement has been\n"
						"     measured to cure it.\n",
						solver->axisR(), solver->axisZ(), i,
						one.minRadius(), one.maxRadius(), one.zMin(), one.zMax() );
					break;
				}
			}

			if ( !axisCheck.agrees )
			{
				/*
				 * A REFUSAL AND NOT A WARNING, AND THIS IS ARGUED RATHER THAN
				 * INHERITED.
				 *
				 * The coil-outside-the-mesh warning is about a configuration
				 * which is NOT WRONG IN PRINCIPLE -- the exterior coupling can
				 * carry such a coil -- and this is not that. psi_ax is what the
				 * profiles are NORMALISED by, so a psi_ax that is not the flux
				 * at a magnetic axis is not a bad number in one field: it is a
				 * different equilibrium, with the current, the geometry and
				 * every profile-derived quantity downstream of it. Writing
				 * three files describing a machine nobody asked for is worse
				 * than writing none.
				 *
				 * AND IT IS ONLY THE POSITIVE DETECTION THAT REFUSES, which is
				 * what the guard's own one-sidedness entitles us to. checkAxis()
				 * is largest-Psi-wins and its sweep is seeded rather than
				 * exhaustive, so it MISSES rather than false-alarms: reaching
				 * here means an O-point was located AND its normalised flux is
				 * far from 1, which is evidence and not an absence of it. The
				 * `located == false` branch below stays a warning for the
				 * mirror-image reason -- a wall-hugging annulus is a real
				 * equilibrium somebody may want to look at, and "no extremum was
				 * FOUND" is not "no extremum EXISTS".
				 */
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: psi_ax = %.6e is the largest NODAL value of psi_h,\n"
					"     at ( %.4f, %.4f ), and that point is NOT a magnetic axis. The\n"
					"     nearest zero of q_h carries psi = %.6e, which is a normalised\n"
					"     flux of %.4f where the axis must read 1, and it sits %.3e away\n"
					"     -- %.1f diameters of its own element. The profiles have been\n"
					"     evaluated over a normalised flux the plasma never reaches, so\n"
					"     this equilibrium is NOT the one [source] describes. Look first\n"
					"     at the initial guess, which chooses the branch, and at whether\n"
					"     [mesh] resolves the plasma. Nothing has been written.\n",
					axisCheck.psiAxis, axisCheck.nodeR, axisCheck.nodeZ,
					axisCheck.axis.psi, axisCheck.normalisedFlux,
					axisCheck.separation, axisCheck.separationInElements );
				axisRefused = true;
			}
		}
		else if ( axisChecked )
		{
			std::fflush( stdout );
			std::fprintf( stderr,
				"MEQ: warning: no interior extremum of psi_h was found anywhere on\n"
				"     the mesh, so psi_ax = %.6e is not the flux at a magnetic axis:\n"
				"     this solve carries no closed flux surface around one. A search\n"
				"     for zeros of q_h is seeded rather than exhaustive, so this is\n"
				"     evidence and not proof -- but the branch it usually means is a\n"
				"     wall-hugging annulus, where psi rises monotonically to the\n"
				"     boundary and every constraint the solve imposes is satisfied by\n"
				"     a plasma nobody asked for.\n",
				axisCheck.psiAxis );
		}

		/*
		 * AND IS THE TOROIDAL CURRENT DENSITY BOUNDED ON THE SYMMETRY AXIS?
		 *
		 * The load MEQ assembles is -( F/R, w ), and F/R IS mu_0 j_phi:
		 *
		 *     j_phi  =  R p'( Psi )  +  g g'( Psi ) / ( mu_0 R )
		 *
		 * so a finite current density on the axis requires F( 0, z ) = 0, and
		 * F = mu_0 R^2 p' + g g' leaves only g g' there. Which Psi the axis sits
		 * at decides whether that vanishes: psi( 0, z ) = 0 exactly, so
		 * Psi_axis = -psi_bnd/span, and a run with [boundary.limiter] has
		 * psi_bnd > 0 and therefore evaluates the profiles at NEGATIVE Psi -- in
		 * the vacuum, where the physics is g = const and g g' = 0, and where an
		 * unconfined profile extrapolates and returns a current instead.
		 *
		 * A REFUSAL, for the same reason as the one above and one more: the
		 * DISCRETE load functional is then unbounded -- L2 polynomials are free
		 * to be nonzero at R = 0 where the energy space's members are not -- so
		 * the quadrature is the only thing making the assembly finite and the
		 * answer depends on the RULE rather than on the mesh. It is not a bad
		 * number in one place either: measured, psi_h develops an O( 1 ) layer
		 * along the WHOLE axis, at a value that can exceed the true peak.
		 *
		 * IT CANNOT BE CHECKED AT STARTUP, which is why this costs a solve.
		 * psi_bnd is an UNKNOWN of the bordered Newton, so the Psi the axis sits
		 * at is not known until the solve has closed. A startup heuristic on the
		 * keys -- limiter present, mesh reaching R = 0, ConfineToPlasma absent --
		 * would refuse a profile that vanishes below Psi = 0 by construction,
		 * which is a legitimate configuration. This asks F itself, so it cannot
		 * false-refuse.
		 */
		if ( normalised && solver )
		{
			double const sourceCheckStart = elapsedSince( started );
			double const sourceCheckStartCpu = cpuNow();
			meq::GradShafranovSolver::AxisSourceCheck const axisSource =
				solver->checkAxisSource();
			checkSeconds += elapsedSince( started ) - sourceCheckStart;
			checkCpuSeconds += cpuNow() - sourceCheckStartCpu;

			/*
			 * THE PLASMA CONTAINS THE SYMMETRY AXIS, WHICH IS NOT A LARGE ERROR
			 * BUT THE WRONG TOPOLOGY -- AND IT IS REPORTED FIRST BECAUSE IT IS
			 * THE WORSE OF THE TWO.
			 *
			 * psi( 0, z ) = 0 exactly, so Psi on the axis is -psi_bnd/span, and
			 * a POSITIVE reading needs psi_bnd and the span to carry opposite
			 * signs -- an ordinary positive span with a NEGATIVE psi_bnd. The
			 * plasma then contains R = 0: current threading the machine's own
			 * centre line. A tokamak's axis is in the vacuum by construction, so
			 * no refinement turns this into the equilibrium that was asked for,
			 * and reporting it as a converged answer would be reporting a
			 * different device.
			 *
			 * THE ONE ESCAPE IS A g THAT VANISHES EXACTLY. F( 0, z, . ) is g g'
			 * and nothing else, p' being killed by its own R^2, so g g' == 0
			 * identically leaves j_phi = R p' vanishing with R whatever Psi
			 * reads on the axis. That is the only configuration in which this is
			 * a curiosity rather than a defect, and it is tested over a spread
			 * of Psi rather than at one value.
			 */
			/*
			 * AND IT IS THE SUPPORT THAT IS ASKED, NOT THE LEVEL SET. THIS
			 * REFUSED A CORRECT ANSWER WHILE PRINTING THE EVIDENCE AGAINST
			 * ITSELF.
			 *
			 * `axisInsidePlasma` is `-psi_bnd/span > 0`, which is what
			 * insidePlasma() asks POINTWISE. What MEQ assembles is F masked by
			 * elementInPlasma(), so a lobe of `{ Psi > 0 }` that the
			 * connectivity fill did not reach -- or that an exclusion region
			 * removed -- carries no current whatever Psi reads on it.
			 *
			 * MEASURED, on MAST under filament conductors: `psi_bnd` converges
			 * NEGATIVE, so the level set does contain `R = 0` -- and the
			 * reference equilibrium's own near-axis lobe is a separate
			 * component, joined to the core only through a saddle, which the
			 * fill correctly declines to reach. Walking the reference's midplane
			 * inboard from the magnetic axis, psi falls to -3.0876e-02 at
			 * R = 0.159, BELOW psi_bnd = -2.3596e-02, before rising to
			 * -1.3990e-02 at R = 0.100. The driver refused that run on the level
			 * set while printing "plasma component kept it: NO" one line above.
			 *
			 * The level-set reading is kept and REPORTED, because a run where
			 * the two disagree is one where the fill is the only thing between
			 * the load and a 1/R pole, and that is worth saying out loud.
			 */
			if ( axisSource.reachesAxis && axisSource.axisInsidePlasma
			     && !axisSource.sourceVanishesOnAxis
			     && !axisSource.supportReachesAxis )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: warning: the LEVEL SET { Psi > 0 } contains the symmetry\n"
					"     axis -- psi_bnd came out %+.6e against a span of %+.6e, so\n"
					"     Psi( R = 0 ) = %+.4e -- but the plasma support does not\n"
					"     reach it: the connected component containing the magnetic\n"
					"     axis stops short, so | F | on R = 0 is assembled as zero\n"
					"     where the pointwise test would have read %.6e. The answer\n"
					"     stands and the connectivity is the whole of why. Turning\n"
					"     [source] ConfineToPlasma off, or PlasmaConnectivity to\n"
					"     pointwise, would put a 1/R in the load.\n",
					solver->psiBoundary(),
					solver->psiAxis() - solver->psiBoundary(),
					axisSource.normalisedFluxOnAxis, axisSource.worstOnAxis );
			}

			if ( axisSource.reachesAxis && axisSource.axisInsidePlasma
			     && !axisSource.sourceVanishesOnAxis
			     && axisSource.supportReachesAxis )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: [diagnostic] axis node ( %.6f, %.6f ) is element %d; "
					"Psi there %+.4e; plasma component kept it: %s\n",
					axisSource.worstR, axisSource.worstZ,
					axisSource.worstElement,
					axisSource.normalisedFluxOnAxis,
					axisSource.axisInPlasmaComponent ? "YES" : "NO" );
				std::fprintf( stderr,
					"MEQ: THE PLASMA CONTAINS THE SYMMETRY AXIS. This is not a\n"
					"     large error, it is the wrong topology, and the run is\n"
					"     refused rather than reported.\n"
					"\n"
					"     psi = 0 on R = 0 exactly -- it is the poloidal flux through a\n"
					"     circle of vanishing area -- so the normalised flux there is\n"
					"     -psi_bnd/( psi_ax - psi_bnd ) = %+.4e, and the plasma is\n"
					"     wherever that is POSITIVE. It is. psi_bnd came out %+.6e\n"
					"     against a span of %+.6e: the two carry opposite signs, which\n"
					"     is what puts R = 0 inside the plasma.\n"
					"\n"
					"     A TOKAMAK is a torus about R_0 > 0 and its symmetry axis is\n"
					"     in the vacuum, so what this describes is toroidal current\n"
					"     threading the machine's own centre line: | F | reads %.6e\n"
					"     there, and F/R is mu_0 j_phi.\n"
					"\n"
					"     A LEVITATED DIPOLE OR A MAGNETIC MIRROR GENUINELY REACHES THE\n"
					"     AXIS, and this is not a refusal of those -- but neither has a\n"
					"     toroidal field, so g vanishes identically in both. That is the\n"
					"     same fact twice: B_phi = g/R must be finite on the axis, so a\n"
					"     plasma that reaches R = 0 cannot carry a toroidal field there.\n"
					"     F( 0, z, . ) is g g' and nothing else, so g g' == 0 leaves\n"
					"     j_phi = R p' going to zero with R whatever Psi reads. THIS\n"
					"     source's does not: checked across Psi = -0.5 .. 1.5, F on the\n"
					"     axis is non-zero. If a dipole or a mirror is what you meant,\n"
					"     set GGPrime to zero and this passes.\n"
					"\n"
					"     WHAT TO LOOK AT, in order: psi_bnd is what went negative, so\n"
					"     [boundary.limiter] and the initial guess, which together\n"
					"     choose the branch; then whether [source] confines to the\n"
					"     plasma at all. Nothing has been written.\n",
					axisSource.normalisedFluxOnAxis, solver->psiBoundary(),
					solver->psiAxis() - solver->psiBoundary(),
					axisSource.worstOnAxis );
				return ConfigurationError;
			}

			/*
			 * THE SAME CORRECTION, AND IT IS NOT OPTIONAL: `bounded` reads
			 * `worstOnAxis`, which is f() evaluated pointwise, so leaving this
			 * one on the level set would simply move MAST's false refusal from
			 * the guard above to this one. `boundedInSupport` asks the same
			 * question of the elements the assembly actually integrates over.
			 */
			if ( axisSource.reachesAxis && !axisSource.boundedInSupport )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: the source does not vanish on the symmetry axis: | F | is\n"
					"     %.6e at ( %.4f, %.4f ), which is %.3e of | F |'s own scale\n"
					"     over the mesh. F/R is mu_0 j_phi, so this is an UNBOUNDED\n"
					"     toroidal current density on R = 0, and the load ( F/R, w ) is\n"
					"     not integrable against a discrete w that does not vanish there\n"
					"     -- psi_h picks up a layer along the whole axis whose size is\n"
					"     set by the quadrature rule rather than by the mesh.\n"
					"     WHAT PUTS IT THERE: psi = 0 on the axis exactly, so the\n"
					"     profiles are being evaluated at Psi = %.4e -- OUTSIDE the\n"
					"     plasma, where the vacuum carries g = const and g g' must be\n"
					"     zero. Set [source] ConfineToPlasma = true, which is what says\n"
					"     the vacuum carries no current, or give a GGPrime that vanishes\n"
					"     for Psi <= 0. Nothing has been written.\n",
					axisSource.worstOnAxisInSupport, axisSource.worstR,
					axisSource.worstZ, axisSource.relativeInSupport,
					solver->psiAxis() > solver->psiBoundary()
					|| solver->psiAxis() < solver->psiBoundary()
						? -solver->psiBoundary()
						  /( solver->psiAxis() - solver->psiBoundary() )
						: 0.0 );
				return ConfigurationError;
			}
		}

		/*
		 * A MIRROR'S PRESCRIBED CUTOFF, AND HOW MUCH OF THE MESH ITS SUPPORT
		 * HOLDS -- REPORTS, NOT VERDICTS.
		 *
		 * The box stops the plasma at |z| = AxialEdge, a modelling
		 * approximation that is a jump in F wherever current still flows there,
		 * so the current density it cuts through is printed beside the peak on
		 * every answer, as MR-1 asks. No ratio is calibrated to refuse on.
		 *
		 * And the support is COUNTED: under the box the connectivity fill is
		 * off, so plasmaComponentElements() is zero whatever the labels do, and
		 * a mirror's span is negative by construction -- neither says whether
		 * any plasma is left. An empty support is a converged vacuum, which is
		 * worth a warning; no measurement backs a refusal.
		 */
		if ( normalised && solver && config->getSource().supportIsBox() )
		{
			double const cutoffStart = elapsedSince( started );
			double const cutoffStartCpu = cpuNow();
			axialCutoff = solver->checkAxialCutoff();
			supportNodes = solver->plasmaSupportNodes();
			exteriorSource = solver->checkExteriorSource();
			checkSeconds += elapsedSince( started ) - cutoffStart;
			checkCpuSeconds += cpuNow() - cutoffStartCpu;

			if ( axialCutoff.applies )
				std::printf( "     axial cutoff abs( z ) = %g: peak abs( F )/R %.6e at "
				             "( %.4f, %.4f ), %.6e on the cutoff at ( %.4f, %.4f ), "
				             "%.3e of the peak, %d samples\n",
				             axialCutoff.axialEdge, axialCutoff.peak,
				             axialCutoff.peakR, axialCutoff.peakZ,
				             axialCutoff.atCutoff, axialCutoff.cutoffR,
				             axialCutoff.cutoffZ, axialCutoff.relative,
				             axialCutoff.cutoffSamples );
			std::printf( "     the plasma support holds %d of %d potential nodes\n",
			             supportNodes.inside, supportNodes.total );
			/*
			 * THE THROAT'S SOURCE AGAINST THE FIELD'S OWN SCALE
			 * (EDGE-NEWTON-PLAN.md section 1.9, the third assumption): the
			 * box's edges end on the throat's faces with no corner term, which
			 * holds where mu0 a |j_phi|/B << 1 there. Printed on every box run,
			 * warned above [source] ThroatWarningRatio or the solver's default.
			 */
			{
				meq::GradShafranovSolver::ThroatSourceCheck const throat
					= solver->checkThroatSource( config->getSource().throatWarningRatio.value_or(
						meq::GradShafranovSolver::ThroatSourceCheck::defaultWarningRatio ) );
				if ( throat.applies )
				{
					std::printf( "     the throat's source: mu0 a abs( j_phi )/B %.3e at ( %.4f, %.4f ) on %d faces "
					             "(B %.4e, a %.4e, abs( F )/R %.4e); B against the ends' normal: largest "
					             "%.4f deg, mean %.4f deg, and where the plasma crosses %.4f and %.4f deg\n",
					             throat.ratio, throat.radius, throat.z, throat.faces, throat.field,
					             throat.lengthScale, throat.current, throat.maxAngle, throat.meanAngle,
					             throat.maxAnglePlasma, throat.meanAnglePlasma );
					if ( throat.warned )
					{
						std::fflush( stdout );
						std::fprintf( stderr,
							"MEQ: warning: the plasma current on the box's throat is %.3e of the field's own\n"
							"     scale, mu0 a abs( j_phi )/B, above ThroatWarningRatio %.3e. The box's edges\n"
							"     end on the throat with no corner term, which assumes curl B ~ 0 there\n"
							"     (EDGE-NEWTON-PLAN.md section 1.9): move [source] AxialEdge out, or read\n"
							"     the answer near the throat with that in mind.\n",
							throat.ratio, throat.warningRatio );
					}
					// The ratio reads B as |q| and the isotropic operator's
					// current: true where Delta vanishes. The angle holds.
					if ( throat.largestAnisotropy > 0.0 && config->getSource().anisotropy.isClosure() )
						std::printf( "     the closure's abs( Delta ) on the box's ends is up to %.3e, by which abs( q ), the "
						             "throat's B, is not the field\n", throat.largestAnisotropy );
					else if ( throat.largestAnisotropy > 0.0 )
					{
						std::fflush( stdout );
						std::fprintf( stderr,
							"MEQ: warning: [source.anisotropy]'s Delta reaches the box's ends, abs( Delta )\n"
							"     up to %.3e on them, where the throat's ratio reads B as abs( q ), which\n"
							"     it is only where Delta = 0. Tabulate h( z ) to vanish before the ends.\n",
							throat.largestAnisotropy );
					}
				}
				else
					std::printf( "     the throat's source: no mesh faces on abs( z ) = %g\n", throat.axialEdge );
			}
			/*
			 * MR-0's DIAGNOSTIC: the source the answer puts beyond Gamma, where
			 * the DtN assumes none. A warning and not a refusal: the answer is
			 * the posed problem's, and it is Gamma's placement that is wrong.
			 * The threshold is ExteriorSourceCheck::warningFraction's, derived
			 * there from M-169.
			 */
			if ( exteriorSource.applies )
			{
				std::printf( "     source outside Gamma: fraction %.3e of int abs( F )/R, "
				             "%.6e outside and %.6e inside (%d exterior cells, %d on "
				             "Gamma)\n",
				             exteriorSource.fraction, exteriorSource.outside,
				             exteriorSource.inside, exteriorSource.exteriorCells,
				             exteriorSource.touchingCells );
				if ( exteriorSource.fraction > exteriorSource.warningFraction
				     || !exteriorSource.bounded )
				{
					std::fflush( stdout );
					std::fprintf( stderr,
						"MEQ: warning: %.3e of the plasma source lies OUTSIDE Gamma\n"
						"     (above %.0e%s%s), where the exterior coupling assumes\n"
						"     no current, so the answer is the posed problem's but the\n"
						"     truncation is not exact. Move [boundary.exterior] Radius\n"
						"     out past the plasma (the current reaches rho = %.4g about\n"
						"     the centre), or tighten the support.\n",
						exteriorSource.fraction, exteriorSource.warningFraction,
						exteriorSource.finite ? "" : "; the source is not finite there",
						exteriorSource.bounded ? "" : "; it reaches the fill's limit",
						exteriorSource.reach );
				}
			}
			if ( supportNodes.inside == 0 )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: warning: the plasma support is EMPTY -- no potential node\n"
					"     lies between the two labels inside abs( z ) <= %g -- so this\n"
					"     is a converged VACUUM and not a plasma. Look at the two label\n"
					"     points, [boundary.electrode] and [boundary.limiter], and at the\n"
					"     profiles' amplitude.\n",
					config->getSource().axialEdge );
			}
		}

		// The deferred one, now that the cause has had its chance.
		if ( axisRefused )
			return ConfigurationError;

		/*
		 * AN ANSWER PAST THE ELEMENT FOLD IS NOT REPORTED. Where an element's
		 * reaction ( 1/R ) dF/dpsi reaches ( k + 1 ) int_dK tau ds/|K|, its
		 * local problem is singular, and the discrete equilibrium Newton
		 * converged to may be a spurious one: GF1's L1 k = 3 at the box
		 * default lands 6.1e-4 from the resolved answer that way, with no
		 * other sign (MEASUREMENTS.md M-560). setTauFollowsReaction() keeps
		 * every element below the criterion, so a run on it is not checked.
		 */
		char const *const spectraWanted = std::getenv( "MEQ_ELEMENT_SPECTRA" );
		bool const spectra = spectraWanted != nullptr && *spectraWanted != '\0';
		bool const followingTau = followingTheta() > 0.0;
		// A DIAGNOSTIC on a following run: the criterion's worst element,
		// which the following tau is meant to keep below one.
		if ( solver->isNonlinear() && followingTau && spectra )
		{
			meq::GradShafranovSolver::ElementFold const fold = solver->elementFold( 1 );
			std::fflush( stdout );
			std::fprintf( stderr, "MEQ_ELEMENT_SPECTRA: following tau, %d of %d elements past c/lambda, the worst "
			              "%.6e", fold.past, fold.elements, fold.worst );
			if ( !fold.worstElements.empty() )
				std::fprintf( stderr, " at ( R, z ) = ( %.4f, %.4f )", fold.worstElements.front().radius,
				              fold.worstElements.front().z );
			std::fprintf( stderr, "\n" );
		}
		if ( solver->isNonlinear() && !followingTau )
		{
			meq::GradShafranovSolver::ElementFold const fold = solver->elementFold();
			// A DIAGNOSTIC: the local blocks of the elements past the criterion,
			// MEQ_ELEMENT_SPECTRA set (GradShafranovSolver::elementLocalSpectra()).
			if ( spectra )
			{
				int const ne = fold.elements;
				meq::GradShafranovSolver::ElementFold const all = solver->elementFold( ne );
				std::vector<int> flagged;
				for ( auto const &e : all.worstElements )
					if ( e.ratio >= 1.0 || flagged.empty() )
						flagged.push_back( e.element );
				std::vector<meq::GradShafranovSolver::LocalSpectrum> const spectra =
					solver->elementLocalSpectra( flagged );
				int schurIndefinite = 0, potentialIndefinite = 0;
				double leastSchur = std::numeric_limits<double>::infinity();
				for ( auto const &s : spectra )
				{
					schurIndefinite += s.schurNegative > 0 ? 1 : 0;
					potentialIndefinite += s.potentialNegative > 0 ? 1 : 0;
					leastSchur = std::min( leastSchur, s.schurLeast/s.schurLargest );
				}
				std::fflush( stdout );
				std::fprintf( stderr, "MEQ_ELEMENT_SPECTRA: %zu elements checked, %d past c/lambda; "
				              "S = Mp + B Mu^-1 B^T indefinite on %d, least lambda_min/|lambda|_max %.6e; "
				              "sym( Mp ) indefinite on %d\n",
				              spectra.size(), fold.past, schurIndefinite, leastSchur, potentialIndefinite );
				std::fprintf( stderr, "MEQ_ELEMENT_SPECTRA:  elem        R         z    c/lambda   S min/max  S neg   Mp min/max Mp neg  <1,G 1>/|K|\n" );
				for ( std::size_t i = 0; i < spectra.size(); ++i )
				{
					auto const &s = spectra[ i ];
					std::fprintf( stderr, "MEQ_ELEMENT_SPECTRA: %5d %9.4f %9.4f %10.4g %11.4e %5d %12.4e %5d %12.4e\n",
					              s.element, s.radius, s.z, all.worstElements[ i ].ratio,
					              s.schurLeast/s.schurLargest, s.schurNegative,
					              s.potentialLeast/s.potentialLargest, s.potentialNegative,
					              s.reactionOnConstant );
				}
			}
			if ( fold.past > 0 )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
					"MEQ: the answer is refused: %d of %d elements are past the element fold\n"
					"     criterion, ( 1/R ) dF/dpsi >= ( k + 1 ) int_dK tau ds/|K|, the worst at\n",
					fold.past, fold.elements );
				for ( auto const &e : fold.worstElements )
					if ( e.ratio >= 1.0 )
						std::fprintf( stderr, "       ( R, z ) = ( %.4f, %.4f ), %.3g times the criterion\n",
						              e.radius, e.z, e.ratio );
				std::fprintf( stderr,
					"     Such an element's local problem is singular, and the equilibrium\n"
					"     converged to may be a SPURIOUS one: GF1 at a fixed tau0 = 3 lands\n"
					"     6.1e-4 from the resolved answer this way (MEASUREMENTS.md M-560).\n"
					"     This run's tau is fixed%s.\n"
					"     [discretisation] TauFollowsReaction = theta raises tau where the\n"
					"     reaction needs it%s\n"
					"     and keeps every element below the criterion: the host's default,\n"
					"     theta = %g, with no Tau key in the file (M-348, M-349). A finer\n"
					"     mesh or a larger Tau also lowers the ratio. Nothing has been\n"
					"     written.\n",
					config->getDiscretisation().tauGiven ? " (the file sets Tau)"
					: deviceGiven ? " (under --device the following tau is not solved)"
					: heldSource() ? " (a held plasma's is)"
					: " (a q-driven run does not take the following tau)",
					heldSource() ? " (not a held plasma's: a larger Tau is its way)," : "",
					meq::DiscretisationConfig::defaultTauFollowsReaction );
				return SolveFailed;
			}
		}

		if ( adapt.enabled )
		{
			std::printf( "\n  the adaptive loop: %s marking at %.2f\n",
			             adapt.strategy == meq::MarkingStrategy::Doerfler
			                 ? "Doerfler" : "maximum", adapt.theta );
			std::printf( "  %6s %8s %8s %8s %6s %12s %5s %12s %8s %12s %8s\n",
			             "cycle", "elem", "trace", "marked", "wide", "eta", "it", "label", "by label",
			             "interior", "one-shot" );
			for ( std::size_t c = 0; c < history.size(); ++c )
			{
				Cycle const &e = history[ c ];
				std::printf( "  %6zu %8d %8d %8d %6d %12.4e %5d %12.4e %8d %12.4e %8d%s\n",
				             c, e.elements, e.traceDofs, e.marked, e.widened,
				             e.eta, e.iterations, e.label, e.labelMarked, e.interiorEstimate, e.oneShotRefined,
				             e.globalised ? ( e.rung[ 0 ] == 'b' ? "  bP->N"
				                                                 : "  P->N" )
				                          : "" );
			}
			if ( deviceGiven && labelDeviceCut + labelHostCut > 0 )
				std::printf( "  label terms on the cut rule: %ld cut elements on the device route, %ld in the "
				             "host loop\n", labelDeviceCut, labelHostCut );
			std::fflush( stdout );
		}

		reportResiduals( solver->newtonResiduals() );

		// THE SOLVED CURRENTS, which an inverse solve has moved off the
		// file's: the set the source or psi_c carries, in [[coils]] order.
		// Under Model = "filament" that set holds no rectangles and the
		// file's currents stand, which is all a filament run can have.
		std::vector<double> solvedCurrents;
		if ( conductorGeometry
		     && conductorGeometry->size() == config->getCoils().coils.size() )
			for ( std::size_t i = 0; i < conductorGeometry->size(); ++i )
				solvedCurrents.push_back( conductorGeometry->coil( i ).current() );
		materialTable = meq::buildMaterialTable( config->getCoils(), solvedCurrents );
		elementRecord = solver->elementMaterials( materialTable );
		reportRegions( *elementRecord );
	}

	solveSeconds = elapsedSince( started ) - setupSeconds;
	solveCpuSeconds = cpuNow() - startedCpu - setupCpuSeconds;

	/*
	 * THE BORDER STEPS HERE AND THE LEG BUDGET AT THE END, WHICH IS A SPLIT
	 * BY WHAT THE READER IS DOING RATHER THAN BY WHAT THE NUMBER IS.
	 *
	 * The step table belongs beside the residual history it explains -- read
	 * together, they say whether a damped step was the direction's fault or
	 * the merit's. The leg budget belongs after the OUTPUT, because it closes
	 * against the wall clock and the output is a sixth of it.
	 *
	 * `GradShafranovSolver::StepProfile` is always on -- the timers cost a
	 * clock read per call and nothing decides whether to take them -- so the
	 * only thing this flag buys is PRINTING it, and the only reason it is a
	 * flag is that the numbers are meaningless on a contended machine and a
	 * default-on report invites them being quoted anyway.
	 */
	if ( wantProfile && solver )
		reportBorderSteps( solver.get() );

	return nextPhase;
}

/// psi* for the solved state, once: what every reading of the answer -- the
/// write phase, Run::sampleAt(), Run::fluxSurfaces() -- samples or traces, and
/// a GridFunction that reads as zero until it is made (ContourTracer's guard).
void meq::Run::Impl::ensurePostProcessed()
{
	if ( solver->isPostProcessed() )
		return;
	double const postStart = elapsedSince( started );
	double const postStartCpu = cpuNow();
	solver->postProcess();
	postSeconds += elapsedSince( started ) - postStart;
	postCpuSeconds += cpuNow() - postStartCpu;
}

/*
 * psi, B_R AND B_Z AT A SAMPLER'S NODES, AS THE .nc HAS THEM: the band between
 * Gamma_h and Gamma continued, psi* with its flux and B with its gradient,
 * psi_c added back under [conductors], and 1 - Delta divided out of B under
 * [source.anisotropy]. The write phase's lattice and
 * Run::sampleAt()'s point set both come through here, so a point at a
 * lattice node's coordinates reads that node's values. @return how many nodes
 * extendOutward() filled.
 */
int meq::Run::Impl::sampleAnswer( meq::GridSampler &sampler, mfem::GridFunction const &field,
                                  std::vector<double> &psi, std::vector<double> &bR,
                                  std::vector<double> &bZ )
{
	// THE SLIVER BETWEEN Gamma_h AND Gamma, which only the curved path has.
	// Omega_h is the union of background elements lying INSIDE Gamma, so
	// Gamma_h is inscribed and there is a band O(h) wide that is inside the
	// plasma and outside the mesh. Left alone it rasterises as NaN and the
	// picture gets a ragged polygonal edge where the boundary is smooth.
	//
	// Filled by extrapolating the element across each boundary face, and
	// ONLY where the node is inside Gamma -- the level set is what stops
	// this painting a band outside the plasma, where the solve claims
	// nothing. Reach 1.0: one face length, which is the O(h) regime the
	// transfer technique is analysed in and no further.
	int extended = 0;
	if ( shape )
	{
		meq::BoundaryShape const *curve = shape.get();
		extended = sampler.extendOutward( 1.0,
			[ curve ]( double radius, double z )
			{
				return curve->levelSet( radius, z ) <= 0.0;
			},
			[ curve ]( double radius, double z )
			{
				// levelSet is the RADIAL gap and is negative inside, so its
				// magnitude is the distance to Gamma along the ray. Not the
				// perpendicular distance, which is smaller -- but the ratio
				// below only needs the two gaps measured the same way as
				// each other, and both are along the ray.
				return -curve->levelSet( radius, z );
			} );
	}

	// NaN outside the domain, which is what the file format documents and
	// what a plotting library will mask for free. A zero there would be a
	// physical claim, and a wrong one.
	double const outside = std::numeric_limits<double>::quiet_NaN();

	// THE FLUX CARRIES THE BAND, which is the payoff for the mixed method
	// showing up somewhere unexpected. q is computed at the SAME order as
	// psi, so continuing psi across the Gamma_h-to-Gamma band as
	// psi( x0 ) + R q( x0 ) . ( p - x0 ) evaluates both fields at a point on
	// the element's own boundary and never outside it. The alternative --
	// evaluating psi_h's polynomial outside its element -- is bounded by
	// nothing, and was measured crossing psi = 0, a value this
	// configuration knows exactly.
	//
	// THE POTENTIAL SAMPLED HERE IS psi*, NOT psi_h: the file reports the
	// better field. The FLUX ARGUMENT STAYS solver->flux(), which is q at
	// degree k, and that pairing is consistent rather than a leftover --
	// psi*'s defining local problem matches its gradient to R q, so R q IS
	// grad psi* to the order psi* is claimed at. Substituting the enriched
	// flux would change nothing the band can resolve and would pair the
	// Taylor step with a field the reconstruction produced rather than with
	// the one it was built from.
	sampler.samplePotentialWithFlux( solver->postProcessedPotential(),
	                                 solver->flux(), psi, outside );

	// AND B GETS THE BAND TOO, WHICH IT DID NOT UNTIL 2026-09-02. It used to
	// go through sampleComponent(), which reads the FOOT on Gamma_h and so
	// left about one node in ten piecewise constant -- O( h ), in the field
	// most readers open this file for, behind a mask saying inside = 1.
	// sampleComponentWithGradient() takes the same Taylor step psi gets,
	// using B's own gradient inside the element.
	//
	// IT IS NOT AS GOOD AS psi's AND THE DIFFERENCE IS STRUCTURAL: psi is
	// continued with a SOLVED variable at full order, B with a
	// DIFFERENTIATED one at k-1, so this is O( h^2 ) at every k rather than
	// the flux's own order. A full order better than what it replaces, and
	// not the same thing. Sampler.hpp says what it would take to beat it.
	sampler.sampleComponentWithGradient( field, 0, bR, outside );
	sampler.sampleComponentWithGradient( field, 1, bZ, outside );

	/*
	 * AND psi_c IS ADDED BACK HERE, WHICH IS WHERE THE SPLIT'S EXACTNESS
	 * SURVIVES INTO AN OUTPUT FILE AND WHERE IT DOES NOT.
	 *
	 * Under `[conductors]` the solver's field is the REMAINDER psi_p, so
	 * everything sampled above is a remainder and the physical flux is
	 * psi_p + psi_c. What divides the four output formats
	 * (docs/conductors.rst, *What the split is exact for, and what it
	 * cannot be*):
	 *
	 *   .nc grid, _surfaces.nc   psi_c is EVALUATED at each node, so the
	 *                            file carries the physical field exactly
	 *   .gf, .vtu                both are the field's own coefficients, and
	 *                            psi_c can only be PROJECTED into the
	 *                            discrete space -- for a filament that is
	 *                            not merely inaccurate but impossible,
	 *                            psi_c being logarithmic at the conductor
	 *
	 * So this grid gets the total and the .gf keeps the remainder, which is
	 * the honest division rather than a gap: a .gf is what a restart reads,
	 * and a restart under the same [conductors] wants the remainder. What
	 * it cannot do is SAY so, which is what CS-6 is for and why the driver
	 * warns on stdout in the meantime.
	 *
	 * A NODE OUTSIDE THE DOMAIN IS LEFT ALONE, NaN AND ALL. `outside` is
	 * NaN and NaN + anything is NaN, so the arithmetic would be harmless --
	 * but psi_c is defined out there and adding it would turn a node the
	 * mask calls absent into one carrying a real number, which is precisely
	 * the "the band looked trustworthy" defect this file records for B.
	 *
	 * B GETS ITS OWN CALL RATHER THAN A RELABELLING OF flux(), because the
	 * grid's first column is on the axis for every half-disc machine and
	 * q = ( 1/R ) grad_bar psi is 0/0 there. meq::ConductorField
	 * ::poloidalField() is the one entry point that takes the limit.
	 */
	if ( conductorField )
		forEachIndex( static_cast<std::size_t>( sampler.nodesZ() )*static_cast<std::size_t>( sampler.nodesR() ),
		              [ & ]( std::size_t node )
		{
			// j*nR + i, R fastest: meq::GridSampler's own layout and the NetCDF
			// file's.
			int const i = static_cast<int>( node % static_cast<std::size_t>( sampler.nodesR() ) );
			int const j = static_cast<int>( node/static_cast<std::size_t>( sampler.nodesR() ) );
			if ( !sampler.located( i, j ) )
				return;
			double const radius = sampler.nodeR( i, j );
			double const z = sampler.nodeZ( i, j );
			psi[ node ] += conductorField->psi( radius, z );
			double dbR = 0.0;
			double dbZ = 0.0;
			conductorField->poloidalField( radius, z, dbR, dbZ );
			bR[ node ] += dbR;
			bZ[ node ] += dbZ;
		} );

	/*
	 * AND 1 - Delta DIVIDED OUT, under [source.anisotropy] (ANISOTROPY-PLAN.md
	 * AN-6f). q is ( 1 - Delta )/R grad psi there, and beside the split the
	 * remainder's q_p and the conductors' exact q_c sum to the total's, so
	 * what is sampled above is ( 1 - Delta ) B, Delta read at the node's own
	 * total psi, and at the B that gives where it reads one. Nothing changes where Delta is zero, which is everywhere
	 * outside the plasma.
	 */
	if ( solver->anisotropy() != nullptr )
		for ( int j = 0; j < sampler.nodesZ(); ++j )
			for ( int i = 0; i < sampler.nodesR(); ++i )
			{
				if ( !sampler.located( i, j ) )
					continue;
				std::size_t const node =
					static_cast<std::size_t>( j )
					*static_cast<std::size_t>( sampler.nodesR() )
					+ static_cast<std::size_t>( i );
				double const delta = meq::anisotropyAtFlux(
					solver->anisotropyPoint( sampler.nodeR( i, j ), sampler.nodeZ( i, j ), psi[ node ] ),
					std::hypot( bR[ node ], bZ[ node ] ) );
				bR[ node ] /= 1.0 - delta;
				bZ[ node ] /= 1.0 - delta;
			}
	// And under a held plasma, whose Delta is its pressure's at the B sought.
	if ( meq::PressureSource const *const held = heldSource() )
		forEachIndex( psi.size(), [ & ]( std::size_t node )
		{
			int const i = static_cast<int>( node % static_cast<std::size_t>( sampler.nodesR() ) );
			int const j = static_cast<int>( node/static_cast<std::size_t>( sampler.nodesR() ) );
			if ( !sampler.located( i, j ) || !solver->elementInPlasma( sampler.elementAt( i, j ) ) )
				return;
			double const weight = held->evaluate( sampler.nodeR( i, j ), sampler.nodeZ( i, j ), psi[ node ],
			                                      std::hypot( bR[ node ], bZ[ node ] ) ).weight;
			bR[ node ] *= weight;
			bZ[ node ] *= weight;
		} );
	return extended;
}

/*
 * UNDER [source.anisotropy], B AT q's NODES. @a field comes in as q relabelled,
 * the remainder's beside a split, and leaves as the field less the conductors':
 * the total q over 1 - Delta, relabelled, less psi_c's. Delta is read at the
 * node's total psi, off psi*. Unchanged to the bit where Delta is zero.
 */
void meq::Run::Impl::divideAnisotropyOut( mfem::GridFunction &field ) const
{
	if ( solver->anisotropy() == nullptr )
		return;
	mfem::FiniteElementSpace const &space = *field.FESpace();
	mfem::GridFunction const &potential = solver->postProcessedPotential();
	potential.HostRead();
	double *const values = field.HostReadWrite();
	forEachIndex( static_cast<std::size_t>( space.GetNE() ), [ & ]( std::size_t element )
	{
		int const e = static_cast<int>( element );
		thread_local mfem::IsoparametricTransformation map;
		thread_local mfem::Array<int> dofs, potentialDofs;
		thread_local mfem::Vector shape, local, point;
		space.GetMesh()->GetElementTransformation( e, &map );
		space.GetElementDofs( e, dofs );
		potential.FESpace()->GetElementDofs( e, potentialDofs );
		potential.GetSubVector( potentialDofs, local );
		mfem::FiniteElement const &richer = *potential.FESpace()->GetFE( e );
		shape.SetSize( richer.GetDof() );
		mfem::IntegrationRule const &nodes = space.GetFE( e )->GetNodes();
		for ( int i = 0; i < nodes.GetNPoints(); ++i )
		{
			map.SetIntPoint( &nodes.IntPoint( i ) );
			map.Transform( nodes.IntPoint( i ), point );
			richer.CalcShape( nodes.IntPoint( i ), shape );
			double psi = shape*local, conductorR = 0.0, conductorZ = 0.0;
			if ( conductorField )
			{
				psi += conductorField->psi( point( 0 ), point( 1 ) );
				conductorField->poloidalField( point( 0 ), point( 1 ), conductorR, conductorZ );
			}
			double &r = values[ space.DofToVDof( dofs[ i ], 0 ) ];
			double &z = values[ space.DofToVDof( dofs[ i ], 1 ) ];
			double const delta = meq::anisotropyAtFlux( solver->anisotropyPoint( point( 0 ), point( 1 ), psi ),
			                                            std::hypot( r + conductorR, z + conductorZ ) );
			double const share = delta/( 1.0 - delta );
			double const moreR = share*( r + conductorR ), moreZ = share*( z + conductorZ );
			r += moreR;
			z += moreZ;
		}
	} );
}

/*
 * THE ( Psi, theta ) FLUX-SURFACE FILE, IN-6, at @a file: the family the write
 * phase extracts, as it writes it, with the provenance it carries. Held as
 * writtenSurfaces, and the family returned, for Run::fluxSurfaces().
 */
meq::FluxSurfaceFamily meq::Run::Impl::extractFamily( meq::FluxFamilyOptions const &options,
                                                      meq::CriticalPoint const &axis )
{
	// On psi~ and q~, the continuous pair (ContourTracer's default): a family
	// that does not jump as one of its nodes crosses an element face
	// (CLAUDE_INVERSION.md, IN-0; MEASUREMENTS.md M-365;
	// MANTA-EQUILIBRIUM-PLAN.md section 4.5).
	meq::ContourTracer tracer( *solver );
	tracer.setTolerance( config->getAccuracy().tracer() );

	// THE BAND, ON THE CURVED PATH ONLY. Omega_h is inscribed in
	// Gamma, so the outermost surfaces of the family are partly
	// outside the mesh; BandExtension::TransferLift continues the
	// field along the same transfer paths the solve imposed its
	// boundary condition through. Measured at k+2 against the flux
	// Taylor step's second order -- see FluxSurfaces.hpp -- and it
	// is what lets the outer cut sit anywhere near Gamma at all.
	// Every node it answers for is marked, per node, in the file.
	//
	// AND THE q-DRIVEN LOOP NEEDS IT AS MUCH AS THE FILE DOES: traced
	// without it, every family of a curved fixed boundary fails at its
	// outer surfaces, so every map evaluation of the loop is refused and
	// the outer Jacobian comes back exactly zero (M-353).
	if ( gammaHMarker && path )
		tracer.setBandExtension( meq::BandExtension::TransferLift,
		                         *gammaHMarker, path.get() );
	// Labelled by the solve's psi_ax where it has one, else by psi~ at the
	// located axis (meq::labelledAxis(), MEASUREMENTS.md M-371).
	return meq::extractFluxSurfaces( tracer, meq::labelledAxis( *solver, tracer, axis ),
	                                 solver->psiBoundary(), options );
}

meq::FluxSurfaceFamily meq::Run::Impl::extractFamily( meq::FluxFamilyOptions const &options )
{
	return extractFamily( options, meq::solvedAxis( *solver ) );
}

meq::FluxSurfaceFamily meq::Run::Impl::writeFluxSurfaces( std::string const &file )
{
	meq::OutputConfig const &output = config->getOutput();

	meq::CriticalPoint const axis = meq::solvedAxis( *solver );

	meq::FluxFamilyOptions options;
	options.surfaces =
		static_cast<std::size_t>( output.fluxSurfaceCount );
	options.angles =
		static_cast<std::size_t>( output.fluxAngleCount );
	options.innerCut = output.fluxInnerCut;
	options.outerCut = output.fluxOuterCut;

	/*
	 * g( psi ) FOR THE SAFETY FACTOR COLUMN, AND ONLY THE DRIVEN
	 * PATH CAN SUPPLY IT.
	 *
	 * A meq::Source carries g g' and not g, so recovering
	 * g = sqrt( g_edge^2 + 2 int g g' dPsi ) from a PRESCRIBED
	 * field needs a constant of integration that no [ source ] key
	 * supplies. There, the column is correctly absent: writing
	 * zeroes would be indistinguishable from a machine with no
	 * toroidal field, and the file says which by not having the
	 * variable at all.
	 *
	 * [ source ] SafetyFactorFile is the exception, and it is the
	 * run that needs the column most: the loop solves for g^2's
	 * values at its knots, so g IS known here -- and
	 * without this a run whose whole purpose is to reach a target q
	 * could not show the q it reached.
	 *
	 * TWO CONVENTIONS MEET HERE AND THEY POINT OPPOSITE WAYS.
	 * meq::extractFluxSurfaces calls this with the RAW psi, and the
	 * spline is in the SOURCE's Psi (meq::ToroidalFieldSpline). meq::
	 * normalisedFlux is zero on the axis and the source's Psi is
	 * one there, so a lambda that reached for the family's label
	 * would evaluate g^2 reversed and report a q that is smooth,
	 * plausible and wrong.
	 */
	double const psiAxisValue = axis.psi;
	double const psiBoundaryValue = solver->psiBoundary();
	if ( toroidalField && toroidalDriven && psiAxisValue != psiBoundaryValue )
	{
		std::shared_ptr<meq::ToroidalFieldSpline const> const gSquared = toroidalField;
		auto atSourcePsi = [ gSquared ]( double sourcePsi )
		{
			return ( *gSquared )( sourcePsi );
		};

		/*
		 * g^2 MUST BE POSITIVE ACROSS THE RANGE THE COLUMN WILL BE
		 * EVALUATED AT, and nothing guarantees it outside the knots,
		 * where the spline's end cubics are continued: the loop admits
		 * only splines positive on [ 0, 1 ], and the check here is
		 * that promise read back. sqrt() of a negative is a NaN in a file whose only
		 * per-node mask is about the band, so the column would be
		 * unreadable in a way nothing announces.
		 *
		 * Checked over the source's Psi on the family's own cut,
		 * which is 1 - [ innerCut, outerCut ] reversed. A failure
		 * leaves the variable ABSENT -- the same signal as a
		 * prescribed-field run -- and says so on stdout, because
		 * absent-and-explained is better than present-and-NaN.
		 */
		double const fromPsi = 1.0 - options.outerCut;
		double const toPsi = 1.0 - options.innerCut;
		bool positive = true;
		for ( int sample = 0; sample <= 64; ++sample )
		{
			double const at = fromPsi
				+ ( toPsi - fromPsi )*sample/64.0;
			if ( !( atSourcePsi( at ) > 0.0 ) )
				positive = false;
		}

		if ( positive )
			options.toroidalField =
				[ atSourcePsi, psiAxisValue, psiBoundaryValue ]
				( double psi )
				{
					return std::sqrt( atSourcePsi(
						( psi - psiBoundaryValue )
						/( psiAxisValue - psiBoundaryValue ) ) );
				};
		else
			std::printf(
				"MEQ: warning: the solved g^2 is not positive across\n"
				"     Psi in [ %.3f, %.3f ], so g = sqrt( g^2 ) is\n"
				"     not real there and the safety factor is left\n"
				"     OUT of %s rather than written as NaN. g^2 at\n"
				"     the loop's knots is still in the file.\n",
				fromPsi, toPsi,
				file.c_str() );
	}

	meq::FluxSurfaceFamily const family = extractFamily( options, axis );

	meq::FluxGridWriter surfaces( file,
	                              family );
	surfaces.attribute( "title", "MEQ flux-surface geometry" );
	surfaces.attribute( "meq_version", version );
	surfaces.attribute( "meq_precision", meq::realPrecision() );
	surfaces.attribute( "meq_device_backends",
	                    meq::deviceBackends() );
	surfaces.attribute( "config_file", argument );
	surfaces.attribute( "source_type",
	                    sourceTypeName( config->getSource().type ) );
	surfaces.attribute( "polynomial_degree",
	                    config->getDiscretisation().polynomialDegree );
	// The pair the rays rooted and weighted by: psi~ and q~, interpolated
	// continuously from psi*, psihat and q* (ContinuousField.hpp), with psi_ax
	// read on psi~ at the located axis.
	surfaces.attribute( "potential", "continuous" );

	/*
	 * WHICH MACHINE, FOR THE SAME REASON THE GRID SAYS SO, AND ONE
	 * MORE THAT IS THIS FILE'S OWN.
	 *
	 * The surfaces are level sets of the PHYSICAL flux under either
	 * route -- meq::ContourTracer takes the solver's conductors and
	 * shifts at its seam -- so, exactly as for the grid, what
	 * changes between the models is the machine and not the meaning
	 * of a variable. A file must say which model produced it.
	 */
	if ( conductorField )
	{
		surfaces.attribute( "coils",
			static_cast<int>( conductorField->size() ) );
		surfaces.attribute( "coil_current",
		                    conductorField->totalCurrent() );
		surfaces.attribute( "conductor_model",
			config->getConductors().model
				== meq::ConductorModel::Filament
			? "filament" : "subtracted" );
	}
	surfaces.attribute( "band_extension",
	                    gammaHMarker && path ? "transfer lift"
	                                         : "none (fitted)" );

	/*
	 * AND THE SAFETY FACTOR COLUMN SAYS WHERE ITS g CAME FROM.
	 *
	 * `safety_factor` is `V' g < R^-2 >/4 pi^2`, so it is only as
	 * good as `g`, and on this route `g` is a FITTED polynomial
	 * that the run solved for rather than anything given. A reader
	 * differencing two files has to be able to tell that apart from
	 * a prescribed field, which is what these three say -- the same
	 * three the ( R, Z ) grid carries, for the same reason.
	 */
	if ( toroidalField && toroidalDriven )
	{
		surfaces.attribute( "toroidal_field_driven", 1 );
		surfaces.attribute( "g_squared_knots", spaced( toroidalField->labels() ) );
		surfaces.attribute( "g_squared", spaced( toroidalField->values() ) );
		surfaces.attribute( "safety_factor_target",
		                    config->getSource().getMHD()
		                        .safetyFactorFile );
	}
	surfaces.close();
	writtenSurfaces = std::make_shared<meq::Dataset const>( surfaces.dataset() );
	writtenFamily = std::make_shared<meq::FluxSurfaceFamily const>( family );
	return family;
}

/*
 * THE SESSION'S OPEN FIELD LINES: the band's family (bandFamily()) at the
 * lines and counts the session decided, and at the file's [output] Mirror*
 * keys where it has not. The first state's lines and counts are frozen into
 * mirrorDecisions, so that every state the session serves is read off a band
 * of the same discretisation.
 */
meq::MirrorGeometry meq::Run::Impl::bandMirror()
{
	meq::OutputConfig const &output = config->getOutput();
	meq::SourceConfig const &source = config->getSource();

	// B IS THE POLOIDAL FIELD, AND IT IS THE FIELD ONLY AT g = 0: with a
	// toroidal field | grad psi | is not R B, V' is not 2 pi int dl/B, and
	// the mirror ratio would need a g no [source] key gives.
	bool toroidal = toroidalDriven != nullptr;
	if ( source.type == meq::SourceType::Rotating )
		toroidal = toroidal || source.getRotating().ggPrime != 0.0
		           || !source.getRotating().ggPrimeFile.empty();
	if ( source.type == meq::SourceType::MHD )
		toroidal = toroidal || !source.getMHD().ggPrimeFile.empty()
		           || !source.getMHD().safetyFactorFile.empty();
	if ( toroidal )
		throw std::runtime_error( "a mirror's field-line geometry reads B as the poloidal field, "
		                          "which it is only at g = 0, and this run has a toroidal field "
		                          "(a GGPrime or a SafetyFactorFile)" );

	std::size_t const psiNodes = mirrorDecisions.bandPsiNodes != 0
		? mirrorDecisions.bandPsiNodes : static_cast<std::size_t>( output.mirrorBandPsiNodes );
	std::size_t const sigmaNodes = mirrorDecisions.bandSigmaNodes != 0
		? mirrorDecisions.bandSigmaNodes : static_cast<std::size_t>( output.mirrorBandSigmaNodes );
	meq::MirrorGeometry family = bandFamily( mirrorDecisions.lines, psiNodes, sigmaNodes,
	                                         mirrorDecisions.bandSigmaDomains, mirrorDecisions.nodes );
	if ( !mirrorDecisions.complete() )
	{
		// THE FIRST STATE'S COUNTS ARE THE LADDER'S, and the band served is
		// the one solved AT them, as every later state's is, not the ladder's
		// own answer (the two Newton paths end a few round-offs apart).
		//
		// WHAT A BAND IS A FUNCTION OF. Exactly, of the state and the
		// decisions, under an exact restart (the band comes back with its
		// snapshot, Impl::resolve()) and under [solver]
		// TraceSolverReproducible (every band the dense Newton's from the
		// rays, bandFamily()). Otherwise to round-off of the band's stop:
		// Newton-Krylov starts from, and is preconditioned by, the last
		// state's band, and it stops where the dense Newton does, at
		// round-off of the extent (solveInverseBand()), so the lines carry
		// a history dependence at that level and no more.
		std::vector<double> outputLines = std::move( mirrorDecisions.outputLines );
		mirrorDecisions = family.decisions();
		mirrorDecisions.outputLines = std::move( outputLines );
		solvedBand.reset();
		family = bandFamily( mirrorDecisions.lines, mirrorDecisions.bandPsiNodes,
		                     mirrorDecisions.bandSigmaNodes, mirrorDecisions.bandSigmaDomains,
		                     mirrorDecisions.nodes );
	}
	return family;
}

/*
 * A BOX MIRROR'S _surfaces.nc, PY-5: its open field lines on the whole
 * plasma, psi_N in [ 0, 1 ], read off the band solved as a field-aligned inverse
 * equilibrium (bandFamily(), INVERSE-EQUILIBRIUM-PLAN.md), from the solve's
 * two labels.
 */
meq::MirrorGeometry meq::Run::Impl::writeMirrorSurfaces( std::string const &file )
{
	meq::SourceConfig const &source = config->getSource();

	meq::MirrorGeometry const family = bandMirror();

	meq::MirrorGeometryWriter surfaces( file, family );
	surfaces.attribute( "title", "MEQ flux-surface geometry" );
	surfaces.attribute( "meq_version", version );
	surfaces.attribute( "meq_precision", meq::realPrecision() );
	surfaces.attribute( "meq_device_backends", meq::deviceBackends() );
	surfaces.attribute( "config_file", argument );
	surfaces.attribute( "source_type", sourceTypeName( source.type ) );
	surfaces.attribute( "polynomial_degree", config->getDiscretisation().polynomialDegree );
	surfaces.attribute( "potential", "continuous" );
	if ( conductorField )
	{
		surfaces.attribute( "coils", static_cast<int>( conductorField->size() ) );
		surfaces.attribute( "coil_current", conductorField->totalCurrent() );
		surfaces.attribute( "conductor_model",
		                    config->getConductors().model == meq::ConductorModel::Filament
		                        ? "filament" : "subtracted" );
	}
	surfaces.close();
	writtenSurfaces = std::make_shared<meq::Dataset const>( surfaces.dataset() );
	writtenMirror = std::make_shared<meq::MirrorGeometry const>( family );
	return family;
}

meq::Run::InverseBandResult meq::Run::inverseBand( InverseBandRequest const &request )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::inverseBand(): there is no solved state" );
	if ( !impl->config->getSource().supportIsBox() )
		throw std::logic_error( "meq::Run::inverseBand(): the band is a box mirror's, and this support "
		                        "is not a box" );
	return impl->inverseBand( request );
}

namespace
{
	/// B from q~, the continuous flux, on q~'s own space: the field the
	/// band's family reads (the user, 2026-11-26).
	std::shared_ptr<mfem::GridFunction> continuousPoloidal( mfem::GridFunction const &qTilde )
	{
		auto out = std::make_shared<mfem::GridFunction>( const_cast<mfem::FiniteElementSpace *>( qTilde.FESpace() ) );
		meq::poloidalField( qTilde, *out );
		return out;
	}
}

meq::Run::MirrorState meq::Run::mirrorState() const
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::mirrorState(): there is no solved state" );
	MirrorState out;
	mfem::Vector const &state = impl->solver->state();
	state.HostRead();
	out.state.assign( state.GetData(), state.GetData() + state.Size() );
	out.psiInner = impl->solver->psiAxis();
	out.psiBoundary = impl->solver->psiBoundary();
	out.gaugeCrossings = impl->solver->midplaneGaugeCrossings();
	return out;
}

meq::InverseBandFamilyTangent const &meq::Run::mirrorFamilyTangent()
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::mirrorFamilyTangent(): there is no solved state" );
	if ( !impl->config->getSource().supportIsBox() )
		throw std::logic_error( "meq::Run::mirrorFamilyTangent(): the family is a box mirror's" );
	if ( impl->heldInForce )
		throw std::runtime_error( "meq::Run::mirrorFamilyTangent(): this state is a held plasma's (SessionInput::held), "
		                          "whose lines have no tangent yet (ANISOTROPY-PLAN.md AN-7)" );
	if ( impl->solver->anisotropy() != nullptr )
		throw std::runtime_error( "meq::Run::mirrorFamilyTangent(): this run's operator carries [source.anisotropy]'s "
		                          "1 - Delta, and its lines have no tangent" );
	Impl &m = *impl;
	meq::MirrorGeometry const family = m.bandMirror();
	if ( m.familyTangent && m.familyTangentBand == m.solvedBand )
		return *m.familyTangent;
	meq::Run::InverseBandResult const &band = *m.solvedBand;
	if ( !band.problem )
		throw std::logic_error( "meq::Run::mirrorFamilyTangent(): the band kept no problem" );
	// A TANGENT ON A NEWTON-KRYLOV BAND REFACTORISES, ON DEMAND: its kept
	// factors are another state's, and the tangent wants the answer's. One
	// dense LU, here and nowhere else; the next state's band is then
	// preconditioned by it.
	if ( !band.solution.factorsAtAnswer )
	{
		meq::InverseBandOptions refactor = meq::fieldBandOptions( {} );
		double const refactorStart = elapsedSince( m.started );
		meq::refactorInverseBand( *band.problem, band.solution, refactor );
		m.bandSolveSeconds += elapsedSince( m.started ) - refactorStart;
	}
	std::shared_ptr<mfem::GridFunction const> const poloidal = continuousPoloidal( m.solver->continuousFlux() );
	meq::BandFamilyOptions const options = m.familyOptions( m.mirrorDecisions.lines, m.mirrorDecisions.nodes,
	                                                        poloidal );
	double const tangentStart = elapsedSince( m.started );
	double const tangentStartCpu = cpuNow();
	m.familyTangent = std::make_shared<meq::InverseBandFamilyTangent const>( *band.problem, band.solution, family,
	                                                                        band.ends, options, options.gradient );
	m.bandTangentSeconds += elapsedSince( m.started ) - tangentStart;
	m.bandTangentCpuSeconds += cpuNow() - tangentStartCpu;
	m.familyTangentBand = m.solvedBand;
	return *m.familyTangent;
}

namespace
{
	/// A Run's table direction as the solver's: one direction over the
	/// slots' entries, laid out by tableEntryOffsets().
	std::vector<double> solverDirection( std::vector<meq::SplineProfile const *> const &tables,
	                                     std::vector<meq::Run::TableDirection> const &direction )
	{
		std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( tables );
		std::vector<double> out( offsets.back(), 0.0 );
		for ( std::size_t t = 0; t < direction.size(); ++t )
		{
			if ( direction[ t ].entries.size() != offsets[ t + 1 ] - offsets[ t ] )
				throw std::invalid_argument( "meq::Run: the direction for \"" + direction[ t ].slot + "\" has "
				                             + std::to_string( direction[ t ].entries.size() ) + " entries, where "
				                             "its table has " + std::to_string( offsets[ t + 1 ] - offsets[ t ] ) );
			std::copy( direction[ t ].entries.begin(), direction[ t ].entries.end(),
			           out.begin() + static_cast<std::ptrdiff_t>( offsets[ t ] ) );
		}
		return out;
	}

	std::vector<std::string> slotsOf( std::vector<meq::Run::TableDirection> const &direction )
	{
		std::vector<std::string> out;
		for ( meq::Run::TableDirection const &one : direction )
			out.push_back( one.slot );
		return out;
	}
}

meq::Run::MirrorDataDirection meq::Run::mirrorDataDirection( MirrorState const &direction,
                                                             std::vector<TableDirection> const &tables )
{
	mirrorFamilyTangent();
	meq::GradShafranovSolver::ContentDirection inputs;
	if ( !tables.empty() )
	{
		inputs.tables = impl->slotSplines( slotsOf( tables ) );
		inputs.tableDirection = solverDirection( inputs.tables, tables );
	}
	return impl->dataDirection( direction, inputs );
}

meq::Run::MirrorDataDirection meq::Run::Impl::dataDirection( MirrorState const &direction,
                                                             meq::GradShafranovSolver::ContentDirection const &inputs )
{
	meq::InverseBandFamilyTangent const &tangent = *familyTangent;
	meq::GradShafranovSolver &solver = *this->solver;
	int const total = solver.state().Size();
	if ( direction.state.size() != static_cast<std::size_t>( total ) )
		throw std::invalid_argument( "meq::Run::mirrorDataDirection(): the direction has "
		                             + std::to_string( direction.state.size() ) + " state entries, where the "
		                             "state has " + std::to_string( total ) );
	std::vector<double> const &crossings = solver.midplaneGaugeCrossings();
	bool const gaugeMoves = std::any_of( direction.gaugeCrossings.begin(), direction.gaugeCrossings.end(),
	                                     []( double d ) { return d != 0.0; } );
	if ( !direction.gaugeCrossings.empty() && direction.gaugeCrossings.size() != crossings.size() )
		throw std::invalid_argument( "meq::Run::mirrorDataDirection(): the direction has "
		                             + std::to_string( direction.gaugeCrossings.size() ) + " gauge knots, where "
		                             "the solve has " + std::to_string( crossings.size() ) );
	mfem::Vector dx( total );
	for ( int i = 0; i < total; ++i )
		dx( i ) = direction.state[ static_cast<std::size_t>( i ) ];

	/*
	 * MC-7: THE CONTENT UNKNOWNS' MOTION, where the source is a content one:
	 * the rows held, du = -A^-1 ( B dx + the borders' + the inputs' ), so F
	 * moves with them wherever the family reads F -- at the band's source
	 * nodes and, under a following tau, in the reconstruction's tau.
	 */
	meq::ContentSource const *const content = solver.contentSource();
	std::vector<double> contentEntries;
	meq::GradShafranovSolver::ContentProfiles unknownDirection;
	if ( content != nullptr )
	{
		contentEntries = solver.contentEntriesDirection( solver.state(), dx, direction.psiInner,
		                                                 direction.psiBoundary, direction.gaugeCrossings, inputs );
		unknownDirection = solver.contentUnknownProfiles( contentEntries );
	}
	else if ( !inputs.contents.empty() || !inputs.angularMomentum.empty() )
		throw std::invalid_argument( "meq::Run::mirrorDataDirection(): contents are a content-driven session's "
		                             "inputs, and this run is not one" );

	// The source's motion beside the state, which a reaction-following tau
	// reads: the labels' and the gauge knots', the tables', the unknowns'.
	meq::GradShafranovSolver::SourceMotion const labelMotion =
		solver.tangentSourceMotion( direction.psiInner, direction.psiBoundary, nullptr, direction.gaugeCrossings );
	meq::GradShafranovSolver::SourceMotion const inputMotion = solver.inputSourceMotion( inputs, contentEntries );
	meq::GradShafranovSolver::SourceMotion motion;
	if ( labelMotion || inputMotion )
		motion = [ labelMotion, inputMotion ]( double radius, double z, double psi )
		{
			return ( labelMotion ? labelMotion( radius, z, psi ) : 0.0 )
			       + ( inputMotion ? inputMotion( radius, z, psi ) : 0.0 );
		};

	// psi* and q* of the direction, the reconstruction's tangent; psi~ by
	// the interpolant, with the direction's trace.
	mfem::GridFunction psiStar( solver.postProcessedPotential() ), qStar( solver.postProcessedFlux() );
	solver.reconstructFields( dx, psiStar, qStar, motion );
	int const fluxSize = solver.flux().Size(), potentialSize = solver.potential().Size();
	mfem::GridFunction trace( solver.trace() );
	for ( int i = 0; i < trace.Size(); ++i )
		trace( i ) = dx( fluxSize + potentialSize + i );
	meq::ContinuousFields const continuous = solver.continuousInterpolant().apply( psiStar, qStar, trace );

	meq::Run::InverseBandResult const &band = *familyTangentBand;
	meq::InverseBandSolution const &solution = band.solution;
	std::size_t const ns = solution.sigmaAxis.size();
	meq::Run::MirrorDataDirection out;

	// The boundary flux's direction at the flux nodes: psi~'s; psi_c holds.
	{
		std::vector<double> radius, z, psi, dR, dZ;
		for ( std::size_t node : meq::inverseBandFluxNodes( solution ) )
		{
			radius.push_back( solution.radius[ node ] );
			z.push_back( solution.z[ node ] );
		}
		meq::inverseBandFlux( *continuous.potential, nullptr )( radius, z, psi, dR, dZ );
		out.data.flux = psi;
	}

	// F's direction at the source nodes, at each node's own psi: the labels'
	// normalisation derivatives and the gauge's crossing derivatives
	// ( dF/dW phi_k + dF/dW' phi_k' ) R_0k dR_0k, as the bordered Newton's
	// columns read them (assembleGaugeColumns()); the tables', the unknowns'.
	{
		meq::NormalisedSource const &source = *normalised;
		double const axis = source.normalisation(), boundary = source.boundaryNormalisation();
		std::size_t const knots = crossings.size();
		std::unique_ptr<meq::CardinalSpline const> basis;
		if ( gaugeMoves )
			basis = std::make_unique<meq::CardinalSpline const>( solver.midplaneGaugeLower(), solver.midplaneGaugeUpper(), knots );
		std::vector<double> phi( knots ), phiPrime( knots );
		std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( inputs.tables );
		bool const tablesMove = std::any_of( inputs.tableDirection.begin(), inputs.tableDirection.end(),
		                                     []( double d ) { return d != 0.0; } );
		std::vector<meq::TableDerivative> local;
		for ( std::size_t node : meq::inverseBandSourceNodes( solution ) )
		{
			double const radius = solution.radius[ node ], z = solution.z[ node ];
			double const psi = solution.psiAxis.nodes[ node/ns ];
			double dFdAxis = 0.0, dFdBoundary = 0.0;
			source.normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis, dFdBoundary );
			double change = dFdAxis*direction.psiInner + dFdBoundary*direction.psiBoundary;
			if ( gaugeMoves )
			{
				double dFdW = 0.0, dFdWPrime = 0.0;
				if ( !source.crossingDerivativesInsidePlasma( radius, z, psi, dFdW, dFdWPrime ) )
					throw std::logic_error( "meq::Run::mirrorDataDirection(): the source gives no crossing "
					                        "derivatives for the gauge's motion" );
				basis->basis( ( psi - boundary )/( axis - boundary ), phi.data(), phiPrime.data(), nullptr );
				for ( std::size_t k = 0; k < knots; ++k )
					change += ( dFdW*phi[ k ] + dFdWPrime*phiPrime[ k ] )*crossings[ k ]
					          *direction.gaugeCrossings[ k ];
			}
			// The tables' own motion of F, at fixed psi and labels.
			if ( tablesMove )
			{
				if ( !source.tableDerivativesInsidePlasma( radius, z, psi, inputs.tables, local ) )
					throw std::logic_error( "meq::Run::mirrorDataDirection(): the source gives no table "
					                        "derivatives inside the plasma" );
				for ( meq::TableDerivative const &one : local )
					change += one.value*inputs.tableDirection[ offsets[ one.table ] + one.entry ];
			}
			// The content unknowns', at the node's Psi.
			if ( content != nullptr )
			{
				double const x = ( psi - boundary )/( axis - boundary );
				std::array<double, 2*meq::maxSpecies> dN{};
				std::array<double, 2> dOmega{};
				content->unknownDerivatives( radius, z, psi, dN.data(), dOmega.data() );
				for ( std::size_t b = 0; b < unknownDirection.prefactors.size(); ++b )
					change += dN[ 2*b ]*( *unknownDirection.prefactors[ b ] )( x )
					          + dN[ 2*b + 1 ]*unknownDirection.prefactors[ b ]->prime( x );
				change += dOmega[ 0 ]*( *unknownDirection.rotation )( x )
				          + dOmega[ 1 ]*unknownDirection.rotation->prime( x );
			}
			out.data.source.push_back( change );
		}
	}

	// The band's levels ride the labels.
	double const alpha = band.bandEdge;
	out.data.psiInner = ( 1.0 - alpha )*direction.psiInner + alpha*direction.psiBoundary;
	out.data.psiOuter = alpha*direction.psiInner + ( 1.0 - alpha )*direction.psiBoundary;

	// q~'s direction as B, at the tangent's read points; the coils hold.
	std::shared_ptr<mfem::GridFunction const> const poloidal = continuousPoloidal( *continuous.flux );
	sampleField( tangent.readRadius(), tangent.readZ(), *poloidal, false, out.bR, out.bZ );
	// Its gradient there, for E'' of the nodes' dB/dpsi.
	sampleFieldGradient( tangent.readRadius(), tangent.readZ(), *poloidal, false, out.gradient.bRR,
	                     out.gradient.bRZ, out.gradient.bZR, out.gradient.bZZ );
	return out;
}

meq::MirrorGeometry meq::Run::mirrorFamilyOfState( MirrorState const &state )
{
	mirrorFamilyTangent();   // the base band, its decisions and counts
	Impl &m = *impl;
	meq::GradShafranovSolver &solver = *m.solver;
	int const total = solver.state().Size();
	if ( state.state.size() != static_cast<std::size_t>( total ) )
		throw std::invalid_argument( "meq::Run::mirrorFamilyOfState(): the state is not this solver's" );
	std::vector<double> const &solvedCrossings = solver.midplaneGaugeCrossings();
	if ( state.gaugeCrossings.size() != solvedCrossings.size() )
		throw std::invalid_argument( "meq::Run::mirrorFamilyOfState(): the gauge's knots are not the solve's" );
	meq::NormalisedSource &source = *m.normalised;
	std::shared_ptr<meq::CardinalSpline const> const basis = solvedCrossings.empty()
		? nullptr : std::make_shared<meq::CardinalSpline const>( solver.midplaneGaugeLower(), solver.midplaneGaugeUpper(), solvedCrossings.size() );

	// The source at the state's labels and crossing for the read, restored
	// after however it ends.
	double const solvedAxis = solver.psiAxis(), solvedBoundary = solver.psiBoundary();
	// A content source's N with them: re-solved at the state's own labels,
	// crossing and state, as a residual there reads it, and at the solved
	// state's after.
	struct Restore
	{
		meq::NormalisedSource &source;
		double axis, boundary;
		std::shared_ptr<meq::CardinalSpline const> basis;
		std::vector<double> crossings;
		meq::GradShafranovSolver &solver;
		mfem::Vector solved;
		~Restore()
		{
			source.setNormalisation( axis, boundary );
			if ( basis )
				source.setMidplaneCrossing( meq::crossingThroughKnots( basis, crossings ) );
			try
			{
				solver.refreshContentAt( solved );
			}
			catch ( ... )
			{
				// The solved state's N was solved before; a destructor throws nothing.
			}
		}
	} const restore{ source, solvedAxis, solvedBoundary, basis, solvedCrossings, solver, solver.state() };
	source.setNormalisation( state.psiInner, state.psiBoundary );
	if ( basis )
		source.setMidplaneCrossing( meq::crossingThroughKnots( basis, state.gaugeCrossings ) );

	// psi* and q* of the state, psi~ and q~ by the interpolant, B from q~.
	mfem::Vector x( total );
	for ( int i = 0; i < total; ++i )
		x( i ) = state.state[ static_cast<std::size_t>( i ) ];
	mfem::GridFunction psiStar( solver.postProcessedPotential() ), qStar( solver.postProcessedFlux() );
	solver.refreshContentAt( x );
	solver.reconstructState( x, psiStar, qStar, nullptr );
	int const fluxSize = solver.flux().Size(), potentialSize = solver.potential().Size();
	mfem::GridFunction trace( solver.trace() );
	for ( int i = 0; i < trace.Size(); ++i )
		trace( i ) = x( fluxSize + potentialSize + i );
	meq::ContinuousFields const continuous = solver.continuousInterpolant().apply( psiStar, qStar, trace );
	std::shared_ptr<mfem::GridFunction const> const poloidal = continuousPoloidal( *continuous.flux );

	// The band at the base's counts from the base's answer, and the family.
	meq::Run::InverseBandResult const &base = *m.familyTangentBand;
	meq::BandEnds ends;
	meq::BandWarmStartOptions rays;
	rays.radiusHigh = 1.0;   // unused: the Newton starts from the base's answer
	meq::InverseBandProblem const problem =
		m.bandProblemOf( base.bandEdge, ends, rays, state.psiInner, state.psiBoundary,
		                 meq::inverseBandFlux( *continuous.potential, solver.conductorField() ) );
	meq::InverseBandOptions requested;
	requested.psiNodes = base.solution.psiAxis.size();
	requested.sigmaDomains = base.solution.sigmaAxis.interfaces.size() + 1;
	requested.sigmaNodes = base.solution.sigmaAxis.size()/requested.sigmaDomains;
	requested.accuracyTarget = m.config->getAccuracy().target;
	requested.stepTolerance = m.config->getAccuracy().bandStep();
	meq::InverseBandSolution const solution =
		meq::solveInverseBand( problem, meq::fieldBandOptions( requested ), base.solution.radius, base.solution.z );
	meq::BandFamilyOptions const options = m.familyOptions( m.mirrorDecisions.lines, m.mirrorDecisions.nodes,
	                                                        poloidal );
	return meq::inverseBandFamily( solution, state.psiInner, state.psiBoundary, base.bandEdge,
	                               m.config->getSource().axialEdge, base.innerVolumeOffset, base.ends, options );
}

std::vector<meq::SplineProfile const *> meq::Run::Impl::slotSplines( std::vector<std::string> const &slots ) const
{
	if ( heldInForce )
		throw std::logic_error( "meq::Run: this state is a held plasma's (SessionInput::held), whose source reads no "
		                        "table and which has no response yet (ANISOTROPY-PLAN.md AN-7)" );
	std::vector<meq::SplineProfile const *> out;
	for ( std::string const &slot : slots )
	{
		auto const found = slotTables.find( slot );
		if ( found == slotTables.end() || !found->second )
			throw std::invalid_argument( "meq::Run: no table fills the slot \"" + slot + "\"" );
		out.push_back( found->second.get() );
	}
	return out;
}

std::vector<double> meq::Run::tableEntries( std::string const &slot ) const
{
	return impl->slotSplines( { slot } ).front()->entries();
}

std::vector<double> meq::Run::tableDerivative( std::vector<TableDirection> const &direction )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::tableDerivative(): there is no solved state" );
	std::vector<meq::SplineProfile const *> const tables = impl->slotSplines( slotsOf( direction ) );
	std::vector<mfem::Vector> columns;
	impl->solver->applyTableDerivative( impl->solver->state(), tables, { solverDirection( tables, direction ) },
	                                    columns );
	mfem::real_t const *const data = columns.front().HostRead();
	return std::vector<double>( data, data + columns.front().Size() );
}

std::vector<std::vector<double>> meq::Run::tableDerivativeTranspose( std::vector<std::string> const &slots,
                                                                     std::vector<double> const &weights )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::tableDerivativeTranspose(): there is no solved state" );
	std::vector<meq::SplineProfile const *> const tables = impl->slotSplines( slots );
	mfem::Vector w( static_cast<int>( weights.size() ) );
	for ( std::size_t i = 0; i < weights.size(); ++i )
		w( static_cast<int>( i ) ) = weights[ i ];
	std::vector<double> flat;
	impl->solver->applyTableDerivativeTranspose( impl->solver->state(), tables, w, flat );
	std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( tables );
	std::vector<std::vector<double>> out;
	for ( std::size_t t = 0; t < tables.size(); ++t )
		out.emplace_back( flat.begin() + static_cast<std::ptrdiff_t>( offsets[ t ] ),
		                  flat.begin() + static_cast<std::ptrdiff_t>( offsets[ t + 1 ] ) );
	return out;
}

meq::Run::MirrorState meq::Run::stateResponse( std::vector<TableDirection> const &direction )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::stateResponse(): there is no solved state" );
	meq::GradShafranovSolver &solver = *impl->solver;
	std::vector<meq::SplineProfile const *> const tables = impl->slotSplines( slotsOf( direction ) );
	mfem::Vector const state = solver.state();
	std::vector<mfem::Vector> columns;
	solver.applyTableDerivative( state, tables, { solverDirection( tables, direction ) }, columns );
	// A table reaches no border row, the axis's constraint included.
	solver.linearise( state );
	mfem::Vector dx;
	std::vector<double> ds;
	solver.linearisedTangent( columns.front(), {}, nullptr, dx, ds );
	meq::GradShafranovSolver::LinearisedBorders const layout = solver.linearisedLayout();
	MirrorState out;
	mfem::real_t const *const data = dx.HostRead();
	out.state.assign( data, data + dx.Size() );
	if ( layout.axis >= 0 )
		out.psiInner = ds[ static_cast<std::size_t>( layout.axis ) ];
	if ( layout.boundary >= 0 )
		out.psiBoundary = ds[ static_cast<std::size_t>( layout.boundary ) ];
	for ( int k = 0; k < layout.gaugeKnots; ++k )
		out.gaugeCrossings.push_back( ds[ static_cast<std::size_t>( layout.firstGauge + k ) ] );
	return out;
}

meq::GradShafranovSolver::ContentDirection meq::Run::Impl::inputDirectionOf(
	meq::Run::InputDirection const &direction ) const
{
	meq::GradShafranovSolver::ContentDirection out;
	meq::ContentSource const *const content = solver->contentSource();
	auto sameKnots = []( meq::BandProfile const &a, std::vector<double> const &x )
	{
		return a.x == x && a.width == 1 && a.value.size() == x.size() && a.derivative.size() == x.size();
	};
	auto momentsOf = []( meq::BandProfile const &b )
	{
		std::vector<double> m;
		for ( std::size_t i = 0; i < b.size(); ++i )
		{
			m.push_back( b.value[ i ] );
			m.push_back( b.derivative[ i ] );
		}
		return m;
	};
	bool const anyContent = !direction.contents.empty() || !direction.angularMomentum.x.empty()
	                        || !direction.ionTemperature.x.empty() || !direction.electronTemperature.x.empty();
	if ( anyContent && ( content == nullptr || !contentSystem ) )
		throw std::invalid_argument( "meq::Run::applyResponse(): contents, the angular momentum and T_i, T_e are a "
		                             "content-driven session's inputs, and this session states no content" );
	std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;

	// The contents' moments, by ion, on the contents' knots.
	if ( !direction.contents.empty() )
	{
		std::vector<double> const &knots = contentSystem->basis().knots();
		out.contents.assign( contentSystem->ions().size(), {} );
		for ( auto const &entry : direction.contents )
		{
			std::size_t b = 0;
			while ( b < contentSystem->ions().size() && named[ contentSystem->ions()[ b ] ].name != entry.first )
				++b;
			if ( b == contentSystem->ions().size() )
				throw std::invalid_argument( "meq::Run::applyResponse(): no ion \"" + entry.first + "\" has a content" );
			if ( !sameKnots( entry.second, knots ) )
				throw std::invalid_argument( "meq::Run::applyResponse(): the content direction of \"" + entry.first
				                             + "\" is not on the contents' knots, width one" );
			out.contents[ b ] = momentsOf( entry.second );
		}
	}
	if ( !direction.angularMomentum.x.empty() )
	{
		if ( !sameKnots( direction.angularMomentum, contentSystem->basis().knots() ) )
			throw std::invalid_argument( "meq::Run::applyResponse(): the angular momentum's direction is not on the "
			                             "contents' knots, width one" );
		out.angularMomentum = momentsOf( direction.angularMomentum );
	}

	// T_i onto every ion's temperature slot, T_e onto the electrons'.
	meq::BandProfiles bands = direction.bands;
	auto addBand = [ & ]( std::string const &slot, meq::BandProfile const &d )
	{
		auto const at = bands.find( slot );
		if ( at == bands.end() )
		{
			bands[ slot ] = d;
			return;
		}
		if ( at->second.x != d.x )
			throw std::invalid_argument( "meq::Run::applyResponse(): two directions of \"" + slot + "\" on "
			                             "different knots" );
		for ( std::size_t i = 0; i < d.value.size(); ++i )
		{
			at->second.value[ i ] += d.value[ i ];
			at->second.derivative[ i ] += d.derivative[ i ];
		}
	};
	if ( !direction.ionTemperature.x.empty() )
		for ( std::size_t ion : contentSystem->ions() )
			addBand( "species." + named[ ion ].name + ".Temperature", direction.ionTemperature );
	if ( !direction.electronTemperature.x.empty() )
		addBand( "species." + named[ contentSystem->electron() ].name + ".Temperature", direction.electronTemperature );

	// The tables by slot: given in their entries, or a band slot's direction
	// on the band, extended by the slot's own held map and re-knotted as
	// profileFromTable() re-knots the table (tableEntryMap()).
	std::map<std::string, std::vector<double>> bySlot;
	auto add = [ & ]( std::string const &slot, std::vector<double> const &entries )
	{
		std::vector<double> &to = bySlot[ slot ];
		if ( to.empty() )
			to.assign( entries.size(), 0.0 );
		if ( to.size() != entries.size() )
			throw std::invalid_argument( "meq::Run::applyResponse(): two directions of \"" + slot + "\" of "
			                             "different sizes" );
		for ( std::size_t i = 0; i < entries.size(); ++i )
			to[ i ] += entries[ i ];
	};
	for ( meq::Run::TableDirection const &one : direction.tables )
		add( one.slot, one.entries );
	for ( auto const &entry : bands )
	{
		auto const held = bandsInForce.find( entry.first );
		if ( held == bandsInForce.end() )
			throw std::invalid_argument( "meq::Run::applyResponse(): no band table fills the slot \"" + entry.first
			                             + "\"" );
		if ( !sameKnots( entry.second, held->second.x ) )
			throw std::invalid_argument( "meq::Run::applyResponse(): the direction of \"" + entry.first
			                             + "\" is not on its band table's knots, width one" );
		// The band is the whole plasma, so a direction on the band table's
		// knots is the table's own direction: no map lies between them.
		meq::BandProfile const &moved = entry.second;
		meq::ProfileTable table;
		table.abscissa = meq::ProfileAbscissa::PsiN;
		table.band = true;
		std::vector<double> delta;
		for ( std::size_t i = 0; i < moved.size(); ++i )
		{
			table.knots.push_back( meq::Knot{ held->second.x[ i ], moved.value[ i ], moved.derivative[ i ] } );
			delta.push_back( moved.value[ i ] );
			delta.push_back( moved.derivative[ i ] );
		}
		add( entry.first, meq::tableEntryMap( table ).apply( delta ) );
	}
	if ( !bySlot.empty() )
	{
		std::vector<std::string> slots;
		for ( auto const &entry : bySlot )
			slots.push_back( entry.first );
		out.tables = slotSplines( slots );
		std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( out.tables );
		out.tableDirection.assign( offsets.back(), 0.0 );
		for ( std::size_t t = 0; t < slots.size(); ++t )
		{
			std::vector<double> const &entries = bySlot[ slots[ t ] ];
			if ( entries.size() != offsets[ t + 1 ] - offsets[ t ] )
				throw std::invalid_argument( "meq::Run::applyResponse(): the direction of \"" + slots[ t ] + "\" has "
				                             + std::to_string( entries.size() ) + " entries, where its table has "
				                             + std::to_string( offsets[ t + 1 ] - offsets[ t ] ) );
			std::copy( entries.begin(), entries.end(), out.tableDirection.begin() + static_cast<long>( offsets[ t ] ) );
		}
	}
	return out;
}

std::vector<meq::Run::Response> meq::Run::applyResponse( std::vector<InputDirection> const &directions )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::applyResponse(): there is no solved state" );
	if ( !impl->config->getSource().supportIsBox() )
		throw std::logic_error( "meq::Run::applyResponse(): the response is a box mirror's open lines'" );
	// The family, its tangent and its decisions first: they post-process, and
	// nothing may touch the hybridization between the factorisation and its
	// back-solves.
	meq::InverseBandFamilyTangent const &tangent = mirrorFamilyTangent();
	Impl &m = *impl;
	meq::GradShafranovSolver &solver = *m.solver;
	std::vector<meq::GradShafranovSolver::ContentDirection> inputs;
	for ( InputDirection const &direction : directions )
		inputs.push_back( m.inputDirectionOf( direction ) );
	bool const content = solver.contentSource() != nullptr;
	mfem::Vector const state = solver.state();

	// ONE FACTORISATION: the bordered Newton matrix at the solved state, N's
	// rank-K term in it, and every direction's right-hand side back-solved on
	// it, dx and the borders psi_inner, psi_bnd and the gauge's knots.
	solver.linearise( state );
	meq::GradShafranovSolver::LinearisedBorders const layout = solver.linearisedLayout();
	std::vector<MirrorState> responses;
	for ( meq::GradShafranovSolver::ContentDirection const &input : inputs )
	{
		mfem::Vector rhs( state.Size() );
		rhs = 0.0;
		if ( content )
			solver.applyContentDirection( state, input, rhs );
		else if ( !input.tables.empty() )
		{
			std::vector<mfem::Vector> columns;
			solver.applyTableDerivative( state, input.tables, { input.tableDirection }, columns );
			rhs = columns.front();
		}
		mfem::Vector dx;
		std::vector<double> ds;
		solver.linearisedTangent( rhs, {}, nullptr, dx, ds );
		MirrorState r;
		mfem::real_t const *const data = dx.HostRead();
		r.state.assign( data, data + dx.Size() );
		if ( layout.axis >= 0 )
			r.psiInner = ds[ static_cast<std::size_t>( layout.axis ) ];
		if ( layout.boundary >= 0 )
			r.psiBoundary = ds[ static_cast<std::size_t>( layout.boundary ) ];
		for ( int k = 0; k < layout.gaugeKnots; ++k )
			r.gaugeCrossings.push_back( ds[ static_cast<std::size_t>( layout.firstGauge + k ) ] );
		responses.push_back( std::move( r ) );
	}

	/*
	 * E' OF EACH (MC-6): the band's data direction and q~'s, through the
	 * family's tangent at its frozen decisions. dR_mid/dx = dR_mid/dpsi
	 * dpsi/dx, dpsi/dx = psi_bnd - psi_inner, x MaNTA's label, which is
	 * psi_N: the band is the whole plasma (DM1, MIRROR-BAND-PLAN.md MB-0),
	 * so its direction carries the labels' too.
	 */
	meq::MirrorGeometry const family = m.bandMirror();
	double const dPsiDx = solver.psiBoundary() - solver.psiAxis();
	/*
	 * THE GAUGE'S CROSSING's DIRECTION, MaNTA's R_midplane's: R_0( Psi ) = sqrt( 2 W ),
	 * W = Sum_k phi_k( Psi ) R_0k^2/2 (crossingThroughKnots()), moves with
	 * the knots alone, dW = Sum_k R_0k phi_k dR_0k, so dR_0 = dW/R_0 and
	 * d( R_0' ) = ( dW' - R_0' dR_0 )/R_0. A line's Psi = 1 - psi_N is fixed
	 * at fixed x and dPsi/dx = -1 is a constant, so the
	 * label adds nothing: d( dR_0/dx ) = d( R_0' ) dPsi/dx.
	 */
	std::vector<double> const &gaugeKnots = solver.midplaneGaugeCrossings();
	std::shared_ptr<meq::CardinalSpline const> const gaugeSpline = gaugeKnots.empty()
		? nullptr : std::make_shared<meq::CardinalSpline const>( solver.midplaneGaugeLower(), solver.midplaneGaugeUpper(), gaugeKnots.size() );
	std::shared_ptr<meq::Profile const> const gaugeCrossing = gaugeKnots.empty()
		? nullptr : meq::crossingThroughKnots( gaugeSpline, gaugeKnots );
	double const dLabelDx = -1.0;
	std::vector<Response> out;
	for ( std::size_t d = 0; d < responses.size(); ++d )
	{
		MirrorState const &r = responses[ d ];
		MirrorDataDirection const data = m.dataDirection( r, inputs[ d ] );
		std::vector<meq::BandLineSlots> const slots = tangent.apply( data.data, data.bR, data.bZ, &data.gradient );
		if ( slots.size() != family.lines.size() )
			throw std::logic_error( "meq::Run::applyResponse(): the tangent's lines are not the family's" );
		// ROUTE A's OUTPUTS' RESPONSE: the unknowns' motion du, the gauge's
		// dW( Psi ) = Sum_k R_0k phi_k( Psi ) dR_0k, the temperatures', and
		// each node's dR from E', through the source's implicit step.
		meq::ContentSource const *const content = solver.contentSource();
		meq::GradShafranovSolver::ContentProfiles du;
		std::unique_ptr<meq::CardinalSpline const> gaugeBasis;
		std::vector<std::size_t> tableOffsets;
		std::vector<double> electronMoments;
		if ( content != nullptr )
		{
			mfem::Vector dx( state.Size() );
			for ( int i = 0; i < state.Size(); ++i )
				dx( i ) = r.state[ static_cast<std::size_t>( i ) ];
			std::vector<double> const entries = solver.contentEntriesDirection(
				state, dx, r.psiInner, r.psiBoundary, r.gaugeCrossings, inputs[ d ] );
			du = solver.contentUnknownProfiles( entries );
			electronMoments = solver.contentElectronsDirection( state, dx, r.psiInner, r.psiBoundary,
			                                                    r.gaugeCrossings, inputs[ d ], entries );
			if ( !r.gaugeCrossings.empty() )
				gaugeBasis = std::make_unique<meq::CardinalSpline const>( solver.midplaneGaugeLower(), solver.midplaneGaugeUpper(), r.gaugeCrossings.size() );
			tableOffsets = meq::GradShafranovSolver::tableEntryOffsets( inputs[ d ].tables );
		}
		Response one;
		one.psiInner = r.psiInner;
		one.psiBoundary = r.psiBoundary;
		one.gaugeCrossings = r.gaugeCrossings;
		one.electronMoments = std::move( electronMoments );
		one.state = r;
		double const dDPsiDx = r.psiBoundary - r.psiInner;
		for ( std::size_t k = 0; k < slots.size(); ++k )
		{
			meq::BandLineSlots const &s = slots[ k ];
			ResponseLine line;
			double const psiN = family.lines[ k ].normalisedFlux;
			line.psi = ( 1.0 - psiN )*r.psiInner + psiN*r.psiBoundary;
			line.psiX = dDPsiDx;
			line.rMidplane = s.rMidplane;
			line.rMidplaneX = s.rMidplanePrime*dPsiDx + family.lines[ k ].rMidplanePrime*dDPsiDx;
			if ( gaugeCrossing )
			{
				if ( r.gaugeCrossings.size() != gaugeKnots.size() )
					throw std::logic_error( "meq::Run::applyResponse(): the response's gauge knots are not the "
					                        "solve's" );
				double const x = 1.0 - psiN;
				std::vector<double> phi( gaugeKnots.size() ), phiPrime( gaugeKnots.size() );
				gaugeSpline->basis( x, phi.data(), phiPrime.data(), nullptr );
				double dW = 0.0, dWPrime = 0.0;
				for ( std::size_t knot = 0; knot < phi.size(); ++knot )
				{
					dW += gaugeKnots[ knot ]*phi[ knot ]*r.gaugeCrossings[ knot ];
					dWPrime += gaugeKnots[ knot ]*phiPrime[ knot ]*r.gaugeCrossings[ knot ];
				}
				double const r0 = ( *gaugeCrossing )( x ), r0Prime = gaugeCrossing->prime( x );
				line.crossing = dW/r0;
				line.crossingX = ( dWPrime - r0Prime*line.crossing )/r0*dLabelDx;
			}
			line.bMidplane = s.bMidplane;
			line.vPrime = s.vPrime;
			line.lengthLower = s.lengthLower;
			line.lengthUpper = s.lengthUpper;
			meq::MirrorFieldLine const &held = family.lines[ k ];
			line.vPrimeX = s.vPrimePrime*dPsiDx + held.vPrimePrime*dDPsiDx;
			line.lengthLowerX = s.lengthLowerPrime*dPsiDx + held.lengthLowerPrime*dDPsiDx;
			line.lengthUpperX = s.lengthUpperPrime*dPsiDx + held.lengthUpperPrime*dDPsiDx;
			line.radius = s.radius;
			line.z = s.z;
			line.field = s.field;
			if ( !s.radius.empty() )
			{
				line.rThroatLower = s.radius.front();
				line.rThroatUpper = s.radius.back();
				line.bThroatLower = s.field.front();
				line.bThroatUpper = s.field.back();
			}
			// The nodes' dR/dx's and dB/dx's directions: dR_j/dpsi's and
			// dB_j/dpsi's by E'' and the labels' motion through dpsi/dx.
			std::vector<double> radiusX;
			for ( std::size_t j = 0; j < s.radiusPrime.size(); ++j )
				radiusX.push_back( s.radiusPrime[ j ]*dPsiDx + held.radiusPrime[ j ]*dDPsiDx );
			line.radiusX = radiusX;
			for ( std::size_t j = 0; j < s.zPrime.size(); ++j )
				line.zX.push_back( s.zPrime[ j ]*dPsiDx + held.zPrime[ j ]*dDPsiDx );
			for ( std::size_t j = 0; j < s.fieldPrime.size(); ++j )
				line.fieldX.push_back( s.fieldPrime[ j ]*dPsiDx + held.fieldPrime[ j ]*dDPsiDx );
			if ( content != nullptr )
				m.contentResponse( *content, family.lines[ k ], s.radius, radiusX, du, gaugeBasis.get(), r.gaugeCrossings,
				                   inputs[ d ], tableOffsets, line );
			one.lines.push_back( std::move( line ) );
		}
		out.push_back( std::move( one ) );
	}
	return out;
}

void meq::Run::Impl::contentResponse( meq::ContentSource const &content, meq::MirrorFieldLine const &line,
                                      std::vector<double> const &dRadius, std::vector<double> const &dRadiusX,
                                      meq::GradShafranovSolver::ContentProfiles const &du,
                                      meq::CardinalSpline const *gaugeBasis, std::vector<double> const &dCrossings,
                                      meq::GradShafranovSolver::ContentDirection const &inputs,
                                      std::vector<std::size_t> const &tableOffsets, meq::Run::ResponseLine &out ) const
{
	std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
	std::size_t const species = content.species().size(), electron = content.electron();
	std::vector<std::size_t> const &ions = content.ions();
	// Psi = 1 - psi_N, and MaNTA's x is psi_N: the band is the whole plasma.
	double const dPsiDx = -1.0;
	double const x = 1.0 - line.normalisedFlux;

	// Each species' dN( Psi ) at the line, the electrons' by quasineutrality.
	std::vector<double> dN( species, 0.0 ), dNPrime( species, 0.0 );
	double const ze = content.species()[ electron ].charge;
	for ( std::size_t b = 0; b < ions.size(); ++b )
	{
		double const v = ( *du.prefactors[ b ] )( x ), vp = du.prefactors[ b ]->prime( x );
		dN[ ions[ b ] ] = v;
		dNPrime[ ions[ b ] ] = vp;
		dN[ electron ] -= content.species()[ ions[ b ] ].charge*v/ze;
		dNPrime[ electron ] -= content.species()[ ions[ b ] ].charge*vp/ze;
	}
	double const dOmega = ( *du.rotation )( x );
	out.omega = dOmega;
	out.omegaX = du.rotation->prime( x )*dPsiDx;
	for ( std::size_t t = 0; t < species; ++t )
	{
		out.prefactor[ named[ t ].name ] = dN[ t ];
		out.prefactorX[ named[ t ].name ] = dNPrime[ t ]*dPsiDx;
	}
	// dW( Psi ): W = R_0^2/2 through the knots, dW/dR_0k = R_0k phi_k.
	double dW = 0.0, dWPrime = 0.0;
	if ( gaugeBasis != nullptr )
	{
		std::vector<double> const &crossings = solver->midplaneGaugeCrossings();
		std::vector<double> phi( gaugeBasis->size() ), phiPrime( gaugeBasis->size() );
		gaugeBasis->basis( x, phi.data(), phiPrime.data(), nullptr );
		for ( std::size_t k = 0; k < phi.size(); ++k )
		{
			dW += crossings[ k ]*phi[ k ]*dCrossings[ k ];
			dWPrime += crossings[ k ]*phiPrime[ k ]*dCrossings[ k ];
		}
	}
	// dT_r( Psi ) and its Psi-slope along the tables' direction.
	std::vector<double> dT( species, 0.0 ), dTPrime( species, 0.0 );
	meq::TableWeights weights;
	for ( std::size_t r = 0; r < species; ++r )
		for ( std::size_t tb = 0; tb < inputs.tables.size(); ++tb )
		{
			weights.clear();
			content.species()[ r ].temperature->tableWeights( x, *inputs.tables[ tb ], 1.0, 1.0, weights );
			for ( std::size_t w = 0; w < weights.size(); ++w )
			{
				double const entry = inputs.tableDirection[ tableOffsets[ tb ] + weights[ w ].entry ];
				dT[ r ] += weights[ w ].value*entry;
				dTPrime[ r ] += weights[ w ].slope*entry;
			}
		}

	/*
	 * EACH NODE, threaded, each writing its own entries: phi's and each
	 * density's direction by the implicit step, and -- where the nodes'
	 * dR/dx moves with E'' (@a dRadiusX) -- their x-derivatives' at fixed s,
	 *
	 *   d phi_X = ( d( y_Psi ) dPsi/dx + d( y_R ) dR/dx + y_R d( dR/dx ) )/e,
	 *   d n_X   = e^A [ dA ( ( N' + N A_Psi ) dPsi/dx + N A_R dR/dx )
	 *             + ( dN' + dN A_Psi + N d( A_Psi ) ) dPsi/dx
	 *             + ( dN A_R + N d( A_R ) ) dR/dx + N A_R d( dR/dx ) ],
	 *
	 * the second derivatives of the quasineutrality root by
	 * ContentSource::readSecond(). Host work, as the family is: a team of
	 * one under a Device (meq::hostLoopsAreSafe()).
	 */
	std::size_t const nodes = line.radius.size();
	bool const across = !dRadiusX.empty();
	double const dpsiDx = solver->psiBoundary() - solver->psiAxis();
	out.phi.assign( nodes, 0.0 );
	if ( across )
		out.phiX.assign( nodes, 0.0 );
	std::vector<std::vector<double>> density( species, std::vector<double>( nodes, 0.0 ) ),
	    densityX( species, std::vector<double>( across ? nodes : 0, 0.0 ) );
	double const omegaPrime = du.rotation->prime( x );
	std::exception_ptr failure;
	MEQ_OMP( parallel for schedule( dynamic ) if ( ::meq::hostLoopsAreSafe() ) )
	for ( long jl = 0; jl < static_cast<long>( nodes ); ++jl )
	{
		try
		{
			std::size_t const j = static_cast<std::size_t>( jl );
			meq::ContentSource::PointReading reading;
			content.read( line.radius[ j ], x, reading );
			double const dR = j < dRadius.size() ? dRadius[ j ] : 0.0;
			double dy = reading.dYdOmega*dOmega + reading.dYdW*dW + reading.dYdR*dR;
			for ( std::size_t i : ions )
				dy += reading.dYdN[ i ]*dN[ i ];
			for ( std::size_t r = 0; r < species; ++r )
				dy += reading.dYdT[ r ]*dT[ r ];
			out.phi[ j ] = dy/meq::elementaryCharge;
			std::array<double, meq::maxSpecies> dA{};
			for ( std::size_t t = 0; t < species; ++t )
			{
				dA[ t ] = reading.dAdOmega[ t ]*dOmega + reading.dAdW[ t ]*dW + reading.dAdR[ t ]*dR;
				for ( std::size_t i : ions )
					dA[ t ] += reading.dAdN[ t ][ i ]*dN[ i ];
				for ( std::size_t r = 0; r < species; ++r )
					dA[ t ] += reading.dAdT[ t ][ r ]*dT[ r ];
				double const e = std::exp( reading.a[ t ] );
				density[ t ][ j ] = e*( dN[ t ] + content.prefactor( t )( x )*dA[ t ] );
			}
			if ( !across )
				continue;
			meq::ContentSource::ReadingDirection direction;
			for ( std::size_t i : ions )
			{
				direction.dN[ i ] = dN[ i ];
				direction.dNPrime[ i ] = dNPrime[ i ];
			}
			for ( std::size_t r = 0; r < species; ++r )
			{
				direction.dT[ r ] = dT[ r ];
				direction.dTPrime[ r ] = dTPrime[ r ];
			}
			direction.dOmega = dOmega;
			direction.dOmegaPrime = omegaPrime;
			direction.dW = dW;
			direction.dWPrime = dWPrime;
			direction.dR = dR;
			meq::ContentSource::SecondReading second;
			content.readSecond( line.radius[ j ], x, direction, second );
			double const dRX = line.radiusPrime[ j ]*dpsiDx;
			out.phiX[ j ] = ( second.dYPsi*dPsiDx + second.dYR*dRX + reading.dYdR*dRadiusX[ j ] )
			                /meq::elementaryCharge;
			for ( std::size_t t = 0; t < species; ++t )
			{
				double const n0 = content.prefactor( t )( x ), n0Prime = content.prefactor( t ).prime( x );
				double const e = std::exp( reading.a[ t ] );
				double const value = ( n0Prime + n0*reading.dAdPsi[ t ] )*dPsiDx + n0*reading.dAdR[ t ]*dRX;
				double const moved = ( dNPrime[ t ] + dN[ t ]*reading.dAdPsi[ t ] + n0*second.dAPsi[ t ] )*dPsiDx
				                     + ( dN[ t ]*reading.dAdR[ t ] + n0*second.dAR[ t ] )*dRX
				                     + n0*reading.dAdR[ t ]*dRadiusX[ j ];
				densityX[ t ][ j ] = e*( dA[ t ]*value + moved );
			}
		}
		catch ( ... )
		{
			MEQ_OMP( critical( meqContentResponse ) )
			{
				if ( !failure )
					failure = std::current_exception();
			}
		}
	}
	if ( failure )
		std::rethrow_exception( failure );
	for ( std::size_t t = 0; t < species; ++t )
	{
		out.density[ named[ t ].name ] = std::move( density[ t ] );
		if ( across )
			out.densityX[ named[ t ].name ] = std::move( densityX[ t ] );
	}
}

meq::Run::ResponseInputs meq::Run::responseInputs() const
{
	ResponseInputs out;
	for ( auto const &entry : impl->contentsInForce )
		out.contents[ entry.first ] = entry.second.x;
	out.angularMomentum = impl->angularMomentumInForce.x;
	for ( auto const &entry : impl->bandsInForce )
		out.bands[ entry.first ] = entry.second.x;
	for ( auto const &entry : impl->slotTables )
		if ( entry.second )
			out.tables[ entry.first ] = entry.second->entryCount();
	return out;
}

/*
 * THE BAND'S FOUR SIDES, meq::inverseBandFlux() on the post-processed state's
 * continuous potential and the conductors' psi_c.
 */
meq::BandFlux meq::Run::Impl::bandFlux()
{
	ensurePostProcessed();
	return meq::inverseBandFlux( solver->continuousPotential(), solver->conductorField() );
}

/*
 * THE BAND'S PROBLEM on psi_N in [ alpha, 1 - alpha ] of the solved labels:
 * its flux bandFlux()'s, F the solve's own scaledFInsidePlasma() with its
 * exact slopes, its ends the box's planes |z| = AxialEdge (meshed or not,
 * the ends are those planes: meq::throatPlane()), and the rays' bracket; its
 * even part where the coils are marked their own image ([conductors]
 * UpDownSymmetric).
 */
meq::InverseBandProblem meq::Run::Impl::bandProblem( double alpha, meq::BandEnds &ends,
                                                     meq::BandWarmStartOptions &rays )
{
	return bandProblemOf( alpha, ends, rays, solver->psiAxis(), solver->psiBoundary(), bandFlux() );
}

/// bandProblem() at labels and a boundary flux given: another state's, for
/// mirrorFamilyOfState().
meq::InverseBandProblem meq::Run::Impl::bandProblemOf( double alpha, meq::BandEnds &ends,
                                                       meq::BandWarmStartOptions &rays, double psiInner,
                                                       double psiBoundary, meq::BandFlux flux )
{
	if ( !normalised )
		throw std::runtime_error( "meq::Run: the band needs the normalised source the solve used" );
	if ( !( alpha >= 0.0 && alpha < 0.5 ) )
		throw std::invalid_argument( "meq::Run: the band edge must lie in [ 0, 1/2 )" );
	meq::InverseBandProblem problem;
	problem.psiInner = psiInner + alpha*( psiBoundary - psiInner );
	problem.psiOuter = psiInner + ( 1.0 - alpha )*( psiBoundary - psiInner );
	problem.flux = std::move( flux );
	meq::NormalisedSource const *source = normalised.get();
	if ( meq::PressureSource const *const held = heldSource() )
		// A HELD PLASMA'S 1 - Delta AND F, off its pressure at the map's own B.
		problem.law = [ held ]( std::vector<double> const &psi, std::vector<double> const &,
		                        std::vector<double> const &radius, std::vector<double> const &z,
		                        std::vector<double> const &field, meq::BandLawValues &values )
		{
			values.resize( psi.size() );
			forEachIndex( psi.size(), [ & ]( std::size_t m )
			{
				meq::PressureAtField const at = held->meanAtField( radius[ m ], z[ m ], psi[ m ], field[ m ] );
				values.tension[ m ] = at.tension;
				values.tensionByRadius[ m ] = at.tensionByRadius;
				values.tensionByZ[ m ] = at.tensionByZ;
				values.tensionByField[ m ] = at.tensionByField;
				values.source[ m ] = at.source;
				values.sourceByRadius[ m ] = at.sourceByRadius;
				values.sourceByZ[ m ] = at.sourceByZ;
				values.sourceByField[ m ] = at.sourceByField;
			} );
		};
	else if ( solver->anisotropy() != nullptr )
		// [source.anisotropy]'s 1 - Delta at the map's own B, beside the
		// source's F, which reads none.
		problem.law = [ source, solving = solver.get() ]( std::vector<double> const &psi, std::vector<double> const &,
		                                                  std::vector<double> const &radius, std::vector<double> const &z,
		                                                  std::vector<double> const &field, meq::BandLawValues &values )
		{
			values.resize( psi.size() );
			forEachIndex( psi.size(), [ & ]( std::size_t m )
			{
				meq::AnisotropyAtField const at = meq::anisotropyAtField(
					solving->anisotropyPoint( radius[ m ], z[ m ], psi[ m ], true ), field[ m ] );
				values.tension[ m ] = 1.0 - at.delta;
				values.tensionByRadius[ m ] = -at.byRadius;
				values.tensionByZ[ m ] = -at.byZ;
				values.tensionByField[ m ] = -at.byField;
				values.source[ m ] = source->scaledFInsidePlasma( radius[ m ], z[ m ], psi[ m ] );
				source->scaledFInsidePlasmaSlopes( radius[ m ], z[ m ], psi[ m ], values.sourceByRadius[ m ],
				                                   values.sourceByZ[ m ] );
				values.sourceByField[ m ] = 0.0;
			} );
		};
	else
	{
		problem.source = [ source ]( std::vector<double> const &psi, std::vector<double> const &,
		                             std::vector<double> const &radius, std::vector<double> const &z,
		                             std::vector<double> &value, std::vector<double> &dFdR,
		                             std::vector<double> &dFdZ )
		{
			std::size_t const count = radius.size();
			value.resize( count );
			dFdR.resize( count );
			dFdZ.resize( count );
			// Each node its own, read as the threaded element loops read the
			// source.
			MEQ_OMP( parallel for schedule( static ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long node = 0; node < static_cast<long>( count ); ++node )
			{
				std::size_t const m = static_cast<std::size_t>( node );
				value[ m ] = source->scaledFInsidePlasma( radius[ m ], z[ m ], psi[ m ] );
				source->scaledFInsidePlasmaSlopes( radius[ m ], z[ m ], psi[ m ], dFdR[ m ], dFdZ[ m ] );
			}
		};
		problem.sourcePsiSlope = [ source ]( std::vector<double> const &psi, std::vector<double> const &,
		                                     std::vector<double> const &radius, std::vector<double> const &z,
		                                     std::vector<double> &dFdPsi )
		{
			dFdPsi.resize( radius.size() );
			MEQ_OMP( parallel for schedule( static ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long node = 0; node < static_cast<long>( radius.size() ); ++node )
			{
				std::size_t const m = static_cast<std::size_t>( node );
				dFdPsi[ m ] = source->scaledDFdPsiInsidePlasma( radius[ m ], z[ m ], psi[ m ] );
			}
		};
	}
	double const axialEdge = config->getSource().axialEdge;
	ends.lowerRadius = { 0.0 };
	ends.lowerZ = { -axialEdge };
	ends.upperRadius = { 0.0 };
	ends.upperZ = { axialEdge };
	ends.smooth = false;
	problem.lowerEnd = meq::polygonEnd( ends.lowerRadius, ends.lowerZ );
	problem.upperEnd = meq::polygonEnd( ends.upperRadius, ends.upperZ );
	if ( rays.radiusHigh == 0.0 )
	{
		/*
		 * THE OUTER LABEL'S LINE MUST LIE INSIDE THE BRACKET. The crossing
		 * is the midplane gauge's reading of the answer, psi integrated from
		 * q along z = 0, and the band's sides read the boundary flux, so the
		 * two put the label's level a discretisation error apart: 2e-4 m on
		 * the shipped mirror at PlasmaSize 0.1, k = 2 (MIRROR-BAND-PLAN.md
		 * MB-3). A bracket ending on the crossing's last knot then misses the
		 * line psi_N = 1 itself. The band's own width past it holds any
		 * such gap; the first bracket from radiusLow is taken, so the room
		 * beyond the label is never searched once the level is reached.
		 */
		double low = std::numeric_limits<double>::infinity();
		for ( meq::Knot const &knot : answerCrossing() )
		{
			rays.radiusHigh = std::max( rays.radiusHigh, knot.value );
			low = std::min( low, knot.value );
		}
		rays.radiusHigh += rays.radiusHigh - low;
	}
	if ( rays.radiusLow == 0.0 )
		rays.radiusLow = 1.0e-3*rays.radiusHigh;
	// COILS THEIR OWN IMAGE ABOUT Z = 0 give a field that is its own to the
	// mesh's error alone: the band is that field's even part's, solved on its
	// upper half (the user, 2026-12-23).
	return config->getConductors().upDownSymmetric ? meq::upDownSymmetricProblem( std::move( problem ) ) : problem;
}

std::shared_ptr<meq::Run::InverseBandResult const>
meq::Run::Impl::bandOnThisSolver( std::shared_ptr<meq::Run::InverseBandResult const> const &band )
{
	if ( !band )
		return nullptr;
	auto out = std::make_shared<meq::Run::InverseBandResult>( *band );
	meq::BandEnds ends = out->ends;
	meq::BandWarmStartOptions rays = out->rays;
	out->problem = std::make_shared<meq::InverseBandProblem const>(
		bandProblem( out->bandEdge, ends, rays ) );
	return out;
}

meq::Run::InverseBandResult meq::Run::Impl::inverseBand( meq::Run::InverseBandRequest const &request )
{
	meq::Run::InverseBandResult out;
	out.psiInner = solver->psiAxis();
	out.psiBoundary = solver->psiBoundary();
	out.bandEdge = request.bandEdge;
	meq::BandWarmStartOptions rays = request.warmStart;
	auto const setup = std::chrono::steady_clock::now();
	double const setupCpu = cpuNow();
	meq::InverseBandProblem const problem = bandProblem( out.bandEdge, out.ends, rays );
	out.rays = rays;
	out.setupSeconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - setup ).count();
	out.setupCpuSeconds = cpuNow() - setupCpu;

	// THE ACCURACY TARGET AND ITS BAND KEYS, where the request left them
	// unsaid: [accuracy], and [output]'s MirrorBandStartNodes and MaxNodes.
	meq::InverseBandOptions requested = request.options;
	{
		meq::AccuracyConfig const &accuracy = config->getAccuracy();
		meq::OutputConfig const &output = config->getOutput();
		if ( requested.accuracyTarget == 0.0 )
			requested.accuracyTarget = accuracy.target;
		if ( requested.tailTolerance == 0.0 )
			requested.tailTolerance = accuracy.bandTail();
		if ( requested.stepTolerance == 0.0 )
			requested.stepTolerance = accuracy.bandStep();
		if ( requested.deliveredShare == 0.0 )
			requested.deliveredShare = accuracy.bandDelivered();
		if ( requested.startNodes == 0 )
			requested.startNodes = static_cast<std::size_t>( output.mirrorBandStartNodes );
		if ( requested.maxNodes == 0 )
			requested.maxNodes = static_cast<std::size_t>( output.mirrorBandMaxNodes );
	}
	if ( request.deliver && ( requested.psiNodes == 0 || requested.sigmaNodes == 0 ) && request.startRadius.empty() )
	{
		/*
		 * WHAT THE LINES DELIVER, ON EVERY RUNG: the family at the lines asked
		 * for, read off the rung's answer as bandFamily() reads it off the
		 * last, V measured from zero (an offset common to every line, which a
		 * difference does not see). Each slot a group across the lines, each
		 * node array a group across the lines' nodes.
		 */
		ensurePostProcessed();
		meq::BandFamilyOptions family = familyOptions( request.deliveredLabels, request.deliveredNodes,
		                                               continuousPoloidal( solver->continuousFlux() ) );
		// AT A NODE COUNT EVERY RUNG SHARES: a count left to the family is
		// derived from each rung's sigma count, so the lines' node arrays
		// would change size between rungs; they are read at the count the
		// cap's rung would derive (two domains' nodes less the shared one).
		if ( family.nodes == 0 )
			family.nodes = 2*( requested.maxNodes != 0 ? requested.maxNodes : meq::inverseBandMaxNodes ) - 1;
		// The lines likewise: with no labels and no [output] MirrorLineCount
		// the family takes one line a psi node of each rung's, so they are
		// read at the cap's psi count.
		if ( family.labels.empty() && family.lines == 0 )
			family.lines = requested.maxNodes != 0 ? requested.maxNodes : meq::inverseBandMaxNodes;
		double const psiInner = out.psiInner, psiBoundary = out.psiBoundary, bandEdge = out.bandEdge;
		double const axialEdge = config->getSource().axialEdge;
		meq::BandEnds const ends = out.ends;
		// B's fit at one degree on every rung, the session's or the first
		// rung's: a rung's change is then the band's and not the fit's.
		requested.delivered = [ family, psiInner, psiBoundary, bandEdge, axialEdge, ends ](
			meq::InverseBandSolution const &solution ) mutable
		{
			meq::MirrorGeometry const lines = meq::inverseBandFamily( solution, psiInner, psiBoundary, bandEdge,
			                                                          axialEdge, 0.0, ends, family );
			family.fieldDegree = lines.fieldDegree;
			std::vector<std::vector<double>> groups;
			auto scalar = [ & ]( double meq::MirrorFieldLine::*member )
			{
				std::vector<double> group;
				for ( meq::MirrorFieldLine const &line : lines.lines )
					group.push_back( line.*member );
				groups.push_back( std::move( group ) );
			};
			auto nodes = [ & ]( std::vector<double> meq::MirrorFieldLine::*member )
			{
				std::vector<double> group;
				for ( meq::MirrorFieldLine const &line : lines.lines )
					group.insert( group.end(), ( line.*member ).begin(), ( line.*member ).end() );
				groups.push_back( std::move( group ) );
			};
			for ( double meq::MirrorFieldLine::*member :
			      { &meq::MirrorFieldLine::rMidplane, &meq::MirrorFieldLine::rMidplanePrime,
			        &meq::MirrorFieldLine::vPrime, &meq::MirrorFieldLine::vPrimePrime, &meq::MirrorFieldLine::length,
			        &meq::MirrorFieldLine::lengthLower, &meq::MirrorFieldLine::lengthUpper,
			        &meq::MirrorFieldLine::lengthLowerPrime, &meq::MirrorFieldLine::lengthUpperPrime,
			        &meq::MirrorFieldLine::bMidplane, &meq::MirrorFieldLine::bThroatLower,
			        &meq::MirrorFieldLine::bThroatUpper } )
				scalar( member );
			for ( std::vector<double> meq::MirrorFieldLine::*member :
			      { &meq::MirrorFieldLine::radius, &meq::MirrorFieldLine::z, &meq::MirrorFieldLine::field,
			        &meq::MirrorFieldLine::dRdV, &meq::MirrorFieldLine::radiusPrime, &meq::MirrorFieldLine::zPrime,
			        &meq::MirrorFieldLine::fieldPrime } )
				nodes( member );
			return groups;
		};
	}
	meq::InverseBandOptions const options = meq::fieldBandOptions( requested );

	auto const start = std::chrono::steady_clock::now();
	if ( !request.startRadius.empty() )
	{
		out.startRadius = request.startRadius;
		out.startZ = request.startZ;
		out.solution = meq::solveInverseBand( problem, options, out.startRadius, out.startZ );
	}
	else if ( options.psiNodes == 0 || options.sigmaNodes == 0 )
		out.solution = meq::solveInverseBand( problem, options, rays );   // the counts' ladder
	else
	{
		double const warmCpu = cpuNow();
		meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, options ),
		                           meq::inverseBandSigmaAxis( options ), rays, out.startRadius, out.startZ );
		out.warmSeconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
		double const warmCpuSeconds = cpuNow() - warmCpu;
		out.solution = meq::solveInverseBand( problem, options, out.startRadius, out.startZ );
		out.solution.timings.warmStart += out.warmSeconds;
		out.solution.timings.warmStartCpu += warmCpuSeconds;
	}
	out.solveSeconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count()
	                   - out.warmSeconds;
	/*
	 * THE DELIVERED STOP UNMET: the ladder's cap (MirrorBandMaxNodes) ended
	 * a direction whose delivered quantities still moved by more than the
	 * target's share. The band stands at the cap; the run says what it
	 * misses and where.
	 */
	if ( out.solution.unmetDeliveredChange > 0.0 )
	{
		static char const *const groups[] = { "R_mid", "dR_mid/dpsi", "V'", "dV'/dpsi", "L", "L_lower", "L_upper",
		                                      "dL_lower/dpsi", "dL_upper/dpsi", "B_mid", "B_throat_lower",
		                                      "B_throat_upper", "R", "z", "B", "dR/dV", "dR/dpsi", "dz/dpsi",
		                                      "dB/dpsi" };
		std::size_t const g = out.solution.unmetGroup;
		std::size_t const lines = !request.deliveredLabels.empty()
		                          ? request.deliveredLabels.size()
		                          : static_cast<std::size_t>( config->getOutput().mirrorLineCount );
		// A node array holds each line's nodes in turn.
		std::size_t const perLine = lines != 0 ? std::max<std::size_t>( 1, out.solution.unmetGroupSize/lines ) : 1;
		std::size_t const line = out.solution.unmetEntry/perLine;
		char where[ 96 ];
		if ( line < request.deliveredLabels.size() )
			std::snprintf( where, sizeof where, "line %zu (psi_N = %.4g)", line, request.deliveredLabels[ line ] );
		else
			std::snprintf( where, sizeof where, "line %zu", line );
		std::fflush( stdout );
		std::fprintf( stderr,
			"MEQ: warning: the band's counts reached their cap (MirrorBandMaxNodes, %zu psi by %zu sigma nodes)\n"
			"     with what the lines deliver still moving: %s at %s changed by %.3e of\n"
			"     its largest on the last rung, against the target's share %.3e (BandDeliveredShare\n"
			"     of [accuracy] Target). The band stands at the cap; raise MirrorBandMaxNodes to go on.\n",
			out.solution.psiAxis.size(), out.solution.sigmaAxis.size()/( out.solution.sigmaAxis.interfaces.size() + 1 ),
			g < std::size( groups ) ? groups[ g ] : "a delivered quantity", where, out.solution.unmetDeliveredChange,
			out.solution.deliveredTolerance );
	}
	if ( std::getenv( "MEQ_PROBE_BAND" ) ) // PROBE: the band's cost, by phase
	{
		meq::InverseBandTimings const &t = out.solution.timings;
		std::printf( "PROBE band solve (%s): %zu x %zu, warm %.2f s + solve %.2f s; residual %.2f flux %.2f source %.2f "
		             "assembly %.2f equilibration %.2f factor %.2f triangular %.2f folds %.2f warmStart %.2f; %zu "
		             "factorisations, %zu unknowns, %zu rungs, %zu steps\n",
		             !request.startRadius.empty() ? "given start"
		             : ( options.psiNodes == 0 || options.sigmaNodes == 0 ) ? "ladder" : "fixed counts, rays",
		             out.solution.psiAxis.size(), out.solution.sigmaAxis.size(), out.warmSeconds, out.solveSeconds,
		             t.residual, t.flux, t.source, t.assembly, t.equilibration, t.factor, t.triangular, t.folds,
		             t.warmStart, t.factorisations, t.unknowns, out.solution.rungs.size(), out.solution.steps.size() );
		std::fflush( stdout );
	}
	out.problem = std::make_shared<meq::InverseBandProblem const>( problem );

	// The inner label's own line, where V is measured from: psi~'s contour
	// there by the rays, at the band's sigma nodes.
	{
		std::vector<double> radius, z;
		meq::inverseBandLine( problem, out.solution.sigmaAxis, out.psiInner, rays, radius, z );
		out.innerVolumeOffset = meq::bandLineVolume( out.solution.sigmaAxis, radius, z, out.ends );
	}

	// The answer against psi~'s contours, node by node.
	std::vector<double> psi, dR, dZ;
	problem.flux( out.solution.radius, out.solution.z, psi, dR, dZ );
	std::size_t const ns = out.solution.sigmaAxis.size();
	out.fluxGap.resize( psi.size() );
	out.normalGap.resize( psi.size() );
	for ( std::size_t m = 0; m < psi.size(); ++m )
	{
		out.fluxGap[ m ] = psi[ m ] - out.solution.psiAxis.nodes[ m/ns ];
		out.normalGap[ m ] = out.fluxGap[ m ]/std::hypot( dR[ m ], dZ[ m ] );
	}
	return out;
}

namespace
{
	/*
	 * PROBE (MEQ_PROBE_CHORD): the band's Newton against two cheaper solves of
	 * the same frozen-count problem, each from the last state's band and its
	 * kept LU (InverseBandSolution::solveJacobian()), measured and printed,
	 * the band served untouched.
	 *   chord: X <- X - J_last^-1 r( X ), no factorisation, until a step is
	 *     at most @a tolerance of the extent;
	 *   Newton-Krylov: each Newton step's J( X ) d = -r( X ) by GMRES( 40 ),
	 *     J v a forward difference of the residual, right-preconditioned by
	 *     J_last^-1, to 1e-3 of the residual, until a step meets @a tolerance.
	 * Each prints its iterations, residual evaluations, LU solves, seconds,
	 * and its answer's largest distance from the dense Newton's.
	 */
	void probeBandChord( meq::Run::InverseBandResult const &last, meq::Run::InverseBandResult const &now,
	                     double tolerance )
	{
		// A band solved on its upper half keeps that half's LU, and the chord
		// is written for the whole.
		if ( !now.problem || last.solution.radius.size() != now.solution.radius.size() || now.solution.upDownSymmetric )
			return;
		meq::InverseBandProblem const &problem = *now.problem;
		meq::InverseBandSolution const &before = last.solution, &dense = now.solution;
		std::size_t const n = dense.radius.size();
		double const extent = dense.extent;
		auto residualAt = [ & ]( std::vector<double> const &r, std::vector<double> const &z, std::vector<double> &out )
		{
			meq::inverseBandResidual( problem, dense.psiAxis, dense.sigmaAxis, r, z, out );
		};
		auto distance = [ & ]( std::vector<double> const &r, std::vector<double> const &z )
		{
			double worst = 0.0;
			for ( std::size_t m = 0; m < n; ++m )
				worst = std::max( { worst, std::abs( r[ m ] - dense.radius[ m ] ), std::abs( z[ m ] - dense.z[ m ] ) } );
			return worst/extent;
		};
		auto norm = []( std::vector<double> const &v )
		{
			double sum = 0.0;
			for ( double x : v )
				sum += x*x;
			return std::sqrt( sum );
		};
		auto maxAbs = []( std::vector<double> const &v )
		{
			double worst = 0.0;
			for ( double x : v )
				worst = std::max( worst, std::abs( x ) );
			return worst;
		};
		auto chord = [ & ]( char const *from, std::vector<double> r, std::vector<double> z )
		{
			auto const start = std::chrono::steady_clock::now();
			std::vector<double> res;
			std::string steps;
			int it = 0;
			bool met = false;
			double lastStep = std::numeric_limits<double>::infinity();
			for ( ; it < 80 && !met; ++it )
			{
				residualAt( r, z, res );
				for ( double &x : res )
					x = -x;
				before.applyKeptFactors( res );
				double const step = maxAbs( res )/extent;
				for ( std::size_t m = 0; m < n; ++m )
				{
					r[ m ] += res[ m ];
					z[ m ] += res[ n + m ];
				}
				char one[ 16 ];
				std::snprintf( one, sizeof one, " %.1e", step );
				steps += one;
				met = step <= tolerance;
				if ( !std::isfinite( step ) || ( it > 4 && step > lastStep ) )
					break;
				lastStep = step;
			}
			std::printf( "PROBE chord from %s: %s in %d iterations (%d residuals, %d LU solves, 0 factorisations), "
			             "%.2f s; from the dense Newton %.2e of the extent; steps%s\n", from, met ? "met" : "NOT met", it,
			             it, it, std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count(),
			             distance( r, z ), steps.c_str() );
		};
		chord( "the last band", before.radius, before.z );
		// The rays' start: psi_h's contours, whose inverse residual is the
		// forward solve's error.
		{
			std::vector<double> r, z, res;
			auto const start = std::chrono::steady_clock::now();
			meq::inverseBandWarmStart( problem, dense.psiAxis, dense.sigmaAxis, now.rays, r, z );
			double const raySeconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
			residualAt( r, z, res );
			double scaled = 0.0;
			for ( std::size_t i = 0; i < res.size() && i < before.lastRowScales.size(); ++i )
				scaled = std::max( scaled, std::abs( res[ i ]/before.lastRowScales[ i ] ) );
			std::printf( "PROBE rays start: %.2f s; residual %.2e (rows scaled as the last band's); from the dense "
			             "Newton %.2e of the extent, the last band %.2e; the served solve's first residual %.2e and "
			             "step %.2e\n", raySeconds, scaled,
			             distance( r, z ),
			             [ & ]
			             {
				             double worst = 0.0;
				             for ( std::size_t m = 0; m < n; ++m )
					             worst = std::max( { worst, std::abs( before.radius[ m ] - dense.radius[ m ] ),
					                                 std::abs( before.z[ m ] - dense.z[ m ] ) } );
				             return worst/extent;
			             }(),
			             dense.steps.empty() ? 0.0 : dense.steps.front().residual,
			             dense.steps.empty() ? 0.0 : dense.steps.front().step );
			chord( "the rays", std::move( r ), std::move( z ) );
		}
		{
			auto const start = std::chrono::steady_clock::now();
			std::vector<double> r = before.radius, z = before.z, res, plus;
			int newton = 0, krylov = 0, residuals = 0, solves = 0;
			std::string per;
			bool met = false;
			for ( ; newton < 12 && !met; ++newton )
			{
				residualAt( r, z, res );
				++residuals;
				std::vector<double> b( res.size() );
				for ( std::size_t i = 0; i < b.size(); ++i )
					b[ i ] = -res[ i ];
				double const beta = norm( b );
				// GMRES( 40 ) on J M y = b, M = J_last^-1, d = M y.
				std::size_t const m = 40;
				std::vector<std::vector<double>> v( 1, b );
				for ( double &x : v[ 0 ] )
					x /= beta;
				std::vector<std::vector<double>> h( m + 1, std::vector<double>( m, 0.0 ) );
				std::vector<double> cs( m ), sn( m ), g( m + 1, 0.0 );
				g[ 0 ] = beta;
				std::size_t k = 0;
				auto apply = [ & ]( std::vector<double> x )
				{
					before.applyKeptFactors( x );
					++solves;
					double const size = norm( x );
					double const eps = 1e-7*std::max( 1.0, extent )/std::max( size, 1e-300 );
					std::vector<double> rp( r ), zp( z );
					for ( std::size_t i = 0; i < n; ++i )
					{
						rp[ i ] += eps*x[ i ];
						zp[ i ] += eps*x[ n + i ];
					}
					residualAt( rp, zp, plus );
					++residuals;
					for ( std::size_t i = 0; i < plus.size(); ++i )
						plus[ i ] = ( plus[ i ] - res[ i ] )/eps;
					return plus;
				};
				for ( ; k < m; ++k )
				{
					std::vector<double> w = apply( v[ k ] );
					++krylov;
					for ( std::size_t j = 0; j <= k; ++j )
					{
						double dot = 0.0;
						for ( std::size_t i = 0; i < w.size(); ++i )
							dot += w[ i ]*v[ j ][ i ];
						h[ j ][ k ] = dot;
						for ( std::size_t i = 0; i < w.size(); ++i )
							w[ i ] -= dot*v[ j ][ i ];
					}
					double const wn = norm( w );
					h[ k + 1 ][ k ] = wn;
					for ( std::size_t j = 0; j < k; ++j )
					{
						double const t = cs[ j ]*h[ j ][ k ] + sn[ j ]*h[ j + 1 ][ k ];
						h[ j + 1 ][ k ] = -sn[ j ]*h[ j ][ k ] + cs[ j ]*h[ j + 1 ][ k ];
						h[ j ][ k ] = t;
					}
					double const d = std::hypot( h[ k ][ k ], h[ k + 1 ][ k ] );
					cs[ k ] = h[ k ][ k ]/d;
					sn[ k ] = h[ k + 1 ][ k ]/d;
					h[ k ][ k ] = d;
					h[ k + 1 ][ k ] = 0.0;
					g[ k + 1 ] = -sn[ k ]*g[ k ];
					g[ k ] = cs[ k ]*g[ k ];
					if ( std::abs( g[ k + 1 ] ) <= 1e-3*beta || !( wn > 0.0 ) )
					{
						++k;
						break;
					}
					for ( double &x : w )
						x /= wn;
					v.push_back( std::move( w ) );
				}
				std::vector<double> y( k, 0.0 );
				for ( std::size_t i = k; i-- > 0; )
				{
					double sum = g[ i ];
					for ( std::size_t j = i + 1; j < k; ++j )
						sum -= h[ i ][ j ]*y[ j ];
					y[ i ] = sum/h[ i ][ i ];
				}
				std::vector<double> dvec( b.size(), 0.0 );
				for ( std::size_t j = 0; j < k; ++j )
					for ( std::size_t i = 0; i < dvec.size(); ++i )
						dvec[ i ] += y[ j ]*v[ j ][ i ];
				before.applyKeptFactors( dvec );
				++solves;
				for ( std::size_t i = 0; i < n; ++i )
				{
					r[ i ] += dvec[ i ];
					z[ i ] += dvec[ n + i ];
				}
				double const step = maxAbs( dvec )/extent;
				char one[ 40 ];
				std::snprintf( one, sizeof one, " %zu its step %.1e;", k, step );
				per += one;
				met = step <= tolerance;
			}
			std::printf( "PROBE newton-krylov: %s in %d Newton steps, %d Krylov iterations (%d residuals, %d LU solves, 0 "
			             "factorisations), %.2f s; from the dense Newton %.2e of the extent;%s\n", met ? "met" : "NOT met",
			             newton, krylov, residuals, solves,
			             std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count(),
			             distance( r, z ), per.c_str() );
		}
		std::printf( "PROBE dense band: %zu Newton steps, %zu factorisations, factor %.2f s, solve %.2f s in all\n",
		             dense.steps.size(), dense.timings.factorisations, dense.timings.factor, now.solveSeconds );
		std::fflush( stdout );
	}
}

namespace
{
	/// A band's distance from its field: its worst node's distance from psi~'s
	/// contour of its own level (InverseBandResult::normalGap), over the band's
	/// radial extent. Zero to the field's discretisation error for a band on
	/// the field.
	double bandOffField( meq::Run::InverseBandResult const &band )
	{
		double gap = 0.0;
		for ( double g : band.normalGap )
			gap = std::max( gap, std::fabs( g ) );
		auto const [ low, high ] = std::minmax_element( band.solution.radius.begin(), band.solution.radius.end() );
		double const extent = low != band.solution.radius.end() ? *high - *low : 0.0;
		return extent > 0.0 ? gap/extent : std::numeric_limits<double>::infinity();
	}

	/*
	 * A BAND IS SERVED ONLY ON ITS FIELD. The band's equations read psi~ on
	 * the band's four sides and nowhere inside, and they can have more than
	 * one solution: on gf1-jump's plane ends a Newton-Krylov band started
	 * from the band at half the densities converges, resolved and to a
	 * residual of 2e-15, to one 0.10 of its extent off psi~'s contours,
	 * against 2e-7 for the band from the rays (MEASUREMENTS.md M-771).
	 *
	 * bandOffFieldRetry: a warm-started band farther off than this, and
	 * than bandOffFieldGrowth times the band it started from, is solved again
	 * from the rays. Bands from the rays on the shipped mirrors and gf1-jump
	 * read 1.4e-7 to 6.3e-6, and 3.4e-4 and 2.1e-3 on gf1-jump's unadapted
	 * k = 3 and k = 2 meshes (M-772), so a retry costs one dense band where
	 * the field is coarse, and is never wrong.
	 *
	 * bandOffFieldRefusal: a band farther off than this is refused, however it
	 * was reached: a hundredth of its width is no field's discretisation
	 * error that any served line could meet a target through.
	 */
	constexpr double bandOffFieldRetry = 1.0e-4;
	constexpr double bandOffFieldGrowth = 16.0;
	constexpr double bandOffFieldRefusal = 1.0e-2;
}

/*
 * THE FAMILY OFF THE BAND at @a labels (psi_N, ascending; empty: the file's
 * MirrorLineCount evenly spaced): the band solved once per state and kept --
 * at its derived counts, or at the counts given, which is how a session holds
 * the ones it froze (MirrorGeometry::bandPsiNodes) -- each line read off it
 * (meq::inverseBandFamily()), and each line's distance from psi~'s contours at
 * its own nodes recorded as the extraction recorded its fit's.
 */
meq::MirrorGeometry meq::Run::Impl::bandFamily( std::vector<double> const &labels, std::size_t psiNodes,
                                                std::size_t sigmaNodes, std::size_t sigmaDomains,
                                                std::size_t lineNodes )
{
	auto differs = [ & ]( meq::InverseBandSolution const &solution )
	{
		std::size_t const domains = solution.sigmaAxis.interfaces.size() + 1;
		return ( psiNodes != 0 && psiNodes != solution.psiAxis.size() )
		       || ( sigmaNodes != 0 && sigmaNodes != solution.sigmaAxis.size()/domains )
		       || ( sigmaDomains != 0 && sigmaDomains != domains );
	};
	// THE RESTART FILE'S BAND, while the state is the file's: served, and
	// the next band starts from it (fileBand), posed on this run's solver
	// and source at its own edge, smoothness and rays' bracket.
	if ( fileBand )
	{
		if ( !solvedBand && solver->newtonIterations() == 0 )
		{
			auto installed = std::make_shared<meq::Run::InverseBandResult>( *fileBand );
			meq::BandWarmStartOptions rays = installed->rays;
			installed->problem = std::make_shared<meq::InverseBandProblem const>(
				bandProblem( installed->bandEdge, installed->ends, rays ) );
			solvedBand = installed;
			lastBand = solvedBand;
		}
		fileBand.reset();
	}
	if ( !solvedBand || differs( solvedBand->solution ) )
	{
		meq::Run::InverseBandRequest request;
		request.options.psiNodes = psiNodes;
		request.options.sigmaNodes = sigmaNodes;
		request.options.sigmaDomains = sigmaDomains;
		request.deliver = true;
		request.deliveredLabels = labels;
		request.deliveredNodes = lineNodes;
		// THE LAST STATE'S BAND AS THE START, at frozen counts that are its
		// own: a neighbouring state's band is a closer start than the rays,
		// and Newton ends on the same discrete solution to its step tolerance.
		// A start Newton cannot leave (a fold, the iterations out) is the
		// last state's and not this one's: the rays are tried after it.
		double const bandStart = elapsedSince( started );
		double const bandStartCpu = cpuNow();
		std::shared_ptr<meq::Run::InverseBandResult const> solved;
		// UNDER THE REPRODUCIBLE MODE every band is the dense Newton's from
		// the rays, a function of its state alone: two routes to one state
		// serve the same lines to the bit ([solver] TraceSolverReproducible,
		// the switch a bit-for-bit comparison of two solves turns on).
		bool const reproducible = solver->traceSolverReproducible() > 0;
		bool const krylov = config->getOutput().mirrorBandNewtonKrylov && !reproducible;
		if ( ( ( config->getOutput().mirrorBandWarmStart && !reproducible ) || krylov ) && psiNodes != 0
		     && sigmaNodes != 0 && lastBand && !differs( lastBand->solution ) )
		{
			meq::Run::InverseBandRequest warm = request;
			warm.startRadius = lastBand->solution.radius;
			warm.startZ = lastBand->solution.z;
			// Newton-Krylov on the last band's kept LU: nothing factored.
			if ( krylov && lastBand->solution.lastFactors )
			{
				warm.options.krylovPreconditioner
					= std::shared_ptr<meq::InverseBandSolution const>( lastBand, &lastBand->solution );
				warm.options.krylovMaxIterations =
					static_cast<std::size_t>( config->getOutput().mirrorBandKrylovIterations );
			}
			try
			{
				solved = std::make_shared<meq::Run::InverseBandResult const>( inverseBand( warm ) );
			}
			catch ( std::runtime_error const &failure )
			{
				if ( std::getenv( "MEQ_PROBE_BAND" ) ) // PROBE
					std::printf( "PROBE band warm start refused: %s\n", failure.what() );
			}
		}
		// A WARM BAND OFF ITS FIELD is solved again from the rays (above).
		if ( solved )
		{
			double const off = bandOffField( *solved );
			double const was = bandOffField( *lastBand );
			if ( off > bandOffFieldRetry && off > bandOffFieldGrowth*was )
			{
				std::fflush( stdout );
				std::fprintf( stderr,
				              "MEQ: the band started from the last state's lies %.3e of its extent off psi~'s "
				              "contours,\n     where that band lay %.3e: solved again from the rays "
				              "(MEASUREMENTS.md M-771)\n", off, was );
				solved.reset();
			}
		}
		solvedBand = solved ? solved : std::make_shared<meq::Run::InverseBandResult const>( inverseBand( request ) );
		if ( double const off = bandOffField( *solvedBand ); !( off <= bandOffFieldRefusal ) )
		{
			solvedBand.reset();
			char line[ 320 ];
			std::snprintf( line, sizeof line,
			               "meq::Run: the band lies %.3e of its extent off psi~'s contours, above %.0e: it solves "
			               "the band's equations and is not the field's band, so its lines are not served "
			               "(MEASUREMENTS.md M-771)", off, bandOffFieldRefusal );
			throw std::runtime_error( line );
		}
		// UNDER THE REPRODUCIBLE MODE A TANGENT FACTORS AT THE ANSWER: the
		// dense Newton's last LU is the iterate's before it, and a band that
		// came back without its LU (an exact restart) is refactorised at the
		// answer, so both routes take the same one.
		if ( reproducible )
			solvedBand->solution.factorsAtAnswer = false;
		if ( std::getenv( "MEQ_PROBE_CHORD" ) && lastBand && !differs( lastBand->solution ) ) // PROBE
		{
			meq::AccuracyConfig const &accuracy = config->getAccuracy();
			probeBandChord( *lastBand, *solvedBand,
			                accuracy.bandStep() > 0.0 ? accuracy.bandStep() : meq::bandStepToleranceFor( accuracy.target ) );
		}
		bandSolveSeconds += elapsedSince( started ) - bandStart;
		bandSolveCpuSeconds += cpuNow() - bandStartCpu;
		// Kept only where it is started from: it holds its factors, the
		// band's dense LU, beside the next state's.
		if ( config->getOutput().mirrorBandWarmStart || krylov || std::getenv( "MEQ_PROBE_CHORD" ) )
			lastBand = solvedBand;
		if ( std::getenv( "MEQ_PROBE_BAND" ) ) // PROBE
			std::printf( "PROBE band served: %s, %zu Newton steps, %zu factorisations (%zu refactorisations), %zu Krylov "
			             "iterations, %.2f s\n",
			             solvedBand->solution.factorsAtAnswer ? "dense" : "Newton-Krylov",
			             solvedBand->solution.steps.size(), solvedBand->solution.timings.factorisations,
			             solvedBand->solution.krylovRefactorisations, solvedBand->solution.krylovIterations,
			             solvedBand->solveSeconds );
		if ( std::getenv( "MEQ_PROBE_BAND" ) ) // PROBE: the band solve's legs, wall (busy cores)
		{
			meq::InverseBandTimings const &t = solvedBand->solution.timings;
			auto busy = []( double cpu, double wall ) { return wall > 0.0 ? cpu/wall : 0.0; };
			std::printf( "PROBE band legs: residual %.2f s (%.1f), assembly %.2f (%.1f), factor %.2f (%.1f), "
			             "triangular %.2f (%.1f), GMRES own %.2f (%.1f), folds %.2f\n",
			             t.residual, busy( t.residualCpu, t.residual ), t.assembly, busy( t.assemblyCpu, t.assembly ),
			             t.factor, busy( t.factorCpu, t.factor ), t.triangular, busy( t.triangularCpu, t.triangular ),
			             t.krylov, busy( t.krylovCpu, t.krylov ), t.folds );
		}
	}
	double const readStart = elapsedSince( started );
	double const readStartCpu = cpuNow();
	meq::Run::InverseBandResult const &band = *solvedBand;
	ensurePostProcessed();
	meq::BandFamilyOptions const options = familyOptions( labels, lineNodes,
	                                                      continuousPoloidal( solver->continuousFlux() ) );
	meq::MirrorGeometry family = meq::inverseBandFamily( band.solution, band.psiInner, band.psiBoundary,
	                                                     band.bandEdge, config->getSource().axialEdge,
	                                                     band.innerVolumeOffset, band.ends, options );
	meq::BandFlux const flux = bandFlux();
	for ( meq::MirrorFieldLine &line : family.lines )
	{
		std::vector<double> psi, dR, dZ;
		flux( line.radius, line.z, psi, dR, dZ );
		for ( std::size_t j = 0; j < psi.size(); ++j )
		{
			double const gap = std::abs( psi[ j ] - line.psi );
			line.worstResidual = std::max( line.worstResidual, gap );
			line.fitDistance = std::max( line.fitDistance, gap/std::hypot( dR[ j ], dZ[ j ] ) );
		}
	}
	// A LINE WITHOUT ONE WELL IS SERVED AND SAID: a bounce average along it is
	// refused, and whether the well is the plasma's or the mesh's the run
	// cannot tell.
	{
		auto const without = []( meq::MirrorFieldLine const &line )
		{ return ( line.status & meq::MirrorNotOneWell ) != 0; };
		auto const first = std::find_if( family.lines.begin(), family.lines.end(), without );
		if ( first != family.lines.end() )
		{
			std::fflush( stdout );
			std::fprintf( stderr,
			              "MEQ: warning: along %td of %zu field lines B does not have exactly one minimum between the\n"
			              "     throats, or R exactly one maximum, first at psi_N = %.4g: a bounce average along such\n"
			              "     a line is refused.\n"
			              "     Refine the mesh or raise the degree if the machine has one well.\n",
			              std::count_if( family.lines.begin(), family.lines.end(), without ), family.lines.size(),
			              first->normalisedFlux );
		}
	}
	bandReadSeconds += elapsedSince( started ) - readStart;
	bandReadCpuSeconds += cpuNow() - readStartCpu;
	return family;
}

meq::BandFamilyOptions meq::Run::Impl::familyOptions( std::vector<double> const &labels, std::size_t lineNodes,
                                                      std::shared_ptr<mfem::GridFunction const> poloidal )
{
	meq::OutputConfig const &output = config->getOutput();
	meq::BandFamilyOptions options;
	options.labels = labels;
	options.lines = static_cast<std::size_t>( output.mirrorLineCount );
	options.nodes = lineNodes != 0 ? lineNodes : static_cast<std::size_t>( output.mirrorNodeCount );
	options.statusTolerance = output.mirrorStatusTolerance;
	options.fieldDegree = mirrorDecisions.fieldDegree;
	/*
	 * B FITTED TO q~, THE CONTINUOUS FLUX, ALONG THE LINE (the user,
	 * 2026-11-26 and 2026-12-23), and evenly about the midplane off a band
	 * that is its own image (bandProblemOf()). q~ is
	 * interpolated by moments from psi*, psihat and q* (ContinuousField.hpp)
	 * and is single-valued across element faces, where q_h jumps: a node
	 * crossing a face moved B_j by the jump, and E' was one-sided there
	 * (MC-6). Its slope still jumps at a face, which makes wells along a line
	 * no deeper than the mesh's error, and the fit (InverseBandFamily.cpp's
	 * FitRule) drops them. q~ relabelled to B is sampled with its gradient by
	 * meq::GridSampler, psi_c's field added back: the geometry is the band's,
	 * |B| is the solve's. Read off the map's derivatives instead, B carries the
	 * data's round-off amplified by about N^2 (MEASUREMENTS.md M-585).
	 * Host-side, as the .nc's B is: a few thousand points a family.
	 */
	options.field = [ this, poloidal ]( std::vector<double> const &radius, std::vector<double> const &z,
	                                    std::vector<double> &bR, std::vector<double> &bZ )
	{
		sampleField( radius, z, *poloidal, true, bR, bZ );
	};
	/*
	 * q~'s GRADIENT: the element's own, of B = the relabelled continuous
	 * flux, at each point's reference point (the Taylor step's, past
	 * Gamma_h), and the conductors' in closed form
	 * (meq::ConductorField::poloidalFieldGradient()). B_j's derivative
	 * across lines reads it at the nodes, and the family's tangent at its
	 * read points.
	 */
	Impl *self = this;
	options.gradient = [ self, poloidal ]( std::vector<double> const &radius, std::vector<double> const &z,
	                                       std::vector<double> &bRR, std::vector<double> &bRZ,
	                                       std::vector<double> &bZR, std::vector<double> &bZZ )
	{
		self->sampleFieldGradient( radius, z, *poloidal, true, bRR, bRZ, bZR, bZZ );
	};
	// Its second derivatives: what E'' of the nodes' dB/dpsi moves grad| B | by.
	options.hessian = [ self, poloidal ]( std::vector<double> const &radius, std::vector<double> const &z,
	                                      std::array<std::vector<double>, 6> &out )
	{
		self->sampleFieldHessian( radius, z, *poloidal, true, out );
	};
	meq::PressureSource const *const held = heldSource();
	if ( held == nullptr && solver->anisotropy() == nullptr )
		return options;
	/*
	 * UNDER AN ANISOTROPY q~ IS ( 1 - Delta ) B: B is the field that gives
	 * | q~ | at the point's own psi~, along q~, and its gradient that map's
	 * (PressureSource::fieldOf() for a held plasma, meq::fieldAlong() for
	 * [source.anisotropy]). The second derivatives are a tangent's, which
	 * neither has.
	 */
	auto const fieldOf = [ held, solving = solver.get() ]( double r, double zz, double psi, double psiR, double psiZ,
	                                                       meq::PoloidalVector const &flux )
	{
		if ( held != nullptr )
			return held->fieldOf( r, zz, psi, psiR, psiZ, flux );
		meq::FieldAtFlux const at = meq::fieldAtFlux( solving->anisotropyPoint( r, zz, psi, true ),
		                                              std::hypot( flux.r, flux.z ) );
		if ( !at.found )
			throw std::runtime_error( "meq::Run: no B gives | q | = " + std::to_string( std::hypot( flux.r, flux.z ) )
			                          + " T at ( " + std::to_string( r ) + ", " + std::to_string( zz )
			                          + " ) under [source.anisotropy]" );
		return meq::fieldAlong( at, flux, psiR, psiZ );
	};
	options.hessian = nullptr;
	// A closure's tables are in | z |, with a corner at z = 0 that B takes up.
	options.midplaneCorner = config->getSource().anisotropy.isClosure();
	auto const potential = std::make_shared<meq::BandFlux const>( bandFlux() );
	options.field = [ fieldOf, potential, flux = options.field ]( std::vector<double> const &radius, std::vector<double> const &z,
	                                                           std::vector<double> &bR, std::vector<double> &bZ )
	{
		flux( radius, z, bR, bZ );
		std::vector<double> psi, psiR, psiZ;
		( *potential )( radius, z, psi, psiR, psiZ );
		forEachIndex( psi.size(), [ & ]( std::size_t m )
		{
			meq::PoloidalVector const b = fieldOf( radius[ m ], z[ m ], psi[ m ], psiR[ m ], psiZ[ m ], { bR[ m ], bZ[ m ] } );
			bR[ m ] = b.r;
			bZ[ m ] = b.z;
		} );
	};
	options.gradient = [ self, poloidal, fieldOf, potential, gradient = options.gradient ](
		std::vector<double> const &radius, std::vector<double> const &z, std::vector<double> &bRR, std::vector<double> &bRZ,
		std::vector<double> &bZR, std::vector<double> &bZZ )
	{
		gradient( radius, z, bRR, bRZ, bZR, bZZ );
		std::vector<double> qR, qZ, psi, psiR, psiZ;
		self->sampleField( radius, z, *poloidal, true, qR, qZ );
		( *potential )( radius, z, psi, psiR, psiZ );
		forEachIndex( psi.size(), [ & ]( std::size_t m )
		{
			meq::PoloidalVector const b = fieldOf( radius[ m ], z[ m ], psi[ m ], psiR[ m ], psiZ[ m ],
			                                             { qR[ m ], qZ[ m ], bRR[ m ], bRZ[ m ], bZR[ m ], bZZ[ m ] } );
			bRR[ m ] = b.rByR;
			bRZ[ m ] = b.rByZ;
			bZR[ m ] = b.zByR;
			bZZ[ m ] = b.zByZ;
		} );
	};
	return options;
}

meq::GridSampler meq::Run::Impl::fieldSampler( std::vector<double> const &radius, std::vector<double> const &z ) const
{
	meq::GridSampler sampler( *solveMesh, radius, z );
	if ( shape )
	{
		meq::BoundaryShape const *curve = shape.get();
		sampler.extendOutward( 1.0,
			[ curve ]( double r, double zz ) { return curve->levelSet( r, zz ) <= 0.0; },
			[ curve ]( double r, double zz ) { return -curve->levelSet( r, zz ); } );
	}
	return sampler;
}

namespace
{
	/// @a add( i, x ) at every located node of @a sampler, threaded, each its
	/// own entries; the first exception is rethrown after the loop.
	template<typename Add>
	void atLocatedNodes( meq::GridSampler const &sampler, Add const &add )
	{
		std::exception_ptr failure;
		MEQ_OMP( parallel for schedule( dynamic ) if ( ::meq::hostLoopsAreSafe() ) )
		for ( int i = 0; i < sampler.nodesR(); ++i )
		{
			if ( !sampler.located( i, 0 ) )
				continue;
			try
			{
				add( static_cast<std::size_t>( i ), sampler.nodeR( i, 0 ), sampler.nodeZ( i, 0 ) );
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqRunLocatedNodes ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}
		if ( failure )
			std::rethrow_exception( failure );
	}
}

void meq::Run::Impl::sampleFieldGradient( std::vector<double> const &radius, std::vector<double> const &z,
                                          mfem::GridFunction const &poloidal, bool withConductors,
                                          std::vector<double> &bRR, std::vector<double> &bRZ,
                                          std::vector<double> &bZR, std::vector<double> &bZZ )
{
	// q~'s element gradient at each point's reference point (the Taylor
	// step's, past Gamma_h), the conductors' in closed form.
	meq::GridSampler const sampler = fieldSampler( radius, z );
	double const outside = std::numeric_limits<double>::quiet_NaN();
	sampler.sampleComponentGradient( poloidal, 0, bRR, bRZ, outside );
	sampler.sampleComponentGradient( poloidal, 1, bZR, bZZ, outside );
	if ( withConductors && conductorField )
	{
		meq::ConductorField const *field = conductorField.get();
		atLocatedNodes( sampler, [ & ]( std::size_t k, double r, double zz )
		{
			double rr = 0.0, rz = 0.0, zr = 0.0, zzz = 0.0;
			field->poloidalFieldGradient( r, zz, rr, rz, zr, zzz );
			bRR[ k ] += rr;
			bRZ[ k ] += rz;
			bZR[ k ] += zr;
			bZZ[ k ] += zzz;
		} );
	}
}

void meq::Run::Impl::sampleFieldHessian( std::vector<double> const &radius, std::vector<double> const &z,
                                         mfem::GridFunction const &poloidal, bool withConductors,
                                         std::array<std::vector<double>, 6> &out )
{
	meq::GridSampler const sampler = fieldSampler( radius, z );
	double const outside = std::numeric_limits<double>::quiet_NaN();
	sampler.sampleComponentHessian( poloidal, 0, out[ 0 ], out[ 1 ], out[ 2 ], outside );
	sampler.sampleComponentHessian( poloidal, 1, out[ 3 ], out[ 4 ], out[ 5 ], outside );
	if ( withConductors && conductorField )
	{
		meq::ConductorField const *field = conductorField.get();
		atLocatedNodes( sampler, [ & ]( std::size_t k, double r, double zz )
		{
			double h[ 6 ] = {};
			field->poloidalFieldHessian( r, zz, h[ 0 ], h[ 1 ], h[ 2 ], h[ 3 ], h[ 4 ], h[ 5 ] );
			for ( std::size_t c = 0; c < 6; ++c )
				out[ c ][ k ] += h[ c ];
		} );
	}
}

void meq::Run::Impl::sampleField( std::vector<double> const &radius, std::vector<double> const &z,
                                  mfem::GridFunction const &poloidal, bool withConductors,
                                  std::vector<double> &bR, std::vector<double> &bZ )
{
	// sampleAnswer()'s B, line for line: the Taylor step past Gamma_h where
	// the curved path has a sliver, the conductors' B added at located
	// nodes. Linear in @a poloidal, so a direction of q_h is sampled by it
	// with withConductors false.
	meq::GridSampler sampler( *solveMesh, radius, z );
	if ( shape )
	{
		meq::BoundaryShape const *curve = shape.get();
		sampler.extendOutward( 1.0,
			[ curve ]( double r, double zz ) { return curve->levelSet( r, zz ) <= 0.0; },
			[ curve ]( double r, double zz ) { return -curve->levelSet( r, zz ); } );
	}
	double const outside = std::numeric_limits<double>::quiet_NaN();
	sampler.sampleComponentWithGradient( poloidal, 0, bR, outside );
	sampler.sampleComponentWithGradient( poloidal, 1, bZ, outside );
	// The conductors' B in closed form, point by point over threads: a sum
	// over every filament at each of a family's hundreds of thousands of
	// points, each writing its own.
	if ( withConductors && conductorField )
		forEachIndex( static_cast<std::size_t>( sampler.nodesR() ), [ & ]( std::size_t at )
		{
			int const i = static_cast<int>( at );
			if ( !sampler.located( i, 0 ) )
				return;
			double dbR = 0.0, dbZ = 0.0;
			conductorField->poloidalField( sampler.nodeR( i, 0 ), sampler.nodeZ( i, 0 ), dbR, dbZ );
			bR[ at ] += dbR;
			bZ[ at ] += dbZ;
		} );
}

/*
 * THE TRACED EXTRACTION (meq::extractMirrorGeometry()) at the file's Mirror*
 * keys: traced on the pair the closed family traces (the band between Gamma_h
 * and Gamma included), B read by eq.at()'s own sampling. Not the run's
 * output: the instrument the band's family is cross-checked against.
 */
meq::MirrorGeometry meq::Run::Impl::extractedMirror()
{
	meq::OutputConfig const &output = config->getOutput();
	meq::SourceConfig const &source = config->getSource();
	ensurePostProcessed();
	// A line is a contour of psi~, along which q is only the direction: under an
	// anisotropy q is ( 1 - Delta ) grad psi/R, the same direction. The tracer
	// built on the solver refuses one, its averages reading |q| as B; the lines'
	// B is samplesAt()'s, the anisotropy divided out.
	meq::ContourTracer tracer( solver->continuousPotential(), solver->continuousFlux() );
	tracer.setConductorField( solver->conductorField() );
	tracer.setTolerance( config->getAccuracy().tracer() );
	if ( gammaHMarker && path )
		tracer.setBandExtension( meq::BandExtension::TransferLift, *gammaHMarker, path.get() );

	// The midplane bracket: the answer's own crossing, R_0( Psi ) on [ 0, 1 ].
	std::vector<meq::Knot> const crossing = answerCrossing();
	double low = std::numeric_limits<double>::infinity();
	double high = -std::numeric_limits<double>::infinity();
	for ( meq::Knot const &knot : crossing )
	{
		low = std::min( low, knot.value );
		high = std::max( high, knot.value );
	}

	meq::MirrorGeometryOptions options;
	options.axialEdge = source.axialEdge;
	options.bandEdge = 0.0;   // the whole plasma, label to label
	options.midplaneLow = low;
	options.midplaneHigh = high;
	options.polynomialDegree = config->getDiscretisation().polynomialDegree;
	options.lines = static_cast<std::size_t>( output.mirrorLineCount );
	options.nodes = static_cast<std::size_t>( output.mirrorNodeCount );
	options.statusTolerance = output.mirrorStatusTolerance;
	// THE ENDS THE SOLVE HAS are the planes |z| = AxialEdge, meshed or not
	// (meq::throatPlane()): options' lowerEnd and upperEnd stay empty.

	meq::MirrorField const field = [ this ]( std::vector<double> const &radius,
	                                         std::vector<double> const &z,
	                                         std::vector<double> &bR, std::vector<double> &bZ )
	{
		meq::Run::Samples const found = samplesAt( radius, z );
		bR = found.bR;
		bZ = found.bZ;
	};
	return meq::extractMirrorGeometry( tracer, field, solver->psiAxis(), solver->psiBoundary(), options );
}

meq::MirrorGeometry meq::Run::extractedMirrorGeometry()
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::extractedMirrorGeometry(): there is no solved state" );
	if ( !impl->config->getSource().supportIsBox() )
		throw std::logic_error( "meq::Run::extractedMirrorGeometry(): the open field lines are a box mirror's" );
	return impl->extractedMirror();
}

meq::Run::ContentMomentReading meq::Run::contentMomentsOn( std::optional<ContentMomentRule> const &rule )
{
	if ( stage != Stage::Solved && stage != Stage::Written )
		throw std::logic_error( "meq::Run::contentMomentsOn(): there is no solved state" );
	meq::GradShafranovSolver const &solver = *impl->solver;
	if ( solver.contentSource() == nullptr )
		throw std::logic_error( "meq::Run::contentMomentsOn(): the run has no content source" );
	std::optional<meq::GradShafranovSolver::MomentRule> given;
	if ( rule )
	{
		given.emplace();
		given->order = rule->order;
		given->interfaceOrder = rule->interfaceOrder;
		given->bisect = !rule->quadtree;
		given->strips = rule->quadtree ? 0 : 1;
	}
	std::vector<meq::GradShafranovSolver::PlasmaPoint> points;
	solver.momentPoints( solver.state(), points, nullptr, given ? &*given : nullptr );
	ContentMomentReading out;
	out.points = points.size();
	out.moments = solver.contentMomentsOn( points, false );
	return out;
}

namespace
{
	/*
	 * THE BAND A BOX'S STATE SERVED, IN THE .nc BESIDE THE STATE: what an
	 * exact restart from the file serves again, as one from a snapshot does
	 * (Impl::resolve()), so that its lines are the session's to the bit
	 * whichever route ([output] MirrorBandNewtonKrylov) solved the band.
	 * Every field of meq::Run::InverseBandResult but its LU, its problem,
	 * its ends and its timings: the problem and ends are posed again on the
	 * restarted run's own solver (bandProblem()), and the LU is refactorised
	 * at the answer on demand, as a snapshot's is. With the decisions the
	 * band was solved at, so that the restarted session freezes the same
	 * ones and serves this band rather than re-solving it. Variables and
	 * attributes are all inverse_band_*; the integers are stored as doubles,
	 * exactly.
	 */
	void writeInverseBand( meq::NetCDFWriter &writer, meq::Run::InverseBandResult const &band,
	                       meq::MirrorDecisions const &decisions )
	{
		meq::InverseBandSolution const &s = band.solution;
		std::string const p = "inverse_band_";
		auto counts = []( std::vector<std::size_t> const &values )
		{
			return std::vector<double>( values.begin(), values.end() );
		};
		auto axis = [ & ]( std::string const &name, meq::BandAxis const &a )
		{
			writer.vector( p + name, p + name + "_nodes", a.nodes,
			               "the band's " + name + " nodes", "" );
			writer.vector( p + name + "_derivative_entry", p + name + "_derivative", a.derivative,
			               "the band's differentiation matrix in " + name + ", row by row", "" );
			writer.attribute( p + name + "_periodic", a.periodic ? 1.0 : 0.0 );
			if ( !a.interfaces.empty() )
				writer.vector( p + name + "_interface", p + name + "_interfaces", counts( a.interfaces ),
				               "the first node of each of the band's " + name + " domains after the first", "" );
		};
		axis( "psi", s.psiAxis );
		axis( "sigma", s.sigmaAxis );
		writer.vector( p + "node", p + "radius", s.radius, "the band's nodes' R, psi-major", "m" );
		writer.vector( p + "node", p + "z", s.z, "the band's nodes' z, psi-major", "m" );
		writer.vector( p + "node", p + "jacobian", s.jacobian, "the band's D at its nodes", "" );
		if ( band.fluxGap.size() == s.radius.size() && band.normalGap.size() == s.radius.size() )
		{
			writer.vector( p + "node", p + "flux_gap", band.fluxGap,
			               "psi~ at each node less its line's psi", "Wb/rad" );
			writer.vector( p + "node", p + "normal_gap", band.normalGap,
			               "the flux gap over | grad psi~ |", "m" );
		}
		writer.vector( p + "psi", p + "length", s.length, "L( psi ) at each psi node", "" );
		if ( !s.steps.empty() )
		{
			std::vector<double> residual, step, damping;
			for ( meq::InverseBandStep const &one : s.steps )
			{
				residual.push_back( one.residual );
				step.push_back( one.step );
				damping.push_back( one.damping );
			}
			writer.vector( p + "step", p + "step_residual", residual, "each Newton step's residual", "" );
			writer.vector( p + "step", p + "step_size", step, "each Newton step's size", "" );
			writer.vector( p + "step", p + "step_damping", damping, "each Newton step's damping", "" );
		}
		if ( !s.rungs.empty() )
		{
			std::vector<double> psiNodes, sigmaNodes, psiTail, sigmaTail, gap, delivered, steps;
			for ( meq::InverseBandRung const &rung : s.rungs )
			{
				psiNodes.push_back( static_cast<double>( rung.psiNodes ) );
				sigmaNodes.push_back( static_cast<double>( rung.sigmaNodes ) );
				psiTail.push_back( rung.psiTail );
				sigmaTail.push_back( rung.sigmaTail );
				gap.push_back( rung.gap );
				delivered.push_back( rung.deliveredChange );
				steps.push_back( static_cast<double>( rung.newtonSteps ) );
			}
			writer.vector( p + "rung", p + "rung_psi_nodes", psiNodes, "each rung's psi nodes", "" );
			writer.vector( p + "rung", p + "rung_sigma_nodes", sigmaNodes, "each rung's sigma nodes a domain", "" );
			writer.vector( p + "rung", p + "rung_psi_tail", psiTail, "each rung's psi tail", "" );
			writer.vector( p + "rung", p + "rung_sigma_tail", sigmaTail, "each rung's sigma tail", "" );
			writer.vector( p + "rung", p + "rung_gap", gap, "each rung's worst contour gap", "" );
			writer.vector( p + "rung", p + "rung_delivered_change", delivered,
			               "each rung's delivered change", "" );
			writer.vector( p + "rung", p + "rung_newton_steps", steps, "each rung's Newton steps", "" );
		}
		writer.attribute( p + "psi_inner", band.psiInner );
		writer.attribute( p + "psi_boundary", band.psiBoundary );
		writer.attribute( p + "edge", band.bandEdge );
		writer.attribute( p + "inner_volume_offset", band.innerVolumeOffset );
		writer.attribute( p + "smooth_ends", band.ends.smooth ? 1.0 : 0.0 );
		writer.attribute( p + "rays_radius_low", band.rays.radiusLow );
		writer.attribute( p + "rays_radius_high", band.rays.radiusHigh );
		writer.attribute( p + "ray_samples", static_cast<double>( band.rays.raySamples ) );
		writer.attribute( p + "extent", s.extent );
		writer.attribute( p + "up_down_symmetric", s.upDownSymmetric ? 1.0 : 0.0 );
		writer.attribute( p + "unmet_delivered_change", s.unmetDeliveredChange );
		writer.attribute( p + "delivered_tolerance", s.deliveredTolerance );
		writer.attribute( p + "unmet_group", static_cast<double>( s.unmetGroup ) );
		writer.attribute( p + "unmet_entry", static_cast<double>( s.unmetEntry ) );
		writer.attribute( p + "unmet_group_size", static_cast<double>( s.unmetGroupSize ) );
		writer.attribute( p + "krylov_refactorisations", static_cast<double>( s.krylovRefactorisations ) );
		writer.attribute( p + "krylov_iterations", static_cast<double>( s.krylovIterations ) );
		if ( decisions.complete() )
		{
			writer.vector( p + "decision_line", p + "decision_lines", decisions.lines,
			               "psi_N of each line the session decided", "" );
			writer.attribute( p + "decision_nodes", static_cast<double>( decisions.nodes ) );
			writer.attribute( p + "decision_psi_nodes", static_cast<double>( decisions.bandPsiNodes ) );
			writer.attribute( p + "decision_sigma_nodes", static_cast<double>( decisions.bandSigmaNodes ) );
			writer.attribute( p + "decision_sigma_domains", static_cast<double>( decisions.bandSigmaDomains ) );
			writer.attribute( p + "decision_field_degree", static_cast<double>( decisions.fieldDegree ) );
		}
	}

	/// writeInverseBand()'s band read back, without its problem, ends and
	/// LU (Impl::installFileBand() poses them), and its decisions where the
	/// file has them.
	meq::Run::InverseBandResult readInverseBand( meq::StoredEquilibrium const &file,
	                                             meq::MirrorDecisions &decisions )
	{
		std::string const p = "inverse_band_";
		auto column = [ & ]( std::string const &name ) { return file.inverseBandColumn( p + name ); };
		auto number = [ & ]( std::string const &name ) { return file.inverseBandAttribute( p + name ); };
		auto whole = [ & ]( std::string const &name ) { return static_cast<std::size_t>( number( name ) ); };
		auto counts = [ & ]( std::string const &name )
		{
			std::vector<double> const values = column( name );
			std::vector<std::size_t> out;
			for ( double v : values )
				out.push_back( static_cast<std::size_t>( v ) );
			return out;
		};
		auto axis = [ & ]( std::string const &name, meq::BandAxis &a )
		{
			a.nodes = column( name + "_nodes" );
			a.derivative = column( name + "_derivative" );
			a.periodic = number( name + "_periodic" ) != 0.0;
			a.interfaces = counts( name + "_interfaces" );
		};
		meq::Run::InverseBandResult band;
		meq::InverseBandSolution &s = band.solution;
		axis( "psi", s.psiAxis );
		axis( "sigma", s.sigmaAxis );
		s.radius = column( "radius" );
		s.z = column( "z" );
		s.jacobian = column( "jacobian" );
		s.length = column( "length" );
		band.fluxGap = column( "flux_gap" );
		band.normalGap = column( "normal_gap" );
		{
			std::vector<double> const residual = column( "step_residual" ), step = column( "step_size" ),
			                          damping = column( "step_damping" );
			for ( std::size_t i = 0; i < residual.size(); ++i )
				s.steps.push_back( meq::InverseBandStep{ residual[ i ], step[ i ], damping[ i ] } );
		}
		{
			std::vector<double> const psiNodes = column( "rung_psi_nodes" ), sigmaNodes = column( "rung_sigma_nodes" ),
			                          psiTail = column( "rung_psi_tail" ), sigmaTail = column( "rung_sigma_tail" ),
			                          gap = column( "rung_gap" ), delivered = column( "rung_delivered_change" ),
			                          steps = column( "rung_newton_steps" );
			for ( std::size_t i = 0; i < psiNodes.size(); ++i )
			{
				meq::InverseBandRung rung;
				rung.psiNodes = static_cast<std::size_t>( psiNodes[ i ] );
				rung.sigmaNodes = static_cast<std::size_t>( sigmaNodes[ i ] );
				rung.psiTail = psiTail[ i ];
				rung.sigmaTail = sigmaTail[ i ];
				rung.gap = gap[ i ];
				rung.deliveredChange = delivered[ i ];
				rung.newtonSteps = static_cast<std::size_t>( steps[ i ] );
				s.rungs.push_back( rung );
			}
		}
		band.psiInner = number( "psi_inner" );
		band.psiBoundary = number( "psi_boundary" );
		band.bandEdge = number( "edge" );
		band.innerVolumeOffset = number( "inner_volume_offset" );
		band.ends.smooth = number( "smooth_ends" ) != 0.0;
		band.rays.radiusLow = number( "rays_radius_low" );
		band.rays.radiusHigh = number( "rays_radius_high" );
		band.rays.raySamples = whole( "ray_samples" );
		s.extent = number( "extent" );
		// A file without it is of a band solved whole.
		s.upDownSymmetric = file.hasInverseBandAttribute( p + "up_down_symmetric" )
		                    && number( "up_down_symmetric" ) != 0.0;
		s.unmetDeliveredChange = number( "unmet_delivered_change" );
		s.deliveredTolerance = number( "delivered_tolerance" );
		s.unmetGroup = whole( "unmet_group" );
		s.unmetEntry = whole( "unmet_entry" );
		s.unmetGroupSize = whole( "unmet_group_size" );
		s.krylovRefactorisations = whole( "krylov_refactorisations" );
		s.krylovIterations = whole( "krylov_iterations" );
		// As a snapshot's band: no LU, refactorised at the answer on demand.
		s.factorsAtAnswer = false;
		decisions = meq::MirrorDecisions{};
		if ( !column( "decision_lines" ).empty() )
		{
			decisions.lines = column( "decision_lines" );
			decisions.nodes = whole( "decision_nodes" );
			decisions.bandPsiNodes = whole( "decision_psi_nodes" );
			decisions.bandSigmaNodes = whole( "decision_sigma_nodes" );
			decisions.bandSigmaDomains = whole( "decision_sigma_domains" );
			// A file without it leaves the decisions incomplete, and this run
			// makes its own.
			if ( file.hasInverseBandAttribute( p + "decision_field_degree" ) )
				decisions.fieldDegree = whole( "decision_field_degree" );
		}
		return band;
	}
}

int meq::Run::Impl::write()
{
	// ---- write ---------------------------------------------------------
	try
	{
		meq::OutputConfig const &output = config->getOutput();
		std::string const stem = restartStem.empty()
			? output.directory + "/" + output.prefix : restartStem;

		/*
		 * psi* IS WHAT MEQ REPORTS, SO IT IS POST-PROCESSED ON EVERY RUN AND NOT
		 * ONLY ON AN ADAPTIVE ONE.
		 *
		 * psi_h lives in P_k; psi* is the element-local post-processing of it in
		 * P_(k+1), and it converges at k+2 rather than k+1 -- measured 47x, 113x
		 * and 125x smaller than psi_h on the finest mesh at k = 1, 2, 3. It costs
		 * one small dense solve per element, once, against a Newton iteration
		 * that has already done far more, so there is no configuration in which
		 * reporting the worse field is the right trade.
		 *
		 * THE GUARD IS NOT DEFENSIVE, IT IS ARITHMETIC. The adaptive loop has
		 * already called postProcess() on this very solver -- eq (20) builds four
		 * of its five terms on psi* -- and every exit from that loop is after the
		 * call, so on that path this would otherwise be the second reconstruction
		 * of the same state.
		 *
		 * AND THE HAZARD, WHICH IS NEW IN KIND RATHER THAN IN DEGREE. psi* comes
		 * from MFEM's MixedSystemForm::Reconstruct(). The local problem is a pure
		 * Neumann one and its mean-value constraint is what regularises it; that
		 * regularisation was once SKIPPED wherever a non-linear potential
		 * integrator was merely present, so on any element where dF/dpsi vanishes
		 * -- which a tabulated profile with a flat segment produces routinely --
		 * the local matrix was factored singular and psi* there was a different
		 * function, 20x to 64x out. It is PER ELEMENT, so no whole-domain norm
		 * can see it. The fix is "The postprocessing closes on the element
		 * average, always", and it is on the gf-hdg-dev branch and on NO OTHER:
		 * an MFEM built without it loses this silently. See INSTALL.md for which
		 * branches MEQ-integration must contain, and CLAUDE_HDGGS.md's "Post-processing
		 * is back" for the measurement.
		 *
		 * Until today that defect could only reach the error estimator, and a
		 * blunt estimator refines the wrong elements. It now reaches the .nc and
		 * the .vtu -- the primary outputs -- so the regression that catches it,
		 * NewtonConvergence.cpp's
		 * thePostProcessedPotentialIsCorrectWhereTheJacobianVanishes, is guarding
		 * the answer MEQ reports rather than the mesh it refines.
		 */
		ensurePostProcessed();

		// psi_h AND NOT psi*, AND THAT ASYMMETRY IS DELIBERATE. These three files
		// are the .gf restart format: "<stem>_psi.gf" is read back into the
		// degree-k potential space of a solver built from the same configuration,
		// and psi* is degree k+1 -- it does not fit, and a "consistency" edit
		// putting it here would break restart rather than improve it. psi* is
		// written beside them, in its own file, on the next line.
		//
		// ONLY WHEN ASKED FOR. The .nc below carries the same mesh text and the
		// same coefficients, so it is the restart too, and meq-convert writes
		// these four from it byte for byte.
		if ( wantGridFunctions )
		{
			meq::writeMfem( stem, *solveMesh, solver->potential(), solver->flux() );
			meq::writePostProcessed( stem, solver->postProcessedPotential() );
		}

		/*
		 * AND UNDER A SPLIT, A FOURTH `.gf` THAT IS THE PHYSICAL FLUX -- FOR
		 * LOOKING AT, AND NOT FOR RESTARTING FROM.
		 *
		 * Under the split the `.gf` is a VIEWING artefact and the `.nc` is the
		 * restart. The three
		 * files above are unchanged and still hold `psi_p`, because they are
		 * MFEM's format and MEQ should not redefine it -- open one in GLVis
		 * under `[conductors] Model` and the picture is a remainder, with a
		 * hole where each conductor is.
		 *
		 * **THE LOSS IS REAL AND IS WHY THIS IS NOT THE RESTART.** `psi_c` has
		 * no representation in `V_h`; for a filament it is logarithmic at the
		 * conductor. What is written here is `psi_h + I_h( psi_c )`, exact at
		 * every node and an interpolation between them -- which is the right
		 * trade for a picture and the wrong one for a restart, where the `.nc`
		 * carries the remainder and the conductors that reconstruct `psi_c`
		 * exactly at any point.
		 *
		 * NAMED `_psi_total.gf` so that the name says which it is, which is
		 * the one thing the format itself cannot say.
		 */
		if ( conductorField && wantGridFunctions )
		{
			mfem::GridFunction total;
			solver->totalPotential( total );
			std::string const totalPath = stem + "_psi_total.gf";
			std::ofstream totalStream( totalPath );
			if ( totalStream )
			{
				totalStream.precision( 17 );
				total.Save( totalStream );
			}
			else
				std::fprintf( stderr,
					"MEQ: warning: cannot write %s; the remainder in "
					"%s_psi.gf is unaffected\n",
					totalPath.c_str(), stem.c_str() );
		}

		// B_poloidal, a RELABELLING of the solved flux and not a derivative of
		// psi -- B_R = -q_z, B_Z = +q_r. That is the payoff for the mixed
		// method: the field comes out at the same order as the potential
		// rather than one order down. See Field.hpp.
		mfem::GridFunction field( solver->flux().FESpace() );
		meq::poloidalField( solver->flux(), field );
		// The .nc's grid samples q relabelled and divides at its own nodes;
		// under [source.anisotropy] what is drawn is B, put in place after it.

		// The grid is [output] GridNR x GridNZ, NOT the mesh's NR/NZ -- those are
		// pre-refinement cell counts of the SOLVE and have nothing to do with
		// how finely the answer should be sampled for a plot.
		//
		// It spans GAMMA's bounding box where there is one, not the background
		// box: on the curved path most of the background lies outside the plasma
		// and sampling it would spend the grid on NaN.
		double gridRMin = config->getMesh().minRadius, gridRMax = config->getMesh().maxRadius;
		double gridZMin = config->getMesh().zMin, gridZMax = config->getMesh().zMax;
		if ( shape )
			shape->boundingBox( gridRMin, gridRMax, gridZMin, gridZMax );
		else if ( config->getMesh().fromFile() )
		{
			/*
			 * A MESH FROM A FILE CARRIES NO RMin..ZMax, SO THE GRID TAKES THE
			 * MESH'S OWN BOUNDING BOX.
			 *
			 * Those four keys describe the box `[mesh]` would have BUILT, and a
			 * file supplies none of them -- they default to zero, the extent
			 * comes out empty, and meq::GridSampler refuses with "the grid
			 * extent must be positive in both directions". The run had already
			 * solved by then, so the whole answer was lost to the output stage.
			 *
			 * This is the ordinary case for free boundary rather than a corner:
			 * the half-disc reaching the axis is not a box and cannot come from
			 * `MakeCartesian2D`, so a free-boundary run ALWAYS reads its mesh
			 * from a file -- see tools/mesh/README.md. The mesh's own extent is
			 * also the right answer, being exactly the region the solve claims
			 * anything about.
			 */
			mfem::Vector low, high;
			solveMesh->GetBoundingBox( low, high );
			gridRMin = low( 0 ); gridRMax = high( 0 );
			gridZMin = low( 1 ); gridZMax = high( 1 );
		}
		// [output] GridRMin..GridZMax, each pair overriding the box above.
		// Validated as pairs at parse.
		if ( output.hasGridRadii() )
		{
			gridRMin = output.gridRMin;
			gridRMax = output.gridRMax;
		}
		if ( output.hasGridHeights() )
		{
			gridZMin = output.gridZMin;
			gridZMax = output.gridZMax;
		}

		meq::GridSampler sampler( *solveMesh,
			gridRMin, gridRMax, output.gridNR,
			gridZMin, gridZMax, output.gridNZ );

		std::vector<double> psi, bR, bZ;
		double const outside = std::numeric_limits<double>::quiet_NaN();
		int const extended = sampleAnswer( sampler, field, psi, bR, bZ );
		divideAnisotropyOut( field );
		// `delta`, under [source.anisotropy]: Delta at each node, at its
		// total psi, as sampleAnswer() divided it out of B. NaN outside.
		std::vector<double> deltaGrid;
		if ( solver->anisotropy() != nullptr )
		{
			deltaGrid.assign( psi.size(), outside );
			for ( int j = 0; j < sampler.nodesZ(); ++j )
				for ( int i = 0; i < sampler.nodesR(); ++i )
				{
					if ( !sampler.located( i, j ) )
						continue;
					std::size_t const node =
						static_cast<std::size_t>( j )
						*static_cast<std::size_t>( sampler.nodesR() )
						+ static_cast<std::size_t>( i );
					deltaGrid[ node ] = meq::anisotropyAtField(
						solver->anisotropyPoint( sampler.nodeR( i, j ), sampler.nodeZ( i, j ), psi[ node ] ),
						std::hypot( bR[ node ], bZ[ node ] ) ).delta;
				}
		}

		/*
		 * A HELD PLASMA'S FIELDS (ANISOTROPY-PLAN.md AN-7d), read off its
		 * pressure at the node's own psi and B, | B | above having its Delta
		 * divided out: the total parallel and perpendicular pressures, Delta,
		 * and the mirror limit's margin, with n_s and e phi beside them below.
		 * Outside the plasma there is no pressure: Delta is zero and the margin
		 * one, as the operator reads them, and the rest is absent.
		 */
		meq::PressureSource const *const held = heldSource();
		std::vector<double> parallelGrid, perpendicularGrid, marginGrid;
		std::vector<std::vector<double>> densities;
		std::vector<double> ePhi;
		if ( held != nullptr )
		{
			std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
			deltaGrid.assign( psi.size(), outside );
			marginGrid = parallelGrid = perpendicularGrid = ePhi = deltaGrid;
			densities.assign( named.size(), deltaGrid );
			double const inner = solver->psiAxis(), across = solver->psiBoundary() - inner;
			forEachIndex( psi.size(), [ & ]( std::size_t node )
			{
				int const i = static_cast<int>( node % static_cast<std::size_t>( sampler.nodesR() ) );
				int const j = static_cast<int>( node/static_cast<std::size_t>( sampler.nodesR() ) );
				if ( !sampler.located( i, j ) || !std::isfinite( psi[ node ] ) )
					return;
				double const radius = sampler.nodeR( i, j ), z = sampler.nodeZ( i, j );
				deltaGrid[ node ] = 0.0;
				marginGrid[ node ] = 1.0;
				if ( !solver->elementInPlasma( sampler.elementAt( i, j ) ) || !held->insidePlasma( radius, z, psi[ node ] ) )
					return;
				double const psiN = ( psi[ node ] - inner )/across, strength = std::hypot( bR[ node ], bZ[ node ] );
				if ( !( strength > 0.0 ) )
					return;
				meq::PressureValue const p = heldPressure->at( psiN, radius, z, strength );
				parallelGrid[ node ] = p.value;
				perpendicularGrid[ node ] = p.value - strength*p.byField;
				deltaGrid[ node ] = held->mu0()*p.byField/strength;
				marginGrid[ node ] = 1.0 - held->mu0()*p.fieldField;
				ePhi[ node ] = meq::elementaryCharge*heldPressure->potential( psiN, z );
				for ( std::size_t s = 0; s < named.size(); ++s )
					densities[ s ][ node ] = heldPressure->species( s, psiN, radius, z, strength ).density;
			} );
		}

		/*
		 * WHAT EACH NODE IS MADE OF: `node_material`, ER-3, and MR-5's
		 * support mask.
		 *
		 * ASKED OF THE CLASSIFIER, NOT RE-DERIVED HERE: materialAt() is the
		 * decision elementMaterials() makes at each quadrature point, handed
		 * the node's element (its foot's, in the band) for the fill and the
		 * exclusions, and the flux this grid carries -- psi* + psi_c, the
		 * `psi` above, now that psi_c has been added back. So the mask agrees
		 * with the written psi to the node, and a reader thresholding `psi`
		 * by the support's rule gets the same set away from its edges.
		 *
		 * -1 wherever `inside` is 0, or psi came back NaN: no row is claimed
		 * where the file claims no data.
		 */
		std::vector<int> nodeMaterials;
		if ( elementRecord )
		{
			nodeMaterials.assign( psi.size(), -1 );
			for ( int j = 0; j < sampler.nodesZ(); ++j )
				for ( int i = 0; i < sampler.nodesR(); ++i )
				{
					std::size_t const at =
						static_cast<std::size_t>( j )*sampler.nodesR() + i;
					if ( !sampler.located( i, j ) || !std::isfinite( psi[ at ] ) )
						continue;
					nodeMaterials[ at ] = solver->materialAt( materialTable,
						sampler.elementAt( i, j ), sampler.rAt( i ),
						sampler.zAt( j ), psi[ at ] );
				}
		}

		/*
		 * THE ROTATING FIELDS: n_s( R, Z ) AND e phi_0( R, Z ).
		 *
		 * With rotation the density is NOT a flux function -- centrifugal force
		 * sweeps the heavy species outboard and an electrostatic potential
		 * arises to stop that separating the charges -- so n_s and phi_0 are
		 * genuine two-dimensional fields and a rotating equilibrium is not
		 * interpretable without them. Both are ALGEBRAIC in ( R, psi ), so this
		 * costs one pass over the grid and no solve. See docs/rotation.rst under
		 * Output, and meq::RotatingSource.
		 *
		 * SAMPLED BY HAND, AND NOT WITH sampleCoefficient(), WHICH IS THE TRAP
		 * THIS BLOCK EXISTS TO AVOID. sample(), sampleComponent() and
		 * sampleCoefficient() all evaluate a field at the node's location IN AN
		 * ELEMENT, and for a node in the Gamma_h-to-Gamma band that location is
		 * the node's FOOT on Gamma_h, not the node itself: only
		 * samplePotentialWithFlux() applies the Taylor step outward. For psi the
		 * difference is O( h ) and visible; for n_s it is worse, because the
		 * whole physics of RoPP (96) is the R^2 in the exponent, so being handed
		 * the foot's radius rather than the node's misplaces the centrifugal
		 * enrichment by a band width. So the loop below uses the ALREADY
		 * SAMPLED psi -- which carries the flux continuation -- together with
		 * sampler.rAt( i ), the node's own R.
		 *
		 * The guard keeps the fields consistent with `inside`: a node the
		 * sampler did not locate, or one whose psi came back NaN, keeps the fill
		 * value here too. OutputConvergence's theMaskAgreesWithTheData is what
		 * says that matters.
		 */
		if ( config->getSource().type == meq::SourceType::Rotating && held == nullptr )
		{
			meq::RotatingParameters const &rotating = config->getSource().getRotating();

			// One of the two is non-null, and both take PHYSICAL psi and convert
			// internally, so the loop below does not care which path it is on.
			// Through the plasma handle when the coils wrapped the source; see
			// where plasmaSource is declared for why the cast cannot go
			// through `source` in that case.
			meq::Source const *rotatingHandle =
				plasmaSource ? plasmaSource.get() : source.get();
			meq::RotatingSource const *plain =
				dynamic_cast<meq::RotatingSource const *>( rotatingHandle );
			meq::NormalisedRotatingSource const *scaled =
				dynamic_cast<meq::NormalisedRotatingSource const *>( rotatingHandle );
			if ( !plain && !scaled )
				throw std::runtime_error(
					"[source] Type = \"rotating\" did not produce a rotating source, so "
					"the density and potential fields cannot be written" );

			std::size_t const count =
				static_cast<std::size_t>( sampler.nodesR() )*sampler.nodesZ();
			densities.assign( rotating.species.size(),
			                  std::vector<double>( count, outside ) );
			ePhi.assign( count, outside );

			for ( int j = 0; j < sampler.nodesZ(); ++j )
				for ( int i = 0; i < sampler.nodesR(); ++i )
				{
					std::size_t const at =
						static_cast<std::size_t>( j )*sampler.nodesR() + i;
					if ( !sampler.located( i, j ) || !std::isfinite( psi[ at ] ) )
						continue;

					double const radius = sampler.rAt( i );
					// A node whose Boltzmann factor would overflow -- far beyond
					// a label, the profiles extrapolated, at a radius outside
					// every surface's midplane crossing -- the source refuses
					// by name (meq::maxBoltzmannExponent); it carries no
					// plasma, and is written as outside.
					try
					{
						ePhi[ at ] = plain ? plain->potential( radius, psi[ at ] )
						                   : scaled->potential( radius, psi[ at ] );
						for ( std::size_t sp = 0; sp < rotating.species.size(); ++sp )
							densities[ sp ][ at ] =
								plain ? plain->density( sp, radius, psi[ at ] )
								      : scaled->density( sp, radius, psi[ at ] );
					}
					catch ( std::invalid_argument const & )
					{
						ePhi[ at ] = outside;
						for ( std::size_t sp = 0; sp < rotating.species.size(); ++sp )
							densities[ sp ][ at ] = outside;
					}
				}
		}

		/*
		 * [source.anisotropy]'s MARGINS, and with a closure's p_par its
		 * pressures, at each node in the plasma: every species' n T, the
		 * closure's share of one of them the table's, and
		 * p_perp = p_par - Delta B^2/mu0. The mirror margin is a bi-Maxwellian's,
		 * d( ( 1 - Delta ) B )/dB = 1 + beta_perp( 1 - p_perp/p_par ): the
		 * tables are in z, and say nothing of how the plasma answers B.
		 */
		Margins margins;
		if ( solver->anisotropy() != nullptr )
		{
			double const inner = solver->psiAxis(), across = solver->psiBoundary() - inner;
			auto const *rotating = dynamic_cast<meq::NormalisedRotatingSource const *>(
				plasmaSource ? plasmaSource.get() : normalised.get() );
			bool const pressures = closureParallel && rotating != nullptr;
			if ( pressures )
			{
				marginGrid.assign( psi.size(), outside );
				parallelGrid = perpendicularGrid = marginGrid;
			}
			meq::AnisotropyConfig const &posed = config->getSource().anisotropy;
			// Each node its own entries, 0 where it has no margin, 1 the firehose's
			// and 2 both; the least of them after, in node order.
			std::vector<char> judged( psi.size(), 0 );
			std::size_t const columns = static_cast<std::size_t>( sampler.nodesR() );
			forEachIndex( psi.size(), [ & ]( std::size_t node )
			{
				int const i = static_cast<int>( node % columns ), j = static_cast<int>( node/columns );
				if ( !sampler.located( i, j ) || !std::isfinite( psi[ node ] ) )
					return;
				double const radius = sampler.nodeR( i, j ), z = sampler.nodeZ( i, j );
				if ( pressures )
					marginGrid[ node ] = 1.0;
				if ( !solver->elementInPlasma( sampler.elementAt( i, j ) ) || !normalised->insidePlasma( radius, z, psi[ node ] ) )
					return;
				double const psiN = ( psi[ node ] - inner )/across;
				judged[ node ] = 1;
				if ( !pressures || !std::isfinite( ePhi[ node ] ) )
					return;
				judged[ node ] = 2;
				double parallel = 0.0;
				std::vector<meq::Species> const &species = rotating->unnormalised().species();
				for ( std::size_t s = 0; s < species.size(); ++s )
					parallel += ( s == posed.species ? 1.0 - posed.fraction : 1.0 )*densities[ s ][ node ]
					            *( *species[ s ].temperature )( 1.0 - psiN );
				parallel += posed.fraction*closureParallel->at( 1.0 - psiN, z ).value;
				double const square = ( bR[ node ]*bR[ node ] + bZ[ node ]*bZ[ node ] )/rotating->unnormalised().mu0();
				double const perpendicular = parallel - deltaGrid[ node ]*square;
				parallelGrid[ node ] = parallel;
				perpendicularGrid[ node ] = perpendicular;
				marginGrid[ node ] = 1.0 + 2.0*perpendicular/square*( 1.0 - perpendicular/parallel );
			} );
			for ( std::size_t node = 0; node < psi.size(); ++node )
			{
				if ( judged[ node ] == 0 )
					continue;
				double const psiN = ( psi[ node ] - inner )/across;
				double const z = sampler.nodeZ( static_cast<int>( node % columns ), static_cast<int>( node/columns ) );
				margins.firehose.take( 1.0 - deltaGrid[ node ], psiN, z );
				if ( judged[ node ] == 2 )
					margins.mirror.take( marginGrid[ node ], psiN, z );
			}
			if ( margins.firehose.found() )
				std::printf( "MEQ: the least 1 - Delta on the grid is %.4f, at psi_N = %.3f, z = %.3f m: the firehose "
				             "limit is zero\n", margins.firehose.least, margins.firehose.psiN, margins.firehose.z );
			if ( margins.mirror.found() )
				std::printf( "MEQ: the least mirror margin on the grid is %.4f, at psi_N = %.3f, z = %.3f m: a "
				             "bi-Maxwellian's limit is zero\n", margins.mirror.least, margins.mirror.psiN, margins.mirror.z );
		}

		/*
		 * THE TRUE MIDPLANE: R_0( Psi ) AND n_s( R_0( Psi ), Psi ), ON EVERY
		 * ROTATING MIRROR, WHATEVER ITS GAUGE.
		 *
		 * Each gauge states its Densities somewhere else -- on R = R_ref, on the
		 * vacuum's crossing, on the solved one -- and the density a reader of a
		 * mirror wants is where each SOLVED surface crosses z = 0. Relabelling
		 * onto it is exact on a solved state: the crossing is the midplane
		 * gauge's own reading of the answer, tabulateMidplaneCrossing() on the
		 * solved q integrated along z = 0, and each density is the closure's at
		 * that radius with its slope by the chain rule, so the columns are a
		 * Hermite table a DensityFile can be written from. Under Gauge =
		 * "midplane" they reproduce the input tables; under any other gauge they
		 * are that plasma's midplane statement. A midplane on which psi is not
		 * monotone has no crossing, and the columns are left out with a warning.
		 * [M-282](MEASUREMENTS.md#m-282).
		 */
		std::shared_ptr<meq::SplineProfile const> trueCrossing;
		std::vector<std::shared_ptr<meq::SplineProfile const>> trueDensities;
		if ( config->getSource().type == meq::SourceType::Rotating
		     && config->getSource().supportIsBox() )
		{
			meq::Source const *rotatingHandle =
				plasmaSource ? plasmaSource.get() : source.get();
			meq::NormalisedRotatingSource const *scaled =
				dynamic_cast<meq::NormalisedRotatingSource const *>( rotatingHandle );
			if ( scaled )
			{
				double const axis = solver->psiAxis();
				double const boundary = solver->psiBoundary();
				try
				{
					double rMin = 0.0, rMax = 0.0;
					meq::MidplaneField const physical = solver->midplaneField( rMin, rMax );
					meq::MidplaneField const inPsi =
						[ & ]( double radius, double &x, double &dXdR )
					{
						double value = 0.0, slope = 0.0;
						if ( !physical( radius, value, slope ) )
							return false;
						x = ( value - boundary )/( axis - boundary );
						dXdR = slope/( axis - boundary );
						return true;
					};
					trueCrossing = meq::tabulateMidplaneCrossing( inPsi, rMin, rMax, 0.0, 1.0,
					                                              meq::midplaneCrossingIntervals,
					                                              meq::midplaneCrossingSamples,
					                                              meq::hostLoopsAreSafe() );
					for ( std::size_t sp = 0; sp < scaled->unnormalised().species().size(); ++sp )
						trueDensities.push_back( meq::densityOnCurve( scaled->unnormalised(),
						                                              sp, *trueCrossing ) );

					// F AT A LABEL ON THE ANSWER, under the midplane gauge,
					// whose R_0' at a label is the answer's: a report, since
					// the answer is the residual's root either way. A jump
					// there costs the order; with the cut rule off the
					// Jacobian also misses its edge term. The vacuum-midplane
					// gauge, its curve known in advance, refused it at setup
					// with the cut rule off.
					// Under the smooth extension F is continuous across the
					// labels, and the jump this reports is not there.
					if ( config->getSource().getRotating().gauge == meq::RotatingGaugeType::Midplane
					     && !extensionActs() )
					{
						meq::RotatingSource::LabelCheck const check =
							scaled->unnormalised().labelCheck( trueCrossing );
						bool const cut = solver->cutPlasmaEdge().enabled;
						if ( !( check.relative <= meq::labelTolerance ) )
							std::fprintf( stderr,
								"MEQ: warning: on the solved midplane crossings F at the %s label "
								"is %.3e of its peak, at R = %.4g m, above %.0e: a jump across the "
								"label's contour holds psi_h to order 1.5, min( k + 1, j + 1.5 ) at "
								"j = 0%s. A mirror's band is the whole plasma and F may jump at "
								"its labels: a mesh finer at the labels buys the accuracy back "
								"(MIRROR-BAND-PLAN.md MB-1, MB-2)\n",
								check.label == 1.0 ? "inner" : "outer", check.relative,
								check.radius, meq::labelTolerance,
								cut ? "" : ", and with [discretisation] CutRule = false the Newton "
								           "Jacobian has no edge term for it" );
					}
				}
				catch ( std::runtime_error const &folded )
				{
					trueCrossing.reset();
					trueDensities.clear();
					std::fprintf( stderr,
						"MEQ: warning: the solved midplane has no crossing table, so the "
						"true-midplane densities are not written: %s\n", folded.what() );
				}
			}
		}

		/*
		 * WHERE THE INNER EXTENSION ENDS AGAINST THE AXIS. psi = 0 on R = 0,
		 * so the largest Psi anywhere is the axis's, psi_bnd/( psi_bnd -
		 * psi_inner ), the same at every z: the electrode's shadow holds that
		 * much flux past the inner label. Where the inner zero lies past it,
		 * every extended density reaches R = 0 non-zero; a named warning and
		 * the .nc's record, not a refusal (SMOOTH-LABEL-EXTENSION-PLAN.md
		 * section 3, Where the inner extension ends).
		 */
		double extensionAxisPsi = 0.0, extensionAxisDensity = 0.0;
		bool const extensionPastAxis = [ & ]()
		{
			if ( !extensionActs() || !( normalised->plasmaSupportUpper() > 1.0 ) )
				return false;
			double const axisFlux = solver->psiAxis(), boundaryFlux = solver->psiBoundary();
			extensionAxisPsi = ( 0.0 - boundaryFlux )/( axisFlux - boundaryFlux );
			if ( !( normalised->plasmaSupportUpper() > extensionAxisPsi ) )
				return false;
			auto const *scaled = dynamic_cast<meq::NormalisedRotatingSource const *>(
				plasmaSource ? plasmaSource.get() : source.get() );
			if ( scaled )
				for ( meq::Species const &s : scaled->unnormalised().species() )
					if ( s.charge > 0.0 && ( *s.density )( 1.0 ) > 0.0 )
						extensionAxisDensity = std::max( extensionAxisDensity,
							( *s.density )( extensionAxisPsi )/( *s.density )( 1.0 ) );
			std::fprintf( stderr,
				"MEQ: warning: [source.extension]: the inner extension's zero, Psi = %.4g, lies past the "
				"axis's Psi = %.4g (psi = 0 on R = 0), so the extended densities reach R = 0 non-zero, the "
				"largest at %.3e of its value at the inner label: the electrode's shadow holds plasma to the "
				"axis. An inner width (InnerWidthFraction times the vacuum's room) at most %.4g ends a profile falling inward before it "
				"(SMOOTH-LABEL-EXTENSION-PLAN.md section 3)\n",
				normalised->plasmaSupportUpper(), extensionAxisPsi, extensionAxisDensity,
				extensionAxisPsi - 1.0 );
			return true;
		}();

		meq::NetCDFWriter writer( stem + ".nc", sampler );
		writer.attribute( "title", "MEQ equilibrium" );
		writer.attribute( "meq_version", version );
		// AND WHICH BUILD, WHICH IS NOT THE SAME QUESTION AS WHICH COMMIT.
		// One tree builds against a double MFEM and against a single one, and
		// the two answer to floors three orders apart (DEVICE-PLAN.md section
		// 7.5), so a file that names its commit and not its precision has not
		// said enough for its numbers to be read. Separate attributes rather
		// than a longer meq_version, so anything already reading that string
		// keeps reading the same thing.
		writer.attribute( "meq_precision", meq::realPrecision() );
		writer.attribute( "meq_device_backends", meq::deviceBackends() );
		// The file says which input produced it and how well. A directory of
		// scan output is unreadable otherwise, and "which commit was this?" is
		// the first question asked of any result that looks wrong.
		writer.attribute( "config_file", argument );
		// WHICH PHYSICS, not just which discretisation. This was specified and
		// was not being written: two runs differing only in [source] Type
		// produced files that were identical in every attribute. The variables
		// and attributes are documented in docs/output.rst.
		writer.attribute( "source_type", sourceTypeName( config->getSource().type ) );
		// [source.anisotropy]: what the operator carried, and so what q is.
		// meq-convert reads it to refuse the VTK, whose B is q relabelled.
		if ( config->getSource().anisotropy.given )
		{
			meq::AnisotropyConfig const &posed = config->getSource().anisotropy;
			writer.attribute( "anisotropy", posed.isClosure() ? "closure" : "prescribed" );
			if ( posed.isClosure() )
			{
				std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
				writer.attribute( "anisotropy_species", named[ posed.species ].name );
				writer.attribute( "anisotropy_pinned_species", named[ posed.pinnedSpecies ].name );
				writer.attribute( "anisotropy_fraction", posed.fraction );
			}
			else
				writer.attribute( "anisotropy_amplitude", posed.amplitude );
			margins.write( writer );
		}
		if ( held != nullptr )
			writer.attribute( "anisotropy", "held" );
		writer.attribute( "polynomial_degree",
		                  config->getDiscretisation().polynomialDegree );
		/*
		 * WHICH POTENTIAL THE `psi` VARIABLE ACTUALLY IS, because there are two
		 * and a reader cannot tell them apart from the numbers.
		 *
		 * psi_h is the solved potential in P_k. psi* is the element-local
		 * post-processing of it in P_(k+1), converging at k+2 -- a different
		 * field, agreeing with psi_h only to psi_h's own accuracy. Files written
		 * before 2026-09-02 carry psi_h and no attribute at all, so the ABSENCE
		 * of this is itself informative; differencing such a file against a new
		 * one at the same resolution measures the post-processing and not the
		 * physics.
		 *
		 * polynomial_degree above stays k, the degree of the SOLVE, which is what
		 * every other attribute here is about. The degree is repeated in this
		 * value so the two cannot be read as contradicting each other.
		 */
		writer.attribute( "potential",
		                  "post-processed (psi*, degree "
		                      + std::to_string(
		                            config->getDiscretisation().polynomialDegree + 1 )
		                      + ")" );
		writer.attribute( "refinement_levels", config->getMesh().refinementLevels );
		writer.attribute( "elements", solveMesh->GetNE() );
		if ( shape )
		{
			// So a reader can tell a curved run from a fitted one without
			// re-deriving Gamma from the configuration.
			writer.attribute( "boundary", "curved (transferred datum on Gamma_h)" );
			writer.attribute( "paths_widened", widened );
		}
		else
		{
			writer.attribute( "boundary", "fitted (psi = 0 on the mesh boundary)" );
		}
		writer.attribute( "newton_iterations", solver->newtonIterations() );
		// psi_ax IS AN ANSWER HERE, NOT AN INPUT, so the file has to carry it:
		// a reader given only the [source] PsiAxis guess from the TOML would be
		// reading the starting point of a Newton iteration and calling it the
		// axis flux. normalisation_residual is the half of the augmented
		// residual that says whether it is self consistent -- final_residual
		// below mixes it with the trace residual, which is a different quantity
		// in different units.
		if ( normalised )
		{
			writer.attribute( "psi_axis", solver->psiAxis() );
			writer.attribute( "normalisation_residual",
			                  solver->normalisationResidual() );

			/*
			 * AND WHERE THE LABELS WERE READ FROM, [discretisation]
			 * LabelReading: psi_h at their points or psi*. The two psi_axis
			 * differ by the label's own error, so a reader differencing two
			 * files needs to know which each holds. Under "post-processed"
			 * the passes and the last corrections psi* - psi_h come with it:
			 * psi_axis is psi_h at the label's point plus
			 * axis_label_correction, to the passes' tolerance.
			 */
			bool const fromStar = solver->labelReading()
			                      == meq::GradShafranovSolver::LabelReading::PostProcessed;
			writer.attribute( "label_reading",
			                  std::string( fromStar ? "post-processed" : "potential" ) );
			if ( fromStar )
			{
				writer.attribute( "label_reading_passes", solver->labelReadingPasses() );
				writer.attribute( "axis_label_correction", solver->axisLabelCorrection() );
				meq::LimiterConfig const &limiterPoint = config->getBoundary().limiter;
				if ( limiterPoint.given && limiterPoint.surfaceAttribute <= 0 )
					writer.attribute( "boundary_label_correction", solver->boundaryLabelCorrection() );
			}
		}

		/*
		 * A q-DRIVEN RUN'S ANSWER IS g, AND IT GOES IN THE INTERCHANGE FORMAT.
		 *
		 * ROADMAP.md item 10 inverts the usual direction: the toroidal field is
		 * what the run FOUND rather than what it was told, so a consumer
		 * reading this file has nothing else to judge it by -- there is no
		 * GGPrimeFile beside it to look up. g_squared is g^2 at the loop's
		 * knots, g_squared_knots their labels in the FAMILY's Psi_N (zero on
		 * the axis); between them g^2 is the not-a-knot cubic in the source's
		 * Psi = 1 - Psi_N (meq::ToroidalFieldSpline), g its square root, and
		 * gg' half its derivative.
		 *
		 * Written as a string rather than as a vector because these are
		 * metadata about the run and not a field on the ( R, Z ) grid every
		 * other variable in this file lives on.
		 */
		if ( toroidalField && toroidalDriven )
		{
			// 17 significant digits: a restart starts the loop from these.
			writer.attribute( "toroidal_field_driven", 1 );
			writer.attribute( "g_squared_knots", spaced( toroidalField->labels() ) );
			writer.attribute( "g_squared", spaced( toroidalField->values() ) );
			writer.attribute( "safety_factor_target",
			                  config->getSource().getMHD().safetyFactorFile );

			// THE SCALE: which pin the run was given, and all three as the
			// answer reads them, so that any one re-poses this equilibrium.
			meq::MHDParameters const &mhd = config->getSource().getMHD();
			writer.attribute( "scale_pin",
			                  mhd.edgeToroidalField > 0.0 ? std::string( "R0B0" )
			                  : mhd.toroidalFlux != 0.0 ? std::string( "ToroidalFlux" )
			                  : std::string( "PlasmaCurrent" ) );
			ScaleOfAnswer const scale = scaleOfAnswer();
			writer.attribute( "edge_toroidal_field", scale.edgeField );
			writer.attribute( "toroidal_flux", scale.toroidalFlux );
			writer.attribute( "plasma_current", scale.plasmaCurrent );
			writer.attribute( "toroidal_loop_iterations", toroidalIterations );
			writer.attribute( "toroidal_loop_equilibria", toroidalEquilibria );
			writer.attribute( "toroidal_loop_residual", toroidalResidual );
			writer.attribute( "toroidal_loop_threshold", toroidalThreshold );
			writer.attribute( "toroidal_loop_misfit", toroidalMisfit );
			writer.attribute( "toroidal_loop_conditioning", toroidalConditioning );
		}
		/*
		 * AND WHETHER psi_axis IS A MAGNETIC AXIS, which normalisation_residual
		 * structurally cannot say: it is satisfied at machine zero by a spurious
		 * nodal spike, since psi_ax IS the largest nodal value by definition.
		 *
		 * `axis_normalised_flux` is Psi at the located O-point and MUST BE 1. It
		 * is written for the reason `extrapolated_nodes` had to become a mask:
		 * this is the interchange format, a consumer differencing two runs reads
		 * `psi_axis` and has nothing else to judge it by, and a file that carries
		 * a number without carrying whether it means anything is the shape of
		 * defect this tree keeps finding. `axis_r` and `axis_z` come with it
		 * because "where" is the next question and they cost nothing.
		 *
		 * Their ABSENCE is informative too: a run whose axis could not be located
		 * writes none of the three, which is the annulus branch and the warning
		 * on stderr above.
		 */
		/*
		 * AND WHERE A PRESCRIBED psi_axis WAS READ, which is the whole of what
		 * can be said about it: it is a label, the flux at the point the file
		 * named, and `axis_normalised_flux` is absent because no magnetic axis
		 * was asked for.
		 */
		if ( normalised
		     && solver->axisConstraint()
		        == meq::GradShafranovSolver::AxisConstraint::PrescribedPoint )
		{
			writer.attribute( "axis_constraint", "prescribed point" );
			writer.attribute( "axis_point_r", solver->axisR() );
			writer.attribute( "axis_point_z", solver->axisZ() );
		}
		if ( axisChecked && axisCheck.located )
		{
			writer.attribute( "axis_normalised_flux", axisCheck.normalisedFlux );
			writer.attribute( "axis_r", axisCheck.axis.radius );
			writer.attribute( "axis_z", axisCheck.axis.z );
		}
		/*
		 * THE COILS ARE PART OF F, SO THE FILE HAS TO SAY SO.
		 *
		 * Without this a reader differencing two `.nc` files -- which is what
		 * the freegs4e benchmark does -- has no way to tell a run with coils
		 * from one without, and the difference between them is the whole of a
		 * free-boundary comparison. `coil_current` is the signed total, which
		 * is the number Ampere's law over the domain checks the outward flux
		 * against; see meq::CoilSet::totalCurrent.
		 */
		if ( coils )
		{
			writer.attribute( "coils", static_cast<int>( coils->size() ) );
			writer.attribute( "coil_current", coils->totalCurrent() );
			writer.attribute( "conductor_model", "meshed" );
		}
		/*
		 * AN INVERSE SOLVE WRITES OUT WHAT IT CHOSE. INVERSE-AND-
		 * RECONSTRUCTION-PLAN.md section 7.4, and NOT OPTIONAL by section 1.4: a
		 * file that reports only the shape is the report Lackner's figures say
		 * will look perfect on a bad answer. So the currents per circuit, every
		 * target row's residual, and the corner's rank, nullity and the spread
		 * of its singular values -- the last because a full rank at a condition
		 * of 1e8 determines the currents in exact arithmetic and in nothing a
		 * measurement supplies (MEASUREMENTS.md M-250).
		 */
		if ( solver->inverseIsPosed() )
		{
			// Precision 16 in scientific -- 17 significant digits -- because a
			// restart starts the inverse's currents from these, and fewer do
			// not recover a double (writeMfem()'s measurement).
			auto joined = []( std::vector<double> const &values )
			{
				std::ostringstream out;
				out.setf( std::ios::scientific );
				out.precision( 16 );
				for ( std::size_t i = 0; i < values.size(); ++i )
					out << ( i == 0 ? "" : " " ) << values[ i ];
				return out.str();
			};
			std::string names;
			for ( std::size_t k = 0; k < freeCircuits.size(); ++k )
				names += ( k == 0 ? "" : " " ) + freeCircuits[ k ].name;
			writer.attribute( "inverse_circuits", names );
			writer.attribute( "inverse_currents",
			                  joined( solver->freeCircuitCurrents() ) );
			writer.attribute( "inverse_target_residuals",
			                  joined( solver->targetResiduals() ) );
			writer.attribute( "inverse_targets_met",
			                  solver->inverseTargetsMet() ? 1 : 0 );
			writer.attribute( "inverse_rank", solver->inverseRank() );
			writer.attribute( "inverse_nullity", solver->inverseNullity() );
			std::vector<double> const sigma = solver->inverseSingularValues();
			if ( !sigma.empty() && sigma.back() > 0.0 )
				writer.attribute( "inverse_condition", sigma.front()/sigma.back() );
		}
		/*
		 * AND THE SUBTRACTED ROUTE WRITES THE SAME TWO PLUS THE MODEL, BECAUSE
		 * A READER CANNOT INFER EITHER FROM THE GRID.
		 *
		 * `conductor_model` is not decoration. A filament set and a rectangle
		 * set of the same currents are DIFFERENT MACHINES -- 6.081e-03 apart
		 * globally on DIII-D's eighteen conductors and 4.143e-02 inside them --
		 * so a file that does not say which one produced it cannot be
		 * differenced against another, which is the one thing the interchange
		 * format exists for. It must say which model produced an answer.
		 *
		 * The GRID still carries the physical psi under either route: the
		 * sampler reads the solver's total. What changes is the machine, not
		 * the meaning of the variable.
		 */
		if ( conductorField )
		{
			writer.attribute( "coils",
			                  static_cast<int>( conductorField->size() ) );
			writer.attribute( "coil_current", conductorField->totalCurrent() );
			writer.attribute( "conductor_model",
			                  config->getConductors().model
			                      == meq::ConductorModel::Filament
			                  ? "filament" : "subtracted" );
		}
		if ( config->getSource().supportIsBox() )
		{
			if ( !extensionActs() )
				writer.attribute( "plasma_support", "box (F = 0 outside 0 < Psi <= 1 "
				                  "and abs(z) <= plasma_support_axial_edge)" );
			else
			{
				writer.attribute( "plasma_support", "box (F = 0 outside plasma_support_lower < Psi <= "
				                  "plasma_support_upper and abs(z) <= plasma_support_axial_edge): "
				                  "the profiles continued smoothly past the labels" );
				writer.attribute( "plasma_support_lower", normalised->plasmaSupportLower() );
				writer.attribute( "plasma_support_upper", normalised->plasmaSupportUpper() );
				// 1 where the inner zero lies past the axis's Psi, and then the
				// largest extended ion density on the axis over its inner
				// label value.
				writer.attribute( "plasma_support_past_axis", extensionPastAxis ? 1 : 0 );
				if ( extensionPastAxis )
				{
					writer.attribute( "plasma_support_axis_psi_n", extensionAxisPsi );
					writer.attribute( "plasma_support_axis_density", extensionAxisDensity );
				}
				// Route A's: the particles past the labels over the band's,
				// per species -- a modelling artefact of the extension, not a
				// conserved quantity (GradShafranovSolver::contentBeyondLabels()).
				if ( contentSystem && solver->contentSource() != nullptr )
				{
					std::vector<double> const beyond = solver->contentBeyondLabels( solver->state() );
					std::vector<meq::SpeciesParameters> const &named = config->getSource().getRotating().species;
					for ( std::size_t s = 0; s < beyond.size(); ++s )
						writer.attribute( "content_beyond_labels_" + named[ s ].name, beyond[ s ] );
				}
			}
			writer.attribute( "plasma_support_axial_edge",
			                  config->getSource().axialEdge );
			writer.attribute( "plasma_support_nodes", supportNodes.inside );
			writer.attribute( "plasma_support_nodes_total", supportNodes.total );
			// THE CUTOFF'S CURRENT, so a consumer can judge the approximation
			// without the log: F/R is mu0 j_phi, so these are current densities
			// in those units and the ratio is units-free.
			if ( axialCutoff.applies )
			{
				writer.attribute( "axial_cutoff_peak", axialCutoff.peak );
				writer.attribute( "axial_cutoff_value", axialCutoff.atCutoff );
				writer.attribute( "axial_cutoff_relative", axialCutoff.relative );
				writer.attribute( "axial_cutoff_samples", axialCutoff.cutoffSamples );
			}
			// THE BAND TABLES (PYTHON-PLAN.md PY-6), on the whole plasma.
			if ( config->getSource().type == meq::SourceType::Rotating && !bandSummary.empty() )
				writer.attribute( "band_tables", bandSummary );
			// MR-0's: int |F|/R beyond Gamma and on D_h, in the same units, and
			// the fraction outside -- the DtN is exact only where it is zero.
			if ( exteriorSource.applies )
			{
				writer.attribute( "source_outside_gamma", exteriorSource.outside );
				writer.attribute( "source_inside_gamma", exteriorSource.inside );
				writer.attribute( "source_outside_gamma_fraction",
				                  exteriorSource.fraction );
				writer.attribute( "source_outside_gamma_bounded",
				                  exteriorSource.bounded ? 1 : 0 );
			}
		}
		else if ( config->getSource().confinesToPlasma() )
			writer.attribute( "plasma_support", "moving (F = 0 where Psi <= 0)" );

		// FREE BOUNDARY, and the file has to say so: without these a reader
		// differencing two .nc files cannot tell a truncated vacuum from a
		// prescribed datum on the same Gamma, and the coefficients are the
		// exterior solution in full -- psi outside the mesh is their sum against
		// the Gegenbauer basis and nothing else.
		if ( exterior )
		{
			writer.attribute( "exterior_coupling", "Gegenbauer DtN on a semicircle about the axis" );
			writer.attribute( "exterior_radius", config->getBoundary().exterior.radius );
			writer.attribute( "exterior_centre_z", config->getBoundary().exterior.centreZ );
			writer.attribute( "exterior_modes",
			                  static_cast<int>( solver->exteriorCoefficients().size() ) );
			std::vector<double> const &a = solver->exteriorCoefficients();
			for ( std::size_t m = 0; m < a.size(); ++m )
				writer.attribute( "exterior_a" + std::to_string( m + 2 ), a[ m ] );
		}
		if ( config->getSource().plasmaCurrent() != 0.0 && !toroidalDriven )
		{
			double const mu0 = config->getSource().permeability();
			writer.attribute( "plasma_current_target", config->getSource().plasmaCurrent() );
			writer.attribute( "plasma_current",
			                  mu0 != 0.0 ? solver->plasmaCurrent()/mu0 : 0.0 );
			writer.attribute( "profile_scale", solver->plasmaCurrentScale() );
		}
		if ( config->getBoundary().limiter.given )
		{
			// Where the contact ACTUALLY was, which on the curve route is a
			// solved quantity and not the configuration echoed back. A reader
			// differencing two runs needs the contact that produced psi_bnd.
			bool const located = solver->limiterContactWasLocated();
			writer.attribute( "limiter_r",
			                  located ? solver->limiterContactR()
			                          : config->getBoundary().limiter.radius );
			writer.attribute( "limiter_z",
			                  located ? solver->limiterContactZ()
			                          : config->getBoundary().limiter.z );
			writer.attribute( "limiter_contact_located", located ? 1 : 0 );
			writer.attribute( "psi_boundary", solver->psiBoundary() );
		}
		if ( solver->xPointIsAnUnknown() )
		{
			// THE SOLVED NULL, not the seed. A reader differencing two runs --
			// against another resolution, or against another code -- needs the
			// point that produced psi_bnd, and on this route that point is an
			// answer. xpoint_located says whether it was still inside the mesh
			// at the end, so a run that lost it cannot be read as one that
			// found it there.
			writer.attribute( "xpoint_r", solver->xPointR() );
			writer.attribute( "xpoint_z", solver->xPointZ() );
			writer.attribute( "xpoint_located",
			                  solver->xPointWasLocated() ? 1 : 0 );
			writer.attribute( "psi_boundary", solver->psiBoundary() );
		}
		if ( sweepsRun > 0 )
		{
			// The support's outer loop, so that an equilibrium written from an
			// UNSETTLED loop cannot be mistaken for a converged one.
			writer.attribute( "plasma_support_sweeps", sweepsRun );
			writer.attribute( "plasma_support_settled", supportSettled ? 1 : 0 );
		}
		if ( normalised )
		{
			writer.attribute( "newton_longest_crawl", answerCrawl );
			writer.attribute( "newton_linear_tail", answerLinearTail.steps );
		}

		// A reader is entitled to know which nodes are the solution and which
		// are a continuation of it past Gamma_h. Zero on the fitted path.
		writer.attribute( "extrapolated_nodes", extended );
		writer.attribute( "final_residual",
		                  solver->newtonResiduals().empty()
		                      ? 0.0 : solver->newtonResiduals().back() );

		// AN ADAPTIVE RUN'S FILE MUST SAY THAT IT WAS ONE. "elements" above is
		// then the count the loop arrived at rather than anything derivable from
		// [mesh], so a directory of scan output is otherwise unreadable -- and eta
		// is the number that says whether it was worth stopping there.
		//
		// estimator_potential is recorded beside it because the two etas are NOT
		// comparable: the degraded one is an order lower and 124x to 407x larger,
		// so a scan that mixes them and plots eta against dofs is plotting two
		// different quantities.
		if ( adapt.enabled )
		{
			Cycle const &last = history.back();
			writer.attribute( "adaptive_cycles", static_cast<int>( history.size() ) );
			writer.attribute( "adaptive_eta", last.eta );
			writer.attribute( "adaptive_label_estimate", last.label );
			// THE LABEL TERM PER ELEMENT, so that its effectivity against a
			// served slot can be read where the slot is (ADAPTIVE-SESSION-PLAN.md
			// section 3.4): the last cycle's, on the mesh the file holds.
			if ( !labelIndicator.empty() && static_cast<int>( labelIndicator.size() ) == solveMesh->GetNE() )
				writer.vector( "element", "element_label_estimate", labelIndicator,
				               "the label term e_K of the elements a label cuts, zero elsewhere "
				               "(meq::ResidualEstimator::labelIndicator()), on the last cycle's answer",
				               "1" );
			writer.attribute( "adaptive_session_margin", adapt.sessionMargin );
			writer.attribute( "adaptive_target_error", adapt.targetError );
			// What the loop stopped on (servedStop()), and E's interior share.
			writer.attribute( "adaptive_stop", servedStop() ? "target" : "target_error" );
			writer.attribute( "adaptive_interior_estimate", last.interiorEstimate );
			writer.attribute( "adaptive_label_rate", adapt.labelRate );
			writer.attribute( "marking_strategy",
			                  adapt.strategy == meq::MarkingStrategy::Doerfler
			                      ? "doerfler" : "maximum" );
			writer.attribute( "marking_theta", adapt.theta );
			writer.attribute( "estimator_potential", "post-processed" );
		}
		// THE BOUNDARY MEQ WAS GIVEN, so a plot can draw the answer against
		// what was asked for rather than against the mesh's own edge. On the
		// curved path that is the smooth Gamma, sampled from the shape itself;
		// on the fitted path Gamma IS the mesh boundary, so it is walked out of
		// the mesh. Either way it is what psi = 0 was imposed on.
		{
			std::vector<double> boundaryR, boundaryZ;
			if ( shape )
			{
				// 512 points: enough that a Miller shape with triangularity
				// draws smoothly at any figure size, and trivial beside the
				// grid itself.
				int const samples = 512;
				boundaryR.resize( samples );
				boundaryZ.resize( samples );
				for ( int s = 0; s < samples; ++s )
					shape->point( 2.0*M_PI*s/samples,
					              boundaryR[ s ], boundaryZ[ s ] );
				writer.attribute( "boundary_source", "shape (smooth Gamma)" );
			}
			else
			{
				int unreached = 0;
				meq::boundaryPolyline( *solveMesh, boundaryR, boundaryZ, unreached );
				writer.attribute( "boundary_source", "mesh boundary" );
				if ( unreached > 0 )
					std::fprintf( stderr,
						"MEQ: warning: the mesh boundary is not a single loop; "
						"%d boundary vertices are not in boundary_R/Z\n",
						unreached );
			}
			writer.boundary( boundaryR, boundaryZ );
		}

		writer.field( "psi", psi, "poloidal flux function", "Wb/rad" );
		writer.field( "B_R", bR, "poloidal field, R component", "T" );
		writer.field( "B_Z", bZ, "poloidal field, Z component", "T" );
		if ( !deltaGrid.empty() )
			writer.field( "delta", deltaGrid,
			              std::string( "the pressure anisotropy Delta = mu0 sum_s ( p_par - p_perp )/B^2 of " )
			              + ( held != nullptr ? "the held plasma" : "[source.anisotropy]" )
			              + ", at psi; B_R and B_Z have 1 - Delta divided out of q",
			              "1" );
		if ( held == nullptr && !parallelGrid.empty() )
		{
			writer.field( "mirror_margin", marginGrid,
			              "d( ( 1 - Delta ) B )/dB = 1 + beta_perp ( 1 - p_perp/p_par ), a bi-Maxwellian's at the "
			              "total pressures: zero at the mirror limit; the firehose limit's is 1 - delta", "1" );
			writer.field( "p_par", parallelGrid, "sum_s p_par,s: the closure's table and the rest's n T", "Pa" );
			writer.field( "p_perp", perpendicularGrid, "sum_s p_perp,s, p_par less Delta B^2/mu0", "Pa" );
		}
		if ( held != nullptr )
		{
			writer.field( "mirror_margin", marginGrid,
			              "d( ( 1 - Delta ) B )/dB at fixed ( psi, R, z ) = 1 - mu0 d2p_par/dB2: zero at the "
			              "mirror limit; the firehose limit's is 1 - delta", "1" );
			writer.field( "p_par", parallelGrid, "sum_s p_par,s of the held plasma", "Pa" );
			writer.field( "p_perp", perpendicularGrid, "sum_s p_perp,s of the held plasma", "Pa" );
			writeHeldLines( writer );
		}

		if ( !ePhi.empty() )
		{
			meq::RotatingParameters const &rotating = config->getSource().getRotating();
			// Where each Density is the physical density, which the gauge
			// decides: a constant radius, each surface's midplane crossing, or
			// the vacuum's.
			std::string where = "on R = ReferenceRadius";
			if ( rotating.gauge == meq::RotatingGaugeType::Midplane )
				where = "where its flux surface crosses z = 0";
			else if ( rotating.gauge == meq::RotatingGaugeType::VacuumMidplane )
				where = "where the vacuum's flux surface of the same Psi crosses z = 0";
			for ( std::size_t sp = 0; sp < densities.size(); ++sp )
				writer.field( "n_" + variableName( rotating.species[ sp ].name ),
				              densities[ sp ],
				              "number density of " + rotating.species[ sp ].name
				                  + ( held != nullptr ? std::string( ", the held plasma's" )
				                                      : ", RoPP (96); equals its Density profile " + where ),
				              "m^-3" );

			// e phi_0 AND NOT phi_0, in JOULES AND NOT VOLTS. It is the
			// elementary charge times the potential, which is the combination
			// every exponent of (96) actually contains, and carrying it that way
			// is what keeps the elementary charge in exactly one place. Divide by
			// 1.602176634e-19 for volts.
			writer.field( "e_phi_0", ePhi,
			              held != nullptr
			              ? std::string( "elementary charge times the held plasma's electrostatic potential, in JOULES "
			                             "not volts" )
			              : "elementary charge times the electrostatic potential "
			                "phi_0 of RoPP (97), in JOULES not volts; zero " + where
			                + " by the gauge",
			              "J" );

			// The true midplane, on a dimension of its own: the crossing's
			// knots, each column a value and its Psi-slope.
			if ( trueCrossing )
			{
				std::vector<double> knotPsi, knotR, knotSlope;
				for ( meq::Knot const &k : trueCrossing->knots() )
				{
					knotPsi.push_back( k.psi );
					knotR.push_back( k.value );
					knotSlope.push_back( k.derivative );
				}
				writer.vector( "midplane", "midplane_Psi", knotPsi,
				               "normalised flux Psi of each solved surface, 0 at the outer "
				               "label and 1 at the inner", "1" );
				writer.vector( "midplane", "midplane_R", knotR,
				               "R_0( Psi ), where the solved surface crosses z = 0", "m" );
				writer.vector( "midplane", "midplane_dR_dPsi", knotSlope,
				               "dR_0/dPsi, 1/( dPsi/dR ) along z = 0 from the solved q", "m" );
				for ( std::size_t sp = 0; sp < trueDensities.size(); ++sp )
				{
					std::string const name = variableName( rotating.species[ sp ].name );
					std::vector<double> value, slope;
					for ( meq::Knot const &k : trueDensities[ sp ]->knots() )
					{
						value.push_back( k.value );
						slope.push_back( k.derivative );
					}
					writer.vector( "midplane", "midplane_n_" + name, value,
					               "number density of " + rotating.species[ sp ].name
					                   + " where the solved surface crosses z = 0, "
					                     "n_s( R_0( Psi ), Psi ), whatever the gauge",
					               "m^-3" );
					writer.vector( "midplane", "midplane_dn_" + name + "_dPsi", slope,
					               "d/dPsi of midplane_n_" + name + " along the crossing, "
					               "so that ( midplane_Psi, midplane_n, this ) is a Hermite "
					               "table a DensityFile can be written from",
					               "m^-3" );
				}
			}
		}
		if ( !nodeMaterials.empty() )
			writer.nodeMaterial( nodeMaterials );

		/*
		 * ---- CS-6: THE RESTART REPRESENTATION, BESIDE THE RASTERIZATION ----
		 *
		 * The requirement in one line: **A FILE HOLDING A DIFFERENCE HAS TO
		 * CARRY WHAT IT IS A DIFFERENCE FROM.** A `.gf` cannot --
		 * GridFunction::Save writes the
		 * space header and the raw coefficients, the loader reads the space and
		 * then the vector, and an extra line is consumed as data -- so a file
		 * written under `[conductors] Model` is a REMAINDER and is
		 * indistinguishable from one that is not.
		 *
		 * AND THE METADATA IS NOT A FLAG. `content = "remainder"` tells a
		 * reader it is holding the wrong field; it does not let them fix it.
		 * `psi_c` is recoverable from neither the mesh, nor the space, nor the
		 * coefficients -- only from the CONDUCTORS. So the conductor TABLE is
		 * written below, not just the count and the total current that the
		 * attributes above carry: each one's geometry, its current and `mu0`,
		 * which is everything meq::ConductorField needs to reconstruct `psi_c`
		 * exactly at any point. A few dozen numbers beside a field of tens of
		 * thousands.
		 *
		 * THE INVERSION IS WORTH STATING BECAUSE IT IS THE OPPOSITE OF WHAT THE
		 * NAMES SUGGEST, and tools/README.md says it too: under a split the
		 * LOSSY interchange format carries the physically exact field -- the
		 * grid samples `psi_p + psi_c` pointwise, CS-4 -- while the EXACT
		 * format, the `.gf`, carries a remainder.
		 *
		 * WHY THIS FILE AND NOT A FIFTH ONE. The `.nc` is already here, already
		 * has attributes, and adding variables is backward compatible: every
		 * existing reader of `psi( Z, R )` is untouched. One file, two
		 * representations.
		 *
		 * THE MESH IS EMBEDDED, as the `mesh` variable, which carries the
		 * geometry the self-contained way round -- and without MEQ
		 * re-implementing a serialiser, because the text IS MFEM's own,
		 * meq::meshText(), the bytes `<stem>.mesh` would hold. That is what
		 * makes this file the restart and the one output a run writes by
		 * default: meq::StoredEquilibrium reads it back, and `meq-convert`
		 * makes the `.mesh`, the `.gf`s and the VTK from it. The PROFILE TABLES
		 * are still named rather than embedded: a `.nc` moved away from its
		 * directory regenerates a configuration that cannot be run, and it
		 * says which files it wanted (TODO, *The output regenerates its input:
		 * the resolved configuration and the profile tables*).
		 */
		{
			mfem::GridFunction const &potentialField = solver->potential();
			mfem::FiniteElementSpace const &potentialSpace =
				*potentialField.FESpace();

			// THE COEFFICIENTS THEMSELVES, host side. HostRead() because a
			// solve under an mfem::Device leaves them device-resident and
			// GridFunction::GetData() is a raw pointer -- the same trap
			// CLAUDE.md records at four other sites.
			potentialField.HostRead();
			std::vector<double> coefficients(
				potentialField.GetData(),
				potentialField.GetData() + potentialField.Size() );
			writer.vector( "psi_dof", "psi_coefficients", coefficients,
			               "every coefficient of the solved potential, in the "
			               "finite element space named by the fe_* attributes; "
			               "psi_h and NOT the post-processed psi*",
			               "Wb/rad" );

			mfem::GridFunction const &fluxField = solver->flux();
			fluxField.HostRead();
			std::vector<double> fluxCoefficients(
				fluxField.GetData(),
				fluxField.GetData() + fluxField.Size() );
			writer.vector( "flux_dof", "flux_coefficients", fluxCoefficients,
			               config->getSource().anisotropy.given
			               ? "every coefficient of the solved flux q, vdim 2 in "
			                 "the ordering named by flux_ordering; under the "
			                 "anisotropy ( 1 - Delta ) grad_bar psi = R q"
			               : "every coefficient of the solved flux q, vdim 2 in "
			                 "the ordering named by flux_ordering; grad_bar psi "
			                 "= R q",
			               "Wb/rad/m^2" );
			// B ITSELF UNDER AN ANISOTROPY, where it is no relabelling of q:
			// what the VTK draws, so that meq-convert draws it too.
			if ( solver->anisotropy() != nullptr )
			{
				field.HostRead();
				writer.vector( "flux_dof", "field_coefficients",
				               std::vector<double>( field.GetData(), field.GetData() + field.Size() ),
				               "every coefficient of the poloidal field as the VTK draws it, in q's space: at q's own "
				               "nodes the total q over 1 - Delta, relabelled, less the subtracted conductors' field",
				               "T" );
			}

			// THE SPACE, so the coefficients mean something. MFEM's collection
			// name is what FiniteElementCollection::New() takes back, which is
			// what makes this a restart rather than a record.
			writer.attribute( "fe_collection",
			                  std::string( potentialSpace.FEColl()->Name() ) );
			writer.attribute( "fe_order", potentialSpace.GetMaxElementOrder() );
			writer.attribute( "fe_vdim", potentialSpace.GetVDim() );
			writer.attribute( "flux_collection",
			                  std::string( fluxField.FESpace()->FEColl()->Name() ) );
			writer.attribute( "flux_vdim", fluxField.FESpace()->GetVDim() );
			writer.attribute( "flux_ordering",
			                  fluxField.FESpace()->GetOrdering()
			                      == mfem::Ordering::byNODES
			                  ? "byNODES" : "byVDIM" );
			if ( wantGridFunctions )
				writer.attribute( "mesh_file", output.prefix + ".mesh" );

			// THE MESH, as MFEM's own text, and psi* beside psi_h: with these
			// the file is the whole discrete answer rather than a reference to
			// files beside it. Taken here, before the VTK stage bends the mesh.
			writer.text( "mesh", meq::meshText( *solveMesh ),
			             "the mesh the solve ran on, in MFEM's mesh format: "
			             "write it to a .mesh file to read it with MFEM or GLVis" );

			// AND ON THE CURVED ADAPTIVE PATH, THE BACKGROUND IT WAS CUT FROM,
			// refined as the loop or an adapt left it, with the digest of the
			// opening background it was refined from: a restart from this file
			// rebuilds its domain from that background, so it solves on the
			// mesh above and takes the whole iterate, and keeps its own
			// configuration's background for later adapts
			// (ADAPTIVE-SESSION-PLAN.md section 2.4). The digest is what says
			// the file's background is a refinement of the restart's own.
			if ( domain && !openingMeshDigest.empty() )
			{
				writer.text( "background_mesh", meq::meshText( domain->background() ),
				             "the background mesh the solve's mesh is cut from, in "
				             "MFEM's mesh format: the [mesh] box as the adaptive "
				             "loop refined it" );
				writer.attribute( "opening_mesh_digest", openingMeshDigest );
			}

			mfem::GridFunction const &starField = solver->postProcessedPotential();
			starField.HostRead();
			std::vector<double> const starCoefficients(
				starField.GetData(), starField.GetData() + starField.Size() );
			writer.vector( "psistar_dof", "psistar_coefficients", starCoefficients,
			               "every coefficient of the post-processed potential psi*, "
			               "in the space named by psistar_collection",
			               "Wb/rad" );
			writer.attribute( "psistar_collection",
			                  std::string( starField.FESpace()->FEColl()->Name() ) );

			// AND THE TRACE, psihat, so the file is the solver's WHOLE iterate:
			// with the flux and potential above it is state() exactly, the
			// flux block being -q (MixedSystemForm's sign; flux() is its Neg()). A
			// restart on the same mesh then starts AT the answer rather than
			// from psi_h with q re-derived and psihat projected.
			mfem::GridFunction const &traceField = solver->trace();
			traceField.HostRead();
			std::vector<double> const traceCoefficients(
				traceField.GetData(), traceField.GetData() + traceField.Size() );
			writer.vector( "trace_dof", "trace_coefficients", traceCoefficients,
			               "every coefficient of the solved trace psihat on the mesh "
			               "faces, in the space named by trace_collection; with "
			               "-flux_coefficients and psi_coefficients it is the "
			               "solver's whole iterate",
			               "Wb/rad" );
			writer.attribute( "trace_collection",
			                  std::string( traceField.FESpace()->FEColl()->Name() ) );

			// AND THE MIDPLANE GAUGE'S KNOTS, R_0 at each, border unknowns of
			// the same Newton: the rest of the iterate, which an exact restart
			// takes verbatim (setMidplaneGaugeCrossingsInitial()).
			if ( !solver->midplaneGaugeCrossings().empty() )
				writer.vector( "midplane_gauge_knot", "midplane_gauge_crossings",
				               solver->midplaneGaugeCrossings(),
				               "the midplane gauge's crossings R_0 at its knots, as the "
				               "solve left them: border unknowns of its Newton",
				               "m" );

			// AND A CONTENT-DRIVEN SESSION'S UNKNOWNS, each ion's N_s and omega
			// at the content knots, values and slopes, as the content system
			// lays them out: border unknowns of the same Newton too.
			if ( contentSystem && solver->contentState().unknowns.size() == contentSystem->size() )
				writer.vector( "content_unknown", "content_unknowns", solver->contentState().unknowns,
				               "a content-driven session's unknowns, each ion's midplane density "
				               "N_s and omega at the content knots, values and psi_N-slopes, "
				               "as its content system lays them out: border unknowns of its Newton",
				               "" );

			// AND THE BAND A BOX'S STATE SERVED, where it served one
			// (writeInverseBand()).
			if ( solvedBand && solvedBand->psiInner == solver->psiAxis()
			     && solvedBand->psiBoundary == solver->psiBoundary() )
				writeInverseBand( writer, *solvedBand, mirrorDecisions );

			// AND THE CURVE THE VTK IS BENT ONTO, so meq-convert bends it
			// without the configuration.
			if ( shape )
			{
				writer.attribute( "shape_major_radius", shape->majorRadius() );
				writer.attribute( "shape_centre_height", shape->centreHeight() );
				writer.attribute( "shape_minor_radius", shape->minorRadius() );
				writer.attribute( "shape_elongation", shape->elongation() );
				if ( !shape->cosines().empty() )
					writer.vector( "shape_cosine", "shape_cosines", shape->cosines(),
					               "MXH c_0 ... c_N of the boundary curve", "" );
				if ( !shape->sines().empty() )
					writer.vector( "shape_sine", "shape_sines", shape->sines(),
					               "MXH s_1 ... s_N of the boundary curve", "" );
			}

			/*
			 * **WHICH FIELD THE COEFFICIENTS ARE**, and this one attribute is
			 * what a `.gf` has no slot for. A reader that does
			 * not look at it is in exactly the position a `.gf` leaves them.
			 */
			writer.attribute( "content",
			                  conductorField ? "remainder (psi - psi_c)"
			                                 : "total (psi)" );

			/*
			 * AND THE CONDUCTORS THEMSELVES WHEN THERE ARE ANY, under EITHER
			 * route. A meshed run's conductors are part of the source rather
			 * than of a difference, so they are not needed to interpret its
			 * coefficients -- but they ARE needed to regenerate its input, and
			 * those are the same mechanism deliberately: the conductors ARE
			 * input parameters, so an output that regenerates its input
			 * carries them by construction. One table, both routes, and the
			 * `conductor_model` attribute above says which was taken.
			 */
			/*
			 * EITHER SOURCE OF ROWS OPENS THIS BLOCK, AND GATING IT ON THE
			 * RECTANGLES ALONE LOSES THE WHOLE TABLE ON A FILAMENT RUN.
			 *
			 * `conductorGeometry` is the driver's meq::CoilSet, and under a
			 * SUBTRACTING [conductors] Model the driver drops it -- deliberately,
			 * because keeping it beside psi_c is the double count with no
			 * symptom. So on `Model = "filament"` it is null, and a guard that
			 * asks only about it skips the filament loop below as well: the
			 * `.nc` then carries `conductor_model = "filament"` and NOT ONE ROW
			 * of the geometry that model is made of.
			 *
			 * That defeats the whole point of the conductors being input
			 * parameters that an output regenerating its input carries by
			 * construction, on exactly the model that needs it most: a
			 * rectangle divided by [conductors] FilamentSize is a stack this
			 * file is the only record of.
			 * theRestartFileSaysWhatItHoldsAndWhatItIsARemainderFrom did not
			 * see it because it poses `Model = "subtracted"`, where the
			 * rectangles survive.
			 */
			std::size_t const rectangleRows =
				conductorGeometry ? conductorGeometry->size() : 0;
			std::size_t const filamentRows =
				conductorField ? conductorField->filamentCount() : 0;

			if ( rectangleRows > 0 || filamentRows > 0 )
			{
				std::vector<double> conductorR, conductorZ, conductorHalfR,
				                    conductorHalfZ, conductorCurrent;
				std::vector<int> conductorKind;

				for ( std::size_t i = 0; i < rectangleRows; ++i )
				{
					meq::Coil const &one = conductorGeometry->coil( i );
					conductorKind.push_back( 0 );
					conductorR.push_back( one.centreR() );
					conductorZ.push_back( one.centreZ() );
					conductorHalfR.push_back( one.halfWidth() );
					conductorHalfZ.push_back( one.halfHeight() );
					conductorCurrent.push_back( one.current() );
				}

				// THE FILAMENTS OF A SUBTRACTED SET ARE A DIFFERENT KIND AND
				// NOT A DEGENERATE RECTANGLE. Half-extents of zero would be a
				// rectangle meq::Coil refuses to construct, so `kind` carries
				// the distinction and the two half-extent columns are zero
				// there -- which is what meq::CurrentFilament means and is not
				// a missing value.
				if ( conductorField )
					for ( std::size_t i = 0;
					      i < conductorField->filamentCount(); ++i )
					{
						meq::CurrentFilament const &one =
							conductorField->filament( i );
						conductorKind.push_back( 1 );
						conductorR.push_back( one.radius() );
						conductorZ.push_back( one.height() );
						conductorHalfR.push_back( 0.0 );
						conductorHalfZ.push_back( 0.0 );
						conductorCurrent.push_back( one.current() );
					}

				if ( !conductorKind.empty() )
				{
					writer.vector( "conductor", "conductor_kind", conductorKind,
					               "0 a rectangle of uniform current density, "
					               "1 a point filament; a filament's two "
					               "half-extents are zero and that is its "
					               "definition rather than a missing value" );
					writer.vector( "conductor", "conductor_R", conductorR,
					               "major radius of the conductor's centre", "m" );
					writer.vector( "conductor", "conductor_Z", conductorZ,
					               "height of the conductor's centre", "m" );
					writer.vector( "conductor", "conductor_half_width",
					               conductorHalfR,
					               "half-extent in R; zero for a filament", "m" );
					writer.vector( "conductor", "conductor_half_height",
					               conductorHalfZ,
					               "half-extent in Z; zero for a filament", "m" );
					writer.vector( "conductor", "conductor_current",
					               conductorCurrent,
					               "total current, ampere-turns", "A" );
					writer.attribute( "mu0",
					                  config->getSource().permeability() );
					if ( conductorField )
						writer.attribute( "conductor_quadrature_order",
						                  conductorField->quadratureOrder() );
				}
			}

			/*
			 * AND THE CONFIGURATION VERBATIM, WHICH IS THE CHEAP HALF OF THE
			 * PROVENANCE AND THE ONLY HALF THAT EXISTS.
			 *
			 * There are two artefacts: the input AS GIVEN, which is
			 * provenance and is trivially correct, and what MEQ ACTUALLY USED,
			 * serialised from meq::Configuration's fields, which would catch a
			 * key accepted and ignored. **THE SECOND IS NOT BUILT**:
			 * meq::Configuration has no serialiser and does not keep the parsed
			 * table -- it reads TOML into typed fields and the toml::value is
			 * gone -- so writing it means writing one, and the test with real
			 * teeth ( parse, serialise, re-parse, require the two
			 * Configurations to agree ) comes with it. That is TODO, *The
			 * output regenerates its input: the resolved configuration and the
			 * profile tables*, and this attribute does not pretend to be it.
			 *
			 * What this IS: enough to re-run. Read `input_toml` out, write it
			 * to a file, and with the `.mesh` and the profile tables named
			 * above it is the run.
			 */
			// The text handed in, or the file's; a run given text has no
			// file to read, and the text is the input as given.
			std::ifstream configStream;
			if ( configText.empty() )
				configStream.open( argument );
			if ( !configText.empty() || configStream )
			{
				std::string const text = !configText.empty() ? configText
					: std::string( ( std::istreambuf_iterator<char>( configStream ) ),
					               std::istreambuf_iterator<char>() );
				writer.attribute( "input_toml", text );
				writer.attribute( "input_file", argument );
			}
			// What a restart compares to know whether its inputs are the
			// ones this state answers (inputFingerprint(), M-480).
			writer.attribute( "input_fingerprint", inputDigest );

			// AND WHERE A RE-SOLVE STARTED: input_toml's [initialguess] is
			// not what this run read.
			if ( !restartFrom.empty() )
				writer.attribute( "warm_start",
				                  "the previous solve's state, through meq::RunOptions::restartFrom" );

			// AND WHICH PROFILES CAME AS TABLES RATHER THAN FROM THE FILES
			// input_toml names, slot by slot, with the abscissa and the
			// size: input_toml alone would name files this run never read.
			if ( !profiles.empty() )
			{
				std::string tables;
				for ( auto const &entry : profiles )
					tables += ( tables.empty() ? "" : "; " ) + entry.first + " ("
					          + meq::profileAbscissaName( entry.second.abscissa ) + ", "
					          + std::to_string( entry.second.knots.size() ) + " knots)";
				writer.attribute( "profile_tables", tables );
			}

		}

		/*
		 * ---- WHAT EACH ELEMENT IS MADE OF: ER-1 ----
		 *
		 * Indexed as the elements of the embedded `mesh`, which is the mesh the solver
		 * classified: the record is the one reported above, not recomputed,
		 * and it is taken before curveBoundaryOnto() moves anything.
		 */
		if ( elementRecord )
			writer.materials( materialTable, *elementRecord );

		writer.close();
		// The .nc as written, held for a front end that reads the answer in
		// memory (Run::dataset()). The root group: psi_c's group, added below
		// by reopening the file, is the restart's, and is not in it.
		written = std::make_shared<meq::Dataset const>( writer.dataset() );

		/*
		 * ---- psi_c, AS A GROUP OF THE FILE JUST CLOSED AND AS ITS OWN ----
		 *
		 * AFTER close(), NOT BEFORE: meq::ConductorStore reopens the file to
		 * add its group, and netCDF will not have two writers on one path.
		 *
		 * The equilibrium gets the group unconditionally when the split is in
		 * use, which is the output half of this -- a consumer that has the
		 * answer then also has the means to warm start from it, and MEQ's `.nc`
		 * is already netCDF-4 so it costs no format change. [conductors]
		 * CacheFile additionally gets a file of its own, written only when this
		 * run did NOT adopt one, so naming the same path every solve writes it
		 * once and reads it thereafter.
		 *
		 * NEITHER MAY FAIL THE RUN. The equilibrium is on disk and correct by
		 * this point; a cache that cannot be written is a slower next run.
		 */
		if ( solver && conductorField )
		{
			meq::ConductorCache const cache = solver->conductorCacheSnapshot();
			if ( !cache.empty() )
			{
				try
				{
					meq::writeConductorCache( stem + ".nc", cache,
					                          meq::conductorCacheGroupName() );

					std::string const &cachePath
						= config->getConductors().cacheFile;
					if ( !cachePath.empty()
					     && !solver->conductorCacheWasAdopted() )
					{
						meq::writeConductorCache( cachePath, cache );
						std::printf( "MEQ: [conductors] psi_c written to %s "
						             "( %d nodal, %d quadrature )\n",
						             cachePath.c_str(),
						             static_cast< int >( cache.nodalPsi.size() ),
						             static_cast< int >(
						                 cache.quadraturePsi.size() ) );
					}
				}
				catch ( std::exception const &error )
				{
					std::printf( "MEQ: warning: psi_c could not be stored, "
					             "which costs the next run a rebuild and "
					             "nothing else:\n     %s\n", error.what() );
				}
			}
		}

		/*
		 * ---- the ( Psi, theta ) flux-surface file, IN-6 ----
		 *
		 * The fourth output format, and the one a 1-D transport code reads. The
		 * other three are a field on a mesh, a picture, and a field on a
		 * rasterised ( R, Z ) lattice; none of them is a set of scalar functions
		 * of a flux label, and reconstructing those at the far end means redoing
		 * the whole of the inversion item in the consumer. tools/README.md says
		 * which reader goes with which.
		 *
		 * BEFORE THE VTK, AND THAT ORDER IS LOAD BEARING. The block below bends
		 * the boundary out onto the true Gamma, which changes the map from
		 * reference to physical space -- and the tracer reads geometry at every
		 * corrector step. Extracting after the bend would trace contours of a
		 * field on a mesh that is no longer the mesh it was solved on. This is
		 * the same reason the comment below gives for the sampler, one consumer
		 * further along.
		 *
		 * A WARNING RATHER THAN AN EXIT WHEN IT FAILS, and the reason is what
		 * the file is. The equilibrium has already been solved, checked and
		 * written; this is a derived product, and there are configurations that
		 * solve perfectly well and have no closed flux surfaces at the levels
		 * asked for -- an annulus, a level outside the plasma, a surface that
		 * leaves the mesh. meq refuses to invent one, per MANTA-COUPLING.md
		 * section 8, and refusing produces no file rather than a plausible one.
		 * Losing the whole run to it would be the wrong trade, so this says so
		 * on stderr and the exit code stays as the solve left it.
		 */
		bool wroteFluxSurfaces = false;
		if ( output.fluxSurfaces && restartStem.empty() )
		{
			try
			{
				if ( config->getSource().supportIsBox() )
				{
					meq::MirrorGeometry const lines =
						writeMirrorSurfaces( output.getFluxSurfaceFile() );
					wroteFluxSurfaces = true;
					int flagged = 0;
					for ( meq::MirrorFieldLine const &line : lines.lines )
						flagged += line.status != 0 ? 1 : 0;
					std::printf( "MEQ: %zu open field lines over psi_N in [ %.3f, %.3f ] "
					             "between the throats |z| = %g, %zu nodes each; %d with a "
					             "status bit set\n",
					             lines.size(), lines.bandEdge, 1.0 - lines.bandEdge,
					             lines.axialEdge, lines.s.size(), flagged );
				}
				else
				{
					meq::FluxSurfaceFamily const family =
						writeFluxSurfaces( output.getFluxSurfaceFile() );

					wroteFluxSurfaces = true;
					std::printf( "MEQ: %zu flux surfaces over Psi_N in [ %.3f, "
					             "%.3f ], %zu nodes each; %d of %zu nodes are band "
					             "data, worst | psi_h - level | %.3e\n",
					             family.size(), family.innerCut, family.outerCut,
					             family.angles, family.extendedNodes(),
					             family.size()*family.angles,
					             family.worstResidual() );
				}
			}
			catch ( std::exception const &error )
			{
				std::fprintf( stderr,
					"MEQ: warning: no flux-surface file was written: %s\n"
					"MEQ:   the equilibrium itself is unaffected and the other "
					"outputs are complete.\n"
					"MEQ:   %s, or look at the mesh where it gave out.\n",
					error.what(),
					config->getSource().supportIsBox()
						? "A box's lines run label to label, with no cut to narrow: refine the mesh at the labels"
						: "Narrow [output] FluxInnerCut/FluxOuterCut" );
			}
		}

		// VTK LAST, AND FOR A REASON. Curving the mesh changes the map from
		// reference to physical space, so everything that reads geometry --
		// writeMfem(), the sampler, the .nc's mesh -- has to have finished.
		// Nothing below touches the mesh again.
		//
		// psi* AGAIN, AND THE SUBDIVISION GOES UP WITH IT. writeVtu()'s
		// subdivision must be the degree of the field being drawn: psi* is
		// P_(k+1), so passing k would sample a degree-(k+1) field at degree-k
		// nodes and throw away exactly the order the post-processing was done
		// to gain.
		//
		// WITH WHAT EACH ELEMENT IS MADE OF, from the record the `.nc` holds.
		// Built after the bending, on the mesh as it is drawn: an order-0
		// field has one value per element and no geometry to bend, and the
		// element numbering the record is indexed by does not move.
		//
		// ONLY WHEN ASKED FOR, and meq::writeEquilibriumVtu() is the whole
		// stage, so that meq-convert draws from the .nc exactly what this
		// would have drawn.
		if ( wantVtk )
		{
			std::unique_ptr<meq::ElementCellData> cells;
			if ( elementRecord )
				cells = std::make_unique<meq::ElementCellData>( *solveMesh,
					materialTable, *elementRecord );
			meq::writeEquilibriumVtu( stem, *solveMesh, shape.get(),
			                          config->getDiscretisation().polynomialDegree,
			                          solver->postProcessedPotential(), field,
			                          config->getDiscretisation().polynomialDegree + 1,
			                          cells.get() );
		}

		// The description goes FIRST on each line and the path last, because
		// the path can be long and absolute and any attempt to align a
		// trailing comment against it collapses. Named individually rather
		// than as "<stem>.*" because the three formats are for three different
		// tools; tools/README.md says which is which.
		//
		// The ParaView line names "<stem>/<name>.pvd" and not "<stem>.pvd":
		// that collection writes a directory with the index inside it. See
		// Output.hpp.
		std::string const name =
			stem.substr( stem.find_last_of( '/' ) + 1 );
		std::printf(
			"MEQ: wall %.3f s = setup %.3f + solve %.3f + output %.3f\n"
			"MEQ: wrote\n"
			"  the equilibrium and its restart:  %s.nc\n"
			"    psi* and B on the (R, Z) grid, %d/%d nodes inside, with the\n"
			"    mesh and every coefficient of psi_h, q and psi*. meq-convert\n"
			"    makes the GLVis and ParaView files from it.\n",
			elapsedSince( started ), setupSeconds, solveSeconds,
			elapsedSince( started ) - setupSeconds - solveSeconds,
			stem.c_str(),
			sampler.locatedCount(), sampler.nodesR()*sampler.nodesZ() );
		if ( wantGridFunctions )
			std::printf(
				"  exact, for GLVis and restart:  %s.mesh\n"
				"                                 %s_psi.gf        (psi_h, degree %d)\n"
				"                                 %s_grad_psi.gf\n"
				"  post-processed, GLVis:         %s_psistar.gf    (psi*, degree %d)\n",
				stem.c_str(),
				stem.c_str(), config->getDiscretisation().polynomialDegree,
				stem.c_str(),
				stem.c_str(), config->getDiscretisation().polynomialDegree + 1 );
		if ( wantVtk )
			std::printf( "  VTK at degree %d, ParaView:     %s/%s.pvd\n",
			             config->getDiscretisation().polynomialDegree + 1,
			             stem.c_str(), name.c_str() );
		if ( series && series->frames() > 0 )
			std::printf( "  %d refinement frames, scrubbable:  %s_cycles/%s_cycles.pvd\n",
			             series->frames(), stem.c_str(), name.c_str() );
		// Named on its own line rather than folded into the block above,
		// because it is the one output that a run may legitimately not have:
		// see the extraction block for why a failure there is a warning.
		if ( wroteFluxSurfaces )
			std::printf( config->getSource().supportIsBox()
			                 ? "  open field lines, 1-D transport:  %s_surfaces.nc\n"
			                 : "  (Psi, theta) surfaces, 1-D transport:  %s_surfaces.nc\n",
			             stem.c_str() );
		/*
		 * AND UNDER A SPLIT THE LISTING ABOVE IS WRONG WITHOUT THIS, which is
		 * the `.gf`'s limit stated where a user will meet it: "exact, for
		 * GLVis and restart" describes three files holding
		 * a REMAINDER, and the inversion is the opposite of what the names
		 * suggest -- the lossy `.nc` carries the physically exact field,
		 * because it samples, and the exact `.gf` carries a difference.
		 */
		if ( conductorField && wantGridFunctions )
			std::printf(
				"  UNDER [conductors] Model THE THREE EXACT FILES HOLD psi_p,\n"
				"  the REMAINDER, and psi* with them. For a picture of the\n"
				"  physical flux:                 %s_psi_total.gf\n"
				"  (psi_h + I_h( psi_c ), exact at the nodes and interpolated\n"
				"  between them -- a VIEWING artefact, not a restart.)\n"
				"  The restart is %s.nc, which carries the coefficients, the\n"
				"  space, `content`, and the conductor table that says what the\n"
				"  remainder is a remainder FROM.\n",
				stem.c_str(), stem.c_str() );
	}
	catch ( std::exception const &error )
	{
		std::fprintf( stderr, "MEQ: could not write output: %s\n", error.what() );
		return OutputFailed;
	}

	if ( wantProfile && solver )
	{
		/*
		 * THE RUN'S OWN LEGS, NOT THE LAST SOLVE'S, AND THEY CLOSE AGAINST THE
		 * WALL CLOCK.
		 *
		 * A moving-support run calls solve() once per sweep and an adaptive one
		 * once per cycle, so a per-solve profile cannot be compared against a
		 * wall clock covering all of them -- on the diverted machine case that
		 * is 0.69 s of legs printed beside a 4.3 s solve phase, which reads as
		 * five sixths missing and is three sweeps. runStepProfile() adds them.
		 *
		 * THE `cores` COLUMN IS WHY THIS EXISTS. It is `cpu/wall` over the
		 * leg, so it is the mean number of cores busy in it: a leg that
		 * threads reads near OMP_NUM_THREADS and one that does not reads near
		 * 1, in one run. **It counts barrier spin**, so take the profile under
		 * `OMP_WAIT_POLICY=passive` or a leg whose threads mostly wait will
		 * read high; see MEASUREMENTS.md M-126, where that is two fifths of
		 * the process.
		 *
		 * `computeHSeconds` IS A SLICE OF `gradientSeconds` AND NOT A LEG, and
		 * the same is true of the five under `constraint location`. They are
		 * printed indented and left out of the sum, which is what the explicit
		 * `other (remainder)` is for.
		 */
		meq::GradShafranovSolver::StepProfile const &p = solver->runStepProfile();
		double const runWall = elapsedSince( started );
		double const runCpu = cpuNow() - startedCpu;
		double const whole = runWall > 0.0 ? runWall : 1.0;
		auto cores = []( double seconds, double cpuSeconds )
		{
			return ( seconds > 1.0e-6 ) ? cpuSeconds/seconds : 0.0;
		};
		// A DASH AND NOT A ZERO where there is no ratio to report, which is
		// two different cases and both would read as "serial" written as 0.00:
		// a leg that did not run, and ComputeH, whose accumulator is
		// upstream's and has no CPU counterpart. An instrument that cannot
		// tell "did not measure" from "measured one core" is worse than one
		// that stays silent.
		auto leg = [ whole, &cores ]( char const *name, double seconds,
		                              double cpuSeconds, long calls )
		{
			char busy[ 16 ];
			if ( seconds > 1.0e-6 && cpuSeconds > 0.0 )
				std::snprintf( busy, sizeof busy, "%7.2f",
				               cores( seconds, cpuSeconds ) );
			else
				std::snprintf( busy, sizeof busy, "%7s", "-" );
			std::printf( "MEQ:   %-24s %8.3f %6.1f%% %s %10ld\n",
			             name, seconds, 100.0*seconds/whole, busy, calls );
		};

		std::printf( "MEQ: where the run went -- wall %.3f s, cpu %.3f s, "
		             "%.2f cores on average\n", runWall, runCpu,
		             cores( runWall, runCpu ) );
		std::printf( "MEQ:   %-24s %8s %7s %7s %10s\n",
		             "", "wall s", "share", "cores", "calls" );
		leg( "setup", setupSeconds, setupCpuSeconds, 1 );
		leg( "solve", solveSeconds, solveCpuSeconds, p.solves );
		// The residual estimator: each adaptive cycle's, in the solve phase,
		// and an adapt's opening one. Its busy cores are the check that its
		// loops thread.
		leg( "  of which estimate", estimateSeconds, estimateCpuSeconds,
		     static_cast<long>( estimateCalls ) );
		leg( "output", runWall - setupSeconds - solveSeconds,
		     runCpu - setupCpuSeconds - solveCpuSeconds, 1 );
		// THE BIGGEST THING IN THE OUTPUT PHASE IS NOT GRID-SHAPED. postProcess()
		// is MixedSystemForm::Reconstruct(), four integrators re-assembled at the
		// enriched order per element -- the price of reporting psi* rather than
		// psi_h, and it does not move with the output grid.
		leg( "  of which postProcess", postSeconds, postCpuSeconds, 1 );
		if ( bandSolveSeconds > 0.0 || bandReadSeconds > 0.0 || bandTangentSeconds > 0.0 )
		{
			leg( "  of which band solve", bandSolveSeconds, bandSolveCpuSeconds, 1 );
			leg( "  of which band read", bandReadSeconds, bandReadCpuSeconds, 1 );
			leg( "  of which band tangent", bandTangentSeconds, bandTangentCpuSeconds, 1 );
		}

		std::printf( "MEQ: the solve phase by leg, over %ld solve%s\n",
		             p.solves, p.solves == 1 ? "" : "s" );
		leg( "residual", p.residualSeconds, p.residualCpuSeconds,
		     p.residualCalls );
		leg( "gradient", p.gradientSeconds, p.gradientCpuSeconds,
		     p.gradientCalls );
		leg( "  of which ComputeH", p.computeHSeconds, 0.0, p.computeHCalls );
		leg( "trace factorisation", p.traceFactorSeconds,
		     p.traceFactorCpuSeconds, p.traceFactorCalls );
		leg( "trace backsolve", p.traceSolveSeconds, p.traceSolveCpuSeconds,
		     p.traceSolveCalls );
		// DISJOINT from the backsolve above, not a slice of it: the wall time
		// of MixedSystemNPCSolver::ArrayMult() less the trace solve inside it, which
		// is NPCReduce(), NPCRecover() and the staging around them. Zero off
		// the bordered path, where nothing queues a column.
		leg( "NPC reduce+recover", p.npcTraversalSeconds,
		     p.npcTraversalCpuSeconds, p.npcTraversalCalls );
		// Upstream's own three parts of the line above, on its clock and with
		// no CPU counterpart, so no cores column. See StepProfile.
		leg( "  of which reduce", p.npcReduceSeconds, 0.0, p.npcTraversalCalls );
		leg( "  of which recover", p.npcRecoverSeconds, 0.0, p.npcTraversalCalls );
		leg( "  of which staging", p.npcStagingSeconds, 0.0, p.npcTraversalCalls );
		leg( "plasma fill", p.componentSeconds, p.componentCpuSeconds,
		     p.componentCalls );
		leg( "constraint location", p.constraintSeconds,
		     p.constraintCpuSeconds, p.constraintCalls );
		leg( "  of which axis", p.axisSeconds, p.axisCpuSeconds, p.axisCalls );
		leg( "    cold full sweep", p.axisSweepSeconds, p.axisSweepCpuSeconds,
		     p.axisSweepCalls );
		leg( "  of which X-point", p.xPointSeconds, p.xPointCpuSeconds,
		     p.xPointCalls );
		leg( "  of which limiter", p.limiterSeconds, p.limiterCpuSeconds,
		     p.limiterCalls );
		leg( "  of which I_p", p.currentSeconds, p.currentCpuSeconds,
		     p.currentCalls );
		leg( "border assembly", p.borderAssemblySeconds,
		     p.borderAssemblyCpuSeconds, p.borderAssemblyCalls );
		// ROUTE A's CONTENT ROWS (the last solve's): the step's preparation,
		// the content refreshes (the moments at each iterate) and the
		// elimination, beside the legs above and in no leg of them, so all
		// three inside "other (remainder)" (M-660: 95.96 s of remainder
		// against 43.73 + 50.90 + 0.95 s).
		if ( solver->contentSource() != nullptr )
		{
			meq::GradShafranovSolver::ContentState const &c = solver->contentState();
			std::printf( "MEQ: the content rows, the last solve: %d steps prepared in %.2f s\n", c.stepsPrepared,
			             c.stepSeconds );
			char const *const parts[] = { "  columns C", "  their face terms", "  moments' rows",
			                              "  moments' point sums", "  rows and their LU" };
			for ( std::size_t i = 0; i < c.stepPartSeconds.size(); ++i )
				leg( parts[ i ], c.stepPartSeconds[ i ], c.stepPartCpuSeconds[ i ], c.stepsPrepared );
			leg( "content refresh", c.refreshSeconds, c.refreshCpuSeconds, c.refreshes );
			leg( "content elimination", c.eliminationSeconds, c.eliminationCpuSeconds, c.correctedSteps );
		}
		// PRINTED UNDER ITS OWN PARENT. This is exteriorTransmissionRows()
		// sweeping Gamma for the exterior modes, which is inside `border
		// assembly` and is NOT inside `constraint location`, where this line
		// used to sit -- a sub-slice printed under the wrong parent is a share
		// of the wrong denominator, and this one read 0.000 on every case
		// while the sweep it names cost about 1% of the run.
		leg( "  of which transmission", p.transmissionSeconds,
		     p.transmissionCpuSeconds, p.transmissionCalls );
		leg( "border dense solve", p.borderSolveSeconds,
		     p.borderSolveCpuSeconds, p.borderSolveCalls );
		leg( "re-assembly", p.prepareSeconds, p.prepareCpuSeconds,
		     p.prepareCalls );
		leg( "other (remainder)", p.otherSeconds(), p.otherCpuSeconds(), 0 );
		// AND WHAT THE LEGS DO NOT COVER, named rather than left to be found
		// by subtracting: solve() is entered once per sweep and the driver's
		// own work between them -- deciding the support, printing the row --
		// is outside every one of them.
		// EVERYTHING IN THE SOLVE PHASE THAT IS NOT IN A solve(), which is not
		// only "between": makeSolver() runs lazily at the first solve, so the
		// spaces, the forms and the warm-start interpolation are in here too.
		// Named rather than left to be found by subtracting.
		leg( "outside solve()", solveSeconds - p.totalSeconds,
		     solveCpuSeconds - p.totalCpuSeconds, p.solves );
		leg( "  of which makeSolver", buildSeconds, buildCpuSeconds, 1 );
		{
			meq::GradShafranovSolver::BuildProfile const &b = solver->buildProfile();
			leg( "    buildForms", b.formsSeconds, b.formsCpuSeconds, b.forms );
			leg( "    tau's face cache", b.faceCacheSeconds, b.faceCacheCpuSeconds, b.faceCaches );
			leg( "    conductor cache", b.conductorCacheSeconds, b.conductorCacheCpuSeconds, b.conductorCaches );
			leg( "    cut tables", b.cutTablesSeconds, b.cutTablesCpuSeconds, b.cutTableBuilds );
			leg( "    EnableHybridization", b.hybridizationSeconds, b.hybridizationCpuSeconds, b.hybridizations );
		}
		leg( "  of which support move", supportSeconds, supportCpuSeconds,
		     p.solves );
		// The axis diagnostics, which root the mesh and are the driver's own.
		leg( "  of which axis checks", checkSeconds, checkCpuSeconds, 1 );
		// AND THE TWO THAT NAME WHAT THE THREE ABOVE LEFT OVER. The driver's
		// own prepare() is a full FormLinearSystem() once per adaptive cycle;
		// the sweep overhead is the support loop's body less the support move
		// and less the solve. Both are instruments: see their declarations.
		leg( "  of which driver prepare", driverPrepareSeconds,
		     driverPrepareCpuSeconds, 1 );
		leg( "  of which sweep overhead", sweepOverheadSeconds,
		     sweepOverheadCpuSeconds, sweepsRun );
		// THE TWO REGIME PREDICATES, printed beside the legs they explain.
		// Both are silent when false: the answer does not change and only the
		// gradient leg grows. See fluxMassIsPrefactored().
		std::printf( "MEQ:   flux mass prefactored (PotNL) %s, condensation "
		             "cache %s\n",
		             solver->fluxMassIsPrefactored() ? "yes" : "NO",
		             solver->condensationCacheTaken() ? "yes" : "NO" );
		// Asked after the output stage, because the reconstruction's
		// predicate is asked of the enriched spaces postProcess() builds.
		std::printf( "MEQ:   constraint block batched %s, reconstruction batched %s\n",
		             solver->batchedConstraintAssemblyTaken() ? "yes" : "NO",
		             solver->batchedReconstructionTaken() ? "yes" : "NO" );
		// Whether the batched routes weigh their points on the device: the
		// face term through the stabilization's rule, the flux mass through
		// R as a field. NO means a per-point host loop inside a batched route.
		std::printf( "MEQ:   face weights on device %s, flux mass weights on device %s\n",
		             solver->faceWeightsOnDevice() ? "yes" : "NO",
		             solver->fluxMassWeightsOnDevice() ? "yes" : "NO" );
		// WHAT PARDISO DID, from its own outputs. Silent under any other trace
		// solver, where there is nothing to read. See StepProfile.
		if ( p.traceSolvePhases > 0 )
			std::printf( "MEQ:   trace refinement %ld steps over %ld solve "
			             "phases, at most %d in one, cap %d; %ld pivots perturbed "
			             "over %ld factorisations\n",
			             p.traceRefinementSteps, p.traceSolvePhases,
			             p.traceRefinementMost, solver->traceRefinementCap(),
			             p.tracePerturbedPivots, p.traceFactorCalls );
		// The factors' size and cost as PARDISO's analysis reported them,
		// whether it ran reproducibly, iparm[17], iparm[18] and iparm[33], and
		// the MKL threads its calls ran at ([solver] TraceSolverThreads).
		if ( p.traceFactorNonzeros > 0 )
			std::printf( "MEQ:   trace factors %ld nonzeros, %ld MFLOP to "
			             "factorise; reproducible %s; on %d MKL threads (%s)\n",
			             p.traceFactorNonzeros, p.traceFactorMflops,
			             solver->traceSolverReproducible() > 0
			                 ? ( "at N = " + std::to_string( solver->traceSolverReproducible() ) ).c_str()
			                 : "off",
			             p.traceThreads,
			             solver->traceSolverThreads() == meq::GradShafranovSolver::traceThreadsFromOpenMP
			                 ? "the OpenMP budget"
			                 : solver->traceSolverThreads() == 0 ? "MKL's inherited count" : "TraceSolverThreads" );
		if ( p.elementColours > 0 )
			std::printf( "MEQ:   element colours %d, the passes NPCReduce runs\n",
			             p.elementColours );
		// The HDG face term's quadrature table (meq::FaceQuadratureTable):
		// what tabulating it holds, to set beside the factors above.
		if ( meq::FaceQuadratureTable const *table = solver->faceQuadratureTable() )
			std::printf( "MEQ:   face quadrature table %.2f MB: %zu face points, %zu element and %zu trace "
			             "shape tables\n",
			             static_cast< double >( table->bytes() )/1.0e6, table->pointCount(),
			             table->elementShapeTableCount(), table->traceShapeTableCount() );
		/*
		 * UPSTREAM'S CALLER-INTEGRAND ROUTE, ASKED OF THE LIBRARY AFTER THE
		 * SOLVE RATHER THAN INFERRED FROM A PREDICATE LIST.
		 *
		 * A route that falls back silently is one nobody measures -- which is
		 * upstream's own reason for making these public -- and MEQ has been
		 * caught twice reasoning about which batched route it takes instead of
		 * asking. The source rule is printed beside them because it is the one
		 * condition MEQ itself controls and the likeliest reason for a NO.
		 */
		std::printf( "MEQ:   batched nonlinear residual %s, gradient %s, "
		             "explicit source rule %s, device integrand %s\n",
		             solver->batchedNonlinearResidualTaken() ? "yes" : "NO",
		             solver->batchedNonlinearGradientTaken() ? "yes" : "NO",
		             solver->sourceRuleIsExplicit() ? "yes" : "NO",
		             solver->deviceIntegrandTaken() ? "yes" : "NO" );
		// TWO PREDICATES ABOUT THE SAME PAIR OF LEGS, AND THEY ANSWER
		// DIFFERENT QUESTIONS. CanBatchLocalSolve() is about the
		// SINGLE-column overloads' element solves; CanBatchNPCTraversal() is
		// about the whole traversal, blocked overloads included, which is what
		// MEQ's bordered step actually calls through ArrayMult().
		std::printf( "MEQ:   batched local solve (NPCReduce/NPCRecover) %s, "
		             "whole NPC traversal %s\n",
		             solver->batchedLocalSolveTaken() ? "yes" : "NO",
		             solver->batchedNpcTraversalTaken() ? "yes" : "NO" );
		// DEVICE-PLAN.md section 3.3 item 4. Printed beside the other route
		// predicates because it is one: the kernel is built and bit-identical,
		// and whether it RUNS is decided by where the border's columns happen
		// to be when the fill reaches them.
		/*
		 * TAKEN AND DECLINED, OVER THE LAST solve(). **IT IS NOT THE SAME
		 * POPULATION AS THE `of which axis` LEG ABOVE AND THAT IS NOT YET
		 * EXPLAINED**: machine-f-diiid reads 6 taken against 19 axis calls
		 * with ZERO declines and zero cold sweeps, so every call the route
		 * was asked for it answered, and the other thirteen reached the leg
		 * timer by a path that does not consult it. Printed as a pair with
		 * the declines because the useful reading is `declined == 0`; do not
		 * read `taken` against `axisCalls` until the two are reconciled.
		 */
		std::printf( "MEQ:   axis and X-point field evaluations on device: "
		             "%ld taken, %ld declined\n",
		             solver->axisRoutesTakenOnDevice(),
		             solver->axisRoutesDeclinedOnDevice() );
		// AND THE ITERATE'S OTHER HOST READERS, which ResidentIterate.hpp names:
		// the plasma loops, the transmission and psi_bnd rows, the cold state.
		// Gated on the same predicate, so zero and zero until something keeps
		// the iterate on the device -- or MEQ_AXIS_DEVICE=force says to.
		std::printf( "MEQ:   other iterate readers on device: "
		             "%ld taken, %ld declined\n",
		             solver->iterateRoutesTakenOnDevice(),
		             solver->iterateRoutesDeclinedOnDevice() );
		std::printf( "MEQ:   bordered row dots on device %s\n",
		             solver->borderDotsRanOnDevice() ? "yes" : "NO" );

		/*
		 * THE CROSSING COUNT -- DEVICE-PLAN.md §4 STAGE 4b.
		 *
		 * Correctness cannot tell a resident step from a partial one: M-187 is
		 * a run that matched the host to every printed digit while doing 4x the
		 * work. Nor can a clock on this card. So the number that says whether
		 * residency is ARRIVING is how often the host takes a state the device
		 * wrote, per Newton step -- and it needs no GPU, which is what makes it
		 * the one throughput-shaped acceptance this machine can honour.
		 *
		 * READS and TRANSFERS are both printed because their RATIO is the
		 * finding. A read is a funnel call; a transfer is a funnel call that
		 * found the device holding the live copy. Reads far above transfers
		 * means the funnels are redundant and the state is sitting on the host;
		 * transfers approaching reads means the device is writing between them,
		 * which is what a resident step looks like. With no --device the
		 * transfer count is necessarily ZERO, and that is the instrument
		 * working rather than a bug.
		 */
		meq::CrossingCount const &cross = meq::crossings();
		double const steps = p.gradientCalls > 0
			? static_cast<double>( p.gradientCalls ) : 1.0;
		std::printf( "MEQ:   host reads of device-written state: %ld reads, "
		             "%ld transfers, %.3g MB\n"
		             "MEQ:     per Newton step: %.1f reads, %.1f transfers\n",
		             cross.reads, cross.transfers,
		             static_cast<double>( cross.entries )*sizeof( double )
		                 /( 1024.0*1024.0 ),
		             cross.reads/steps, cross.transfers/steps );

		/*
		 * AND THE OTHER DIRECTION, WHICH HAD NO COUNTER AT ALL UNTIL PHASE B
		 * NEEDED ONE.
		 *
		 * DEVICE-PLAN.md section 3.3 defines phase B as *one upload*, and the
		 * line above counts host reads -- downloads. *An instrument that can
		 * see one direction of the bus cannot measure a plan whose first phase
		 * is an upload.* A device read moves data exactly when the host holds
		 * the live copy and the device does not, which is the mirror of the
		 * condition the download counter asks.
		 */
		std::printf( "MEQ:   device reads of host-written state: %ld reads, "
		             "%ld uploads, %.3g MB\n",
		             cross.deviceReads, cross.uploads,
		             static_cast<double>( cross.uploadEntries )*sizeof( double )
		                 /( 1024.0*1024.0 ) );

		/*
		 * BY RESIDENCY PHASE, WHICH IS WHAT TURNS A NUMBER INTO A VERDICT.
		 *
		 * A transfer in phase B or D is the plan working: the upload that
		 * configures the device problem and the one download that returns the
		 * answer. The same transfer in phase C is the thing residency exists to
		 * remove. A single total is an average over populations with opposite
		 * meanings, so the headline above cannot say whether residency is
		 * arriving -- only this split can, and **phase C is the row to read**.
		 */
		std::printf( "MEQ:   by residency phase (DEVICE-PLAN.md 3.3):\n" );
		for ( int k = 0; k < meq::phaseCount; ++k )
		{
			meq::Phase const which = static_cast<meq::Phase>( k );
			meq::CrossingCount const &ph = meq::crossingPhases()[ k ];
			if ( ph.reads == 0 && ph.deviceReads == 0 )
				continue;
			// The megabytes beside the counts: a phase of many small transfers
			// and a phase of one large one read the same in a count, and the
			// difference is the whole of what porting a host reader buys: a
			// port can raise phase C's transfers while its bytes fall sevenfold.
			std::printf( "MEQ:     %-10s %6ld down (%.1f/step) %.3g MB, "
			             "%6ld up %.3g MB, of %ld + %ld funnels%s\n",
			             meq::phaseName( which ), ph.transfers,
			             ph.transfers/steps,
			             static_cast<double>( ph.entries )*sizeof( double )
			                 /( 1024.0*1024.0 ),
			             ph.uploads,
			             static_cast<double>( ph.uploadEntries )*sizeof( double )
			                 /( 1024.0*1024.0 ),
			             ph.reads, ph.deviceReads,
			             which == meq::Phase::Solve
			                 ? "   <- the one to drive to zero" : "" );
		}

		// AND WHERE THEY ARE, because a single number names nothing to do.
		// The five busiest funnels, by LINE NUMBER.
		//
		// THE KEY IS A LINE AND NOT A ( FILE, LINE ), WHICH IS A LIMITATION
		// OF THIS TABLE AND NOT OF THE COUNTS ABOVE IT. Funnels are registered
		// from several files in src/meq -- GradShafranov.cpp, CriticalPoints.cpp,
		// DeviceBasis.cpp, AxisSearchDevice.cpp and PointLocator.cpp among them
		// -- and two sites sharing a line number would be SUMMED into one row.
		// The totals, the two directions and the phase split are unaffected;
		// only the attribution of a row could merge. Check the line against
		// more than one file before reading a row as naming a site.
		// SORTED BY TRANSFERS AND NOT BY READS. A read that moves nothing is
		// free, so the site with the most reads is not the site to attack --
		// a table ordered by reads is ordered the wrong way for exactly that
		// reason. Reads are shown beside them because the RATIO is the finding.
		std::vector<std::pair<long, int>> busiest;
		for ( auto const &entry : meq::crossingSites() )
			busiest.emplace_back( entry.second.transfers, entry.first );
		std::sort( busiest.rbegin(), busiest.rend() );
		for ( std::size_t k = 0; k < busiest.size() && k < 6; ++k )
		{
			meq::CrossingCount const &site =
				meq::crossingSites()[ busiest[ k ].second ];
			if ( site.transfers == 0 )
				break;
			std::printf( "MEQ:     line %d  %ld transfers (%.1f/step), "
			             "%.3g MB, of %ld reads\n",
			             busiest[ k ].second, site.transfers,
			             site.transfers/steps,
			             static_cast<double>( site.entries )
			                 *sizeof( double )/( 1024.0*1024.0 ),
			             site.reads );
		}
		/*
		 * AND THE UPLOAD SITES, SEPARATELY, because they are a different
		 * question with a different right answer. A download site wants its
		 * count driven to zero; an upload site in phase B wants its count to be
		 * ONE, and the thing worth seeing is a site that uploads once per
		 * Newton step because something keeps invalidating what it put there.
		 */
		std::vector<std::pair<long, int>> uploaders;
		for ( auto const &entry : meq::crossingSites() )
			if ( entry.second.uploads > 0 )
				uploaders.emplace_back( entry.second.uploads, entry.first );
		std::sort( uploaders.rbegin(), uploaders.rend() );
		for ( std::size_t k = 0; k < uploaders.size() && k < 6; ++k )
		{
			meq::CrossingCount const &site =
				meq::crossingSites()[ uploaders[ k ].second ];
			std::printf( "MEQ:     line %d  %ld uploads (%.1f/step), "
			             "%.3g MB, of %ld device reads\n",
			             uploaders[ k ].second, site.uploads,
			             site.uploads/steps,
			             static_cast<double>( site.uploadEntries )
			                 *sizeof( double )/( 1024.0*1024.0 ),
			             site.deviceReads );
		}

		std::fflush( stdout );
	}

	return inverseTargetsShort ? TargetsNotMet : Solved;
}
