#include "Config.hpp"

// maximumFilamentsPerCoil, so that a stack too fine to build is refused at
// parse with the block's name in the message rather than out of
// meq::filamentStack three layers down. MFEM-free, like everything Config
// reaches: Coils.hpp pulls Source.hpp and Profiles.hpp and nothing else.
#include "Coils.hpp"
#include "ContentSource.hpp"
// defaultCircuitName, the one circuit name [[circuits]] may not take.
#include "Materials.hpp"
#include "RotatingSource.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <initializer_list>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

/*
 * Parsing and validation of a MEQ configuration file. See Config.hpp for the
 * shape of the schema; this file is the only place that knows the spelling of a
 * key or the value of a default.
 *
 * The key names below are UpperCamelCase and the C++ members they are read into
 * are lowerCamelCase. That is deliberate; Config.hpp says why.
 *
 * Two things here are worth the space they take.
 *
 * First, every number is read through asFloat()/asInteger() rather than through
 * toml::find<double>. TOML distinguishes 1 from 1.0, and toml11 does too:
 * find<double> on the node `RMin = 0` throws toml::type_error, and -- worse --
 * find_or<double>( v, "RMin", 1.0 ) silently returns the *default* 1.0 for that
 * same node, because a failed conversion is indistinguishable from a missing
 * key. An author writing `RMin = 0` means the number zero, so both spellings
 * are accepted below. (The converse is not true: a float where a count belongs,
 * `NR = 4.0`, is rejected rather than truncated.)
 *
 * Second, an unknown key is an error, and the message names the nearest
 * accepted key. The configuration this replaces ignored unknown keys, and its
 * one shipped example paid for it: the example set OutputMeshFile and
 * PsiResolution where the parser read FinalMeshFile and CellSize, so half of it
 * did nothing -- and the file could not be loaded at all, since the key the
 * parser did require was missing. A misspelt key that changes nothing is the
 * worst failure mode a configuration format has, because the run still produces
 * a plausible answer.
 */

namespace meq
{

	namespace
	{

		// THE BANNER BELONGS TO WHOEVER IS PRINTING, NOT TO THE MESSAGE.
		// src/meq/Run.cpp prefixes every line it writes with "MEQ: ", and its
		// catch blocks take std::exception, so a banner here as well produced
		// "MEQ: MEQ: configuration error in ...". That went unread for as long
		// as the project spelled itself in lower case, and the rename to MEQ
		// made it obvious. Every other exception MEQ throws identifies itself
		// by a namespace-qualified function name -- meq::SplineProfile::fromFile
		// and its kind -- rather than by a banner, so this one now says what
		// went wrong and where, and nothing about who it came from.
		std::string formatMessage( std::string const & file, std::string const & key, std::string const & message )
		{
			std::string text = "configuration error";
			if ( !file.empty() )
				text += " in '" + file + "'";
			if ( !key.empty() )
				text += ", key '" + key + "'";
			text += ": " + message;
			return text;
		}

		// Levenshtein distance, for the did-you-mean on an unknown key.
		std::size_t editDistance( std::string const & a, std::string const & b )
		{
			std::vector< std::size_t > previous( b.size() + 1 );
			std::vector< std::size_t > current( b.size() + 1 );

			for ( std::size_t j = 0; j <= b.size(); ++j )
				previous[ j ] = j;

			for ( std::size_t i = 1; i <= a.size(); ++i )
			{
				current[ 0 ] = i;
				for ( std::size_t j = 1; j <= b.size(); ++j )
				{
					std::size_t const substitution = previous[ j - 1 ] + ( a[ i - 1 ] == b[ j - 1 ] ? 0 : 1 );
					current[ j ] = std::min( { previous[ j ] + 1, current[ j - 1 ] + 1, substitution } );
				}
				previous = current;
			}

			return previous[ b.size() ];
		}

		// The closest candidate to `key`, or "" when nothing is close enough to
		// be worth printing. A suggestion that looks nothing like what was
		// written sends the reader off to check a key they never typed.
		std::string nearestKey( std::string const & key, std::initializer_list< char const * > candidates )
		{
			std::string best;
			std::size_t bestDistance = std::numeric_limits< std::size_t >::max();

			for ( char const * candidate : candidates )
			{
				std::size_t const distance = editDistance( key, candidate );
				if ( distance < bestDistance )
				{
					bestDistance = distance;
					best = candidate;
				}
			}

			std::size_t const tolerance = std::max< std::size_t >( 2, key.size()/3 );
			return ( bestDistance <= tolerance ) ? best : std::string();
		}

		std::string listOf( std::initializer_list< char const * > names )
		{
			std::string text;
			for ( char const * name : names )
				text += ( text.empty() ? "" : ", " ) + std::string( name );
			return text;
		}

		// Accessors for one TOML table, carrying enough context to name the
		// offending key and file in any error they throw.
		//
		// An optional table that is absent is represented by a null `values`,
		// and every getFooOr() then returns its default -- so "[solver] omitted
		// entirely" and "[solver] present but empty" behave identically.
		class Table
		{
			public:
				Table( toml::value const & document, std::string const & tableName, std::string const & configFile, bool required )
					: values( nullptr ), name( tableName ), file( configFile )
				{
					if ( !document.contains( tableName ) )
					{
						if ( required )
							throw ConfigError( file, name, "required table [" + name + "] is missing" );
						return;
					}

					toml::value const & table = document.at( tableName );
					if ( !table.is_table() )
						throw ConfigError( file, name, "[" + name + "] must be a table, but is a " + toml::to_string( table.type() ) );

					values = &table;
				};

				/// A table nested inside another, as [boundary.shape] is inside
				/// [boundary]. Needed because the constructor above resolves a
				/// FLAT key -- document.contains( "boundary.shape" ) looks for a
				/// key spelled with a dot, which TOML does not create; the dotted
				/// header nests instead. An absent parent gives an absent child,
				/// which is what lets [boundary.shape] be optional without the
				/// caller checking twice.
				Table( Table const & parent, std::string const & childName,
				       std::string const & configFile, bool required )
					: values( nullptr ), name( parent.name + "." + childName ),
					  file( configFile )
				{
					if ( !parent.isPresent() || !parent.values->contains( childName ) )
					{
						if ( required )
							throw ConfigError( file, name, "required table [" + name + "] is missing" );
						return;
					}

					toml::value const & table = parent.values->at( childName );
					if ( !table.is_table() )
						throw ConfigError( file, name, "[" + name + "] must be a table, but is a " + toml::to_string( table.type() ) );

					values = &table;
				};

				bool isPresent() const { return values != nullptr; };

				/// True for an absent table AND for a present but empty one.
				/// Both mean "the author wrote nothing here", which is what a
				/// caller asking the question wants to know.
				bool isEmpty() const
				{
					return values == nullptr || values->as_table().empty();
				};

				bool has( std::string const & key ) const { return find( key ) != nullptr; };

				/// Whether the key is present and a string, for a key that
				/// takes a word or a number.
				bool holdsString( std::string const & key ) const
				{
					toml::value const * value = find( key );
					return value != nullptr && value->is_string();
				};

				double getFloat( std::string const & key ) const { return asFloat( key, require( key ) ); };
				int getInteger( std::string const & key ) const { return asInteger( key, require( key ) ); };
				std::string getString( std::string const & key ) const { return asString( key, require( key ) ); };

				double getFloatOr( std::string const & key, double fallback ) const
				{
					toml::value const * value = find( key );
					return ( value == nullptr ) ? fallback : asFloat( key, *value );
				};

				int getIntegerOr( std::string const & key, int fallback ) const
				{
					toml::value const * value = find( key );
					return ( value == nullptr ) ? fallback : asInteger( key, *value );
				};

				/// An array of numbers, empty if the key is absent. Every element
				/// goes through asFloat(), so [ 1, 0.5 ] is accepted and a
				/// mistyped [ 1, "0.5" ] is refused by element rather than
				/// silently becoming a default -- the same reasoning as asFloat()
				/// itself, recorded at the top of this file.
				std::vector< double > getFloatArrayOr( std::string const & key ) const
				{
					toml::value const * value = find( key );
					if ( value == nullptr )
						return {};
					if ( !value->is_array() )
						fail( key, "must be an array of numbers, but is a " + toml::to_string( value->type() ) );

					std::vector< double > numbers;
					auto const & elements = value->as_array();
					numbers.reserve( elements.size() );
					for ( std::size_t i = 0; i < elements.size(); ++i )
						numbers.push_back( asFloat( key + "[" + std::to_string( i ) + "]",
						                            elements[ i ] ) );
					return numbers;
				};

				/// As getFloatArrayOr(), for an array of INTEGERS -- a list of
				/// mesh element attributes, which is the only thing MEQ reads
				/// this way. An entry that is not an integer fails rather than
				/// truncating: `30.5` is not an attribute and silently becoming
				/// 30 is the class of error asFloat() exists to stop.
				std::vector< int > getIntegerArrayOr( std::string const & key ) const
				{
					toml::value const * value = find( key );
					if ( value == nullptr )
						return {};
					if ( !value->is_array() )
						fail( key, "must be an array of integers, but is a " + toml::to_string( value->type() ) );

					std::vector< int > numbers;
					auto const & elements = value->as_array();
					numbers.reserve( elements.size() );
					for ( std::size_t i = 0; i < elements.size(); ++i )
						numbers.push_back( asInteger( key + "[" + std::to_string( i ) + "]",
						                              elements[ i ] ) );
					return numbers;
				};

				std::string getStringOr( std::string const & key, std::string const & fallback ) const
				{
					toml::value const * value = find( key );
					return ( value == nullptr ) ? fallback : asString( key, *value );
				};

				/// The elements of an ARRAY OF TABLES, as [[source.species]] is
				/// inside [source]. Empty if the key is absent.
				///
				/// The nested-table constructor above cannot do this: an array of
				/// tables *is* an array, so its is_table() check refuses one --
				/// even though TOML nests [[a.b]] under [a] exactly as [a.b]
				/// does. This is the first array of tables in MEQ's schema.
				///
				/// Each element is named "parent.key[i]", so fail() and
				/// rejectUnknownKeys() on a returned Table qualify a diagnostic
				/// all the way down to source.species[2].Mass without the caller
				/// doing anything. That is the same convention getFloatArrayOr()
				/// uses for an element of a scalar array.
				/// The document itself, so that a TOP-LEVEL array of tables
				/// can be read the same way a nested one is. [[coils]] is the
				/// first of those; [[source.species]] is nested inside [source]
				/// and needed no such thing.
				static Table root( toml::value const & document,
				                   std::string const & configFile )
				{
					return Table( &document, "", configFile );
				};

				std::vector< Table > getTableArrayOr( std::string const & key ) const
				{
					std::vector< Table > tables;

					toml::value const * value = find( key );
					if ( value == nullptr )
						return tables;
					if ( !value->is_array() )
						fail( key, "must be an array of tables, written [[" + qualify( key )
						           + "]], but is a " + toml::to_string( value->type() ) );

					auto const & elements = value->as_array();
					tables.reserve( elements.size() );
					for ( std::size_t i = 0; i < elements.size(); ++i )
					{
						std::string const elementName = qualify( key ) + "[" + std::to_string( i ) + "]";
						if ( !elements[ i ].is_table() )
							throw ConfigError( file, elementName, "must be a table, but is a "
							                   + toml::to_string( elements[ i ].type() ) );

						tables.push_back( Table( &elements[ i ], elementName, file ) );
					}

					return tables;
				};
				bool getBooleanOr( std::string const & key, bool fallback ) const
				{
					toml::value const * value = find( key );
					return ( value == nullptr ) ? fallback : asBoolean( key, *value );
				};

				// Every key present in the table must appear in `accepted`.
				//
				// TODO (schema evolution, see Config.hpp): when a key is
				// renamed, its old spelling belongs here as a deprecated alias
				// that warns and still resolves, rather than being deleted.
				void rejectUnknownKeys( std::initializer_list< char const * > accepted ) const
				{
					if ( values == nullptr )
						return;

					for ( auto const & entry : values->as_table() )
					{
						auto matches = [ &entry ]( char const * candidate ) { return entry.first == candidate; };
						if ( std::any_of( accepted.begin(), accepted.end(), matches ) )
							continue;

						std::string message = "is not a key of [" + name + "]";
						std::string const suggestion = nearestKey( entry.first, accepted );
						if ( !suggestion.empty() )
							message += "; did you mean '" + suggestion + "'?";
						message += " accepted keys are: " + listOf( accepted );

						throw ConfigError( file, qualify( entry.first ), message );
					}
				};

				[[noreturn]] void fail( std::string const & key, std::string const & message ) const
				{
					throw ConfigError( file, qualify( key ), message );
				};

			private:
				/// Wrap a node that has already been resolved, with a name given
				/// outright rather than built from a parent's. Used only by
				/// getTableArrayOr(), whose elements are named "parent.key[i]".
				Table( toml::value const * node, std::string const & elementName, std::string const & configFile )
					: values( node ), name( elementName ), file( configFile )
				{
				};

				/// An empty name is the ROOT document, whose keys qualify to
				/// themselves -- [[coils]] rather than [[.coils]].
				std::string qualify( std::string const & key ) const
				{ return name.empty() ? key : name + "." + key; };

				toml::value const * find( std::string const & key ) const
				{
					if ( values == nullptr || !values->contains( key ) )
						return nullptr;
					return &values->at( key );
				};

				toml::value const & require( std::string const & key ) const
				{
					toml::value const * value = find( key );
					if ( value == nullptr )
						fail( key, "is required but was not specified" );
					return *value;
				};

				double asFloat( std::string const & key, toml::value const & value ) const
				{
					// Both spellings of a number are a number.
					if ( value.is_floating() )
						return value.as_floating();
					if ( value.is_integer() )
						return static_cast< double >( value.as_integer() );

					fail( key, "must be a number, but is a " + toml::to_string( value.type() ) );
				};

				int asInteger( std::string const & key, toml::value const & value ) const
				{
					if ( !value.is_integer() )
						fail( key, "must be an integer, but is a " + toml::to_string( value.type() ) );

					std::int64_t const wide = value.as_integer();
					if ( wide < std::numeric_limits< int >::min() || wide > std::numeric_limits< int >::max() )
						fail( key, "is out of range for an integer" );

					return static_cast< int >( wide );
				};

				std::string asString( std::string const & key, toml::value const & value ) const
				{
					if ( !value.is_string() )
						fail( key, "must be a string, but is a " + toml::to_string( value.type() ) );

					return value.as_string();
				};

				// Explicit, for the reason recorded at the top of this file: a
				// find_or<bool> would turn Enabled = "true" into a silent false.
				bool asBoolean( std::string const & key, toml::value const & value ) const
				{
					if ( !value.is_boolean() )
						fail( key, "must be true or false, but is a " + toml::to_string( value.type() ) );

					return value.as_boolean();
				};

				toml::value const * values;
				std::string name;
				std::string file;
		};

		toml::value parseFile( std::string const & fileName )
		{
			try
			{
				return toml::parse( fileName );
			}
			catch ( toml::file_io_error const & error )
			{
				throw ConfigError( fileName, "", std::string( "cannot be read: " ) + error.what() );
			}
			catch ( toml::syntax_error const & error )
			{
				throw ConfigError( fileName, "", std::string( "TOML syntax error:\n" ) + error.what() );
			}
		}

		toml::value parseString( std::string const & text, std::string const & source )
		{
			try
			{
				return toml::parse_str( text );
			}
			catch ( toml::syntax_error const & error )
			{
				throw ConfigError( source, "", std::string( "TOML syntax error:\n" ) + error.what() );
			}
		}

		/// Refuse `<Profile>Variable` and `<Profile>Fit`, the two keys that
		/// would select a profile out of a NetCDF file holding several.
		///
		/// RESERVED, AND REFUSED WITH THEIR OWN MESSAGE RATHER THAN AS UNKNOWN
		/// KEYS. A NetCDF file holding several profiles at once -- MaNTA writes
		/// one, as groups Var<i> carrying u and q -- is wanted and is not
		/// written. Naming the keys now costs nothing and buys two things: a
		/// reader who tries it is told it is not implemented rather than told
		/// the key does not exist, and adding it later is purely additive
		/// rather than a schema change. That is why they appear in the
		/// accepted-key lists: rejectUnknownKeys runs first, so a key has to be
		/// accepted before it can reach a message of its own.
		///
		/// When it is written, the rule is settled: a variable carrying VALUES
		/// BUT NO DERIVATIVE is refused unless the configuration opts in per
		/// profile, with e.g. TemperatureFit = "pchip". Profile's contract is
		/// that prime() is the exact derivative of operator(), and a fitted one
		/// is a modelling choice -- a monotone fit and a natural spline
		/// disagree about whether an edge pedestal overshoots into a negative
		/// density. That choice belongs to the person who knows what the file
		/// means, in the file that records the run.
		///
		/// A FREE FUNCTION RATHER THAN PART OF readEitherProfile, BECAUSE ONE
		/// PATH DOES NOT CALL THAT. The "mhd" source requires PPrimeFile and
		/// GGPrimeFile and offers no constant form, so it reads them directly
		/// and never reached the loop this replaces -- while still listing all
		/// four keys as accepted. The result was that GGPrimeVariable was a
		/// hard error under Type = "rotating" and silently inert under
		/// Type = "mhd": the same key name, two behaviours, decided by a
		/// neighbouring key. Accepted-and-ignored is the failure mode this file
		/// opens by warning about.
		///
		/// `constantAccepted` is what the advice at the end of the message
		/// turns on, since half the callers have no constant form to offer.
		void refuseReservedVariableKeys( Table const & table, std::string const & key,
		                                 bool constantAccepted )
		{
			std::string const fileKey = key + "File";

			for ( char const * reserved : { "Variable", "Fit" } )
			{
				if ( !table.has( key + reserved ) )
					continue;

				std::string const advice = constantAccepted
					? "give " + key + " as a constant or " + fileKey + " as a path to a text table"
					: "give " + fileKey + " as a path to a text table";

				table.fail( key + reserved, "is reserved for reading profiles out of a NetCDF file holding several, which is not implemented yet; " + advice );
			}
		}

		/// Read a profile given EITHER as a constant in `key` OR as a path in
		/// `key + "File"`. Exactly one, or -- when not required -- neither.
		///
		/// Two keys rather than one that dispatches on node type. TOML
		/// distinguishes 1 from 1.0 and toml11 does too, so a single key meaning
		/// "a number or a filename" would inherit exactly the trap recorded at
		/// the top of this file: the failure mode is a silent default rather
		/// than a refusal. Two keys make "which did you mean" a question the
		/// parser answers rather than one it guesses at.
		/**
		 * GGPrimeFile and SafetyFactorFile, which are alternatives.
		 *
		 * Prescribing g g' and asking for the g that delivers a target q are
		 * opposite statements about the same quantity, and BOTH SPELLINGS
		 * CONVERGE -- to different equilibria. So naming both is refused rather
		 * than resolved by precedence, which is the rule
		 * [ boundary.limiter ] SurfaceAttribute already follows against R / Z
		 * and for the same reason: a key order deciding which physics a run did
		 * is a silent wrong answer.
		 */
		void readToroidalFieldTarget( Table const &source,
		                              MHDParameters &parameters )
		{
			parameters.ggPrimeFile = source.getStringOr( "GGPrimeFile", "" );
			parameters.safetyFactorFile =
				source.getStringOr( "SafetyFactorFile", "" );

			bool const prescribed = !parameters.ggPrimeFile.empty();
			bool const driven = !parameters.safetyFactorFile.empty();

			if ( source.has( "ToroidalKnotCount" ) )
			{
				if ( !driven )
					source.fail( "ToroidalKnotCount", "is read only beside SafetyFactorFile, which carries g^2 "
					             "at knots; there are none to count" );
				parameters.toroidalKnotCount = source.getInteger( "ToroidalKnotCount" );
				if ( parameters.toroidalKnotCount < 6 )
					source.fail( "ToroidalKnotCount", "must be at least 6, the fewest knots g^2's spline is "
					             "carried at; leave it out to derive it from the mesh and the polynomial degree" );
			}

			if ( prescribed && driven )
				source.fail( "SafetyFactorFile",
					"cannot be given beside GGPrimeFile. GGPrimeFile PRESCRIBES "
					"the toroidal field and SafetyFactorFile asks for whichever "
					"field delivers a target q, so the two are alternatives "
					"rather than a pair -- and both converge, to different "
					"equilibria, so there is no safe precedence between them. "
					"Give one" );

			if ( !prescribed && !driven )
				source.fail( "GGPrimeFile",
					"must be given, or SafetyFactorFile in its place. The "
					"source needs g dg/dPsi either as input or as the output of "
					"an outer solve for it" );

			/*
			 * SafetyFactorDegree IS REFUSED BY NAME, on every mhd source. g^2 is
			 * carried at knots that follow the mesh (meq::toroidalKnotCount()),
			 * so that the delivered q converges to the request as the
			 * discretisation refines; a polynomial of fixed degree meets a target
			 * only to its fit's floor, whatever the mesh (MEASUREMENTS.md M-361),
			 * and nothing takes the key's place.
			 */
			if ( source.has( "SafetyFactorDegree" ) )
				source.fail( "SafetyFactorDegree",
					"is not a key: g^2 is carried at knots that follow the mesh, "
					"about two flux surfaces per element across the minor radius, "
					"so there is no degree to choose. Delete the key; the delivered "
					"q converges to SafetyFactorFile's as the mesh and the "
					"polynomial degree refine" );

			if ( !driven )
				return;

			// ROADMAP.md item 10 drives the loop through the bordered Newton,
			// whose unknowns are psi_ax and psi_bnd, and the target is a
			// function of NORMALISED flux. An un-normalised source has no Psi
			// to write a q table against.
			if ( !parameters.normalised )
				source.fail( "SafetyFactorFile",
					"requires Normalised = true. The target is q( Psi ) against "
					"the normalised flux, and without the normalisation there is "
					"no Psi for it to be a function of" );
		}

		/**
		 * THE SCALE PIN: EXACTLY ONE OF R0B0, ToroidalFlux AND PlasmaCurrent
		 * BESIDE SafetyFactorFile, AND NEITHER OF THE FIRST TWO WITHOUT IT.
		 *
		 * Equilibria sharing p( Psi_N ) and q( Psi_N ) form a one-parameter
		 * family -- q sets the pitch of the field lines and not the strength
		 * of the field -- so the q-driven problem is ILL-POSED with none of
		 * the three, and its answer is then whatever g^2's degree happens to
		 * select (MEASUREMENTS.md M-353). Two over-determine it, and which
		 * one would win is a precedence rule deciding the physics. So both are
		 * refused, naming the keys.
		 *
		 * Called after readPlasmaCurrent(), whose value it counts.
		 */
		void readScalePin( Table const &source, MHDParameters &parameters )
		{
			bool const driven = !parameters.safetyFactorFile.empty();
			bool const hasEdge = source.has( "R0B0" );
			bool const hasFlux = source.has( "ToroidalFlux" );
			bool const hasCurrent = source.has( "PlasmaCurrent" );

			if ( !driven )
			{
				if ( hasEdge )
					source.fail( "R0B0", "is read only beside SafetyFactorFile, where it selects which "
						"of the equilibria sharing p and q is solved. On a prescribed-field run it "
						"would make q reportable, which MEQ does not yet do (TODO, \"Report q( Psi ) "
						"in the flux-surface output\", part (b)); remove it" );
				if ( hasFlux )
					source.fail( "ToroidalFlux", "is read only beside SafetyFactorFile, where it "
						"selects which of the equilibria sharing p and q is solved. A prescribed-"
						"field run has no g to integrate -- its source carries g g' and not g -- so "
						"the flux cannot be held there. Remove it" );
				return;
			}

			std::vector<std::string> named;
			if ( hasEdge )
				named.push_back( "R0B0" );
			if ( hasFlux )
				named.push_back( "ToroidalFlux" );
			if ( hasCurrent )
				named.push_back( "PlasmaCurrent" );
			if ( named.empty() )
				source.fail( "SafetyFactorFile", "needs exactly one of R0B0, ToroidalFlux and "
					"PlasmaCurrent beside it, and none is given. Equilibria with the same p( Psi ) "
					"and q( Psi ) form a one-parameter family -- q sets the pitch of the field lines, "
					"not the field's strength -- so one more scalar has to select the member: R0B0, "
					"g = R B_phi on the boundary [T m]; ToroidalFlux, the toroidal flux inside the "
					"boundary [Wb]; or PlasmaCurrent, I_p [A]" );
			if ( named.size() > 1 )
			{
				std::string list;
				for ( std::size_t i = 0; i < named.size(); ++i )
					list += ( i == 0 ? "" : i + 1 == named.size() ? " and " : ", " ) + named[ i ];
				source.fail( named[ 1 ], "is given beside " + named[ 0 ] + ": a q-driven run takes "
					"exactly one of R0B0, ToroidalFlux and PlasmaCurrent, and " + list + " are "
					"given. Each one alone selects the equilibrium, so two over-determine it; keep "
					"one" );
			}

			if ( hasEdge )
			{
				parameters.edgeToroidalField = source.getFloat( "R0B0" );
				if ( !( parameters.edgeToroidalField > 0.0 )
				     || !std::isfinite( parameters.edgeToroidalField ) )
					source.fail( "R0B0", "must be positive and finite: it is g = R B_phi on the "
						"boundary in T m, and the source sees only g^2 -- reverse the field by "
						"negating the q table, which reverses q and not the equilibrium" );
				if ( source.has( "ToroidalFieldGuess" ) )
					source.fail( "ToroidalFieldGuess", "is not read beside R0B0: the loop opens at "
						"the constant g = R0B0, which is then a value rather than a guess. Remove it" );
				return;
			}

			if ( hasFlux )
			{
				parameters.toroidalFlux = source.getFloat( "ToroidalFlux" );
				if ( parameters.toroidalFlux == 0.0 || !std::isfinite( parameters.toroidalFlux ) )
					source.fail( "ToroidalFlux", "must be finite and non-zero: it is the toroidal "
						"flux inside the boundary in Wb, and zero is no plasma" );
			}

			parameters.toroidalFieldGuess =
				source.getFloatOr( "ToroidalFieldGuess", 0.0 );
			if ( !( parameters.toroidalFieldGuess > 0.0 )
			     || !std::isfinite( parameters.toroidalFieldGuess ) )
				source.fail( "ToroidalFieldGuess",
					"must be given and positive beside SafetyFactorFile with " + named[ 0 ] + ". It is "
					"g = R B_phi to open the loop at, as a constant, and a "
					"machine's vacuum R0 B0 is the number to use. There is no "
					"default: q determines g through the geometry, but only "
					"once there is a geometry" );
		}

		void readEitherProfile( Table const & table, std::string const & key,
		                        double & value, std::string & fileName, double & scale,
		                        bool & given, bool required )
		{
			std::string const fileKey = key + "File";
			std::string const scaleKey = key + "Scale";

			refuseReservedVariableKeys( table, key, true );

			bool const hasValue = table.has( key );
			bool const hasFile = table.has( fileKey );

			if ( hasValue && hasFile )
				table.fail( key, "and " + fileKey + " must not both be given: one is a constant profile and the other a tabulated one" );

			scale = table.getFloatOr( scaleKey, 1.0 );
			if ( !std::isfinite( scale ) )
				table.fail( scaleKey, "must be finite" );
			if ( !hasValue && !hasFile && table.has( scaleKey ) )
				table.fail( scaleKey, "means nothing without " + key + " or " + fileKey + " to scale" );

			if ( hasValue )
			{
				value = table.getFloat( key );
				given = true;
				return;
			}
			if ( hasFile )
			{
				fileName = table.getString( fileKey );
				if ( fileName.empty() )
					table.fail( fileKey, "must not be empty" );
				given = true;
				return;
			}

			given = false;
			if ( required )
				table.fail( key, "is required: give it as a constant, or give " + fileKey + " as a path to a table" );
		}

		/// [source] ProfileFile names one NetCDF holding several profiles, which
		/// the per-profile Variable keys would then select from. Reserved, for
		/// the reason recorded on refuseReservedVariableKeys.
		void refuseReservedProfileFile( Table const & source )
		{
			if ( source.has( "ProfileFile" ) )
				source.fail( "ProfileFile", "is reserved for a NetCDF file holding several profiles at once, which is not implemented yet; give each profile as a constant or name a text table with its own <Profile>File key" );
		}

		/// [solver] LinearMaxIterations and LinearTolerance describe an
		/// ITERATIVE inner solve, and MEQ's trace solve is DIRECT -- UMFPACK,
		/// PARDISO or cuDSS -- so neither has anything to control.
		///
		/// THEY USED TO BE PARSED AND VALIDATED AND READ BY NOTHING, which is
		/// worse than either accepting or rejecting them: a key that validates
		/// is a key its author believes is doing something. The only Krylov
		/// solver in the tree is the fallback for a build with no direct solver
		/// at all, and its three sites in GradShafranov.cpp set their own
		/// numbers -- which do not even agree with the defaults these keys had,
		/// 5000 against 1000 and 1e-14 against 1e-12, so passing them through
		/// would have quietly changed that path rather than configured it.
		///
		/// Refused rather than ignored, on the same principle as
		/// refuseReservedProfileFile below and the PsiAxis case after it. They
		/// become meaningful the day the trace solve stops being direct, which
		/// 3D or a parallel build would force; reintroducing a key then is
		/// cheap, and a dead key in the meantime is a standing invitation to
		/// believe it works.
		void refuseIterativeSolverKeys( Table const & solver )
		{
			for ( char const * key : { "LinearMaxIterations", "LinearTolerance" } )
				if ( solver.has( key ) )
					solver.fail( key, "configures an iterative linear solve, and MEQ solves the hybridized trace system with a DIRECT solver -- UMFPACK, PARDISO or cuDSS -- which has no iteration count and no tolerance to set. Remove the key" );
		}

		/// The psi_ax guess, which is required exactly when the profiles are in
		/// normalised flux and meaningless otherwise. Refusing it in the
		/// un-normalised case is deliberate: a file carrying a PsiAxis that
		/// nothing reads is a file whose author believed something false about
		/// what the run was doing.
		///
		/// **AND REFUSED BESIDE A MIRROR'S BOX**, where nothing can choose it.
		/// A mirror's inner label psi_inner is the flux at its limiting
		/// electrode, `[boundary.electrode] R, Z`, so the machine's geometry
		/// sets it, and the driver starts it at the starting state's flux there
		/// -- the vacuum's on a cold start. A free guess beside it only selects
		/// a branch: on the shipped mirror one from 0.2 reaches a second
		/// discrete root (M-277). The stored value is then 1, the normalisation
		/// every normalised source is constructed at, and the driver replaces
		/// it before the first residual.
		void readNormalisation( Table const & source, bool normalised, double & psiAxis )
		{
			if ( !normalised )
			{
				if ( source.has( "PsiAxis" ) )
					source.fail( "PsiAxis", "means nothing unless Normalised = true, when psi_ax becomes an unknown of the system; without it the profiles are functions of psi itself" );
				return;
			}

			if ( source.getStringOr( "SupportShape", "one-sided" ) == "box" )
			{
				if ( source.has( "PsiAxis" ) )
					source.fail( "PsiAxis", "is not chosen beside SupportShape = \"box\": a mirror's inner label psi_inner is the flux at its limiting electrode, [boundary.electrode] R, Z, and starts at the starting state's flux there -- the vacuum's on a cold start. Remove the key" );
				psiAxis = 1.0;
				return;
			}

			psiAxis = source.getFloat( "PsiAxis" );
			if ( !std::isfinite( psiAxis ) || psiAxis == 0.0 )
				source.fail( "PsiAxis", "must be finite and non-zero: Psi = psi/psi_ax is undefined at zero" );
		}

		/// The moving plasma support, which is normalised-only for the same
		/// reason PsiAxis is: the test is Psi > 0, and without a normalisation
		/// there is no Psi. Refused rather than ignored in the un-normalised
		/// case, on the same principle -- a file that asks for a moving plasma
		/// boundary and silently gets a fixed one is a file whose author
		/// believed something false about what the run was doing.
		void readPlasmaSupport( Table const & source, bool normalised, bool & confine )
		{
			if ( !normalised )
			{
				if ( source.has( "ConfineToPlasma" ) )
					source.fail( "ConfineToPlasma", "means nothing unless Normalised = true: the plasma is where the NORMALISED flux Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd ) is positive, and without a normalisation there is no Psi to test" );
				return;
			}

			confine = source.getBooleanOr( "ConfineToPlasma", false );
		}

		/*
		 * `[source] ExcludeAttributes` -- MESH ELEMENT ATTRIBUTES THAT CAN NEVER
		 * BE PLASMA, WHATEVER THE FLUX SAYS THERE.
		 *
		 * A statement about the DEVICE and not about the solution: the far side
		 * of a vessel wall, a port, a pocket the mesh carries for the coils'
		 * sake. `psi_bnd` already confines the plasma and the connectivity fill
		 * already separates the lobes of `{ Psi > 0 }`; what neither can do is
		 * know that a lobe is behind a wall. It earns its place where several
		 * O-points sit across a saddle and connectivity alone cannot say which
		 * of them is the plasma.
		 *
		 * AN ATTRIBUTE AND NOT A POLYGON, because the support is re-decided on
		 * every sweep and a geometric test would be a point-in-polygon per
		 * element per residual evaluation for an answer that cannot move.
		 *
		 * REFUSED WITHOUT A NORMALISATION for ConfineToPlasma's reason: there is
		 * no plasma support to exclude from.
		 */
		void readPlasmaExclusion( Table const & source, bool normalised,
		                          std::vector< int > & attributes )
		{
			if ( !normalised )
			{
				if ( source.has( "ExcludeAttributes" ) )
					source.fail( "ExcludeAttributes", "means nothing unless Normalised = true: it removes elements from the PLASMA SUPPORT, and a source that is not normalised has none -- F is whatever the profiles say everywhere" );
				return;
			}

			attributes = source.getIntegerArrayOr( "ExcludeAttributes" );
			for ( std::size_t i = 0; i < attributes.size(); ++i )
				if ( attributes[ i ] <= 0 )
					source.fail( "ExcludeAttributes[" + std::to_string( i ) + "]",
					             "must be a positive mesh element attribute" );
			for ( std::size_t i = 0; i < attributes.size(); ++i )
				for ( std::size_t j = i + 1; j < attributes.size(); ++j )
					if ( attributes[ i ] == attributes[ j ] )
						source.fail( "ExcludeAttributes", "names the same attribute twice" );
		}

		/// `[source] PlasmaCurrent`, in amperes.
		///
		/// REFUSED WITHOUT A NORMALISATION, for the reason ConfineToPlasma is:
		/// what this makes an unknown is the profile SCALE, and a scale is only
		/// meaningful against profiles read at a normalised flux. On a plain
		/// source the border would be solved and its answer would multiply
		/// nothing.
		void readPlasmaCurrent( Table const & source, bool normalised, double & current )
		{
			if ( !normalised )
			{
				if ( source.has( "PlasmaCurrent" ) )
					source.fail( "PlasmaCurrent", "means nothing unless Normalised = true: prescribing the current makes the profile SCALE an unknown of the bordered Newton, and without a normalisation there is no bordered Newton for it to join" );
				return;
			}

			current = source.getFloatOr( "PlasmaCurrent", 0.0 );

			// ZERO IS THE DEFAULT AND MEANS "DO NOT CONSTRAIN". An explicit zero
			// is refused rather than silently read as the default, because a
			// prescribed current of zero describes no plasma -- the scale would
			// be driven to make int F/R vanish, which it does at scale zero.
			if ( source.has( "PlasmaCurrent" ) && current == 0.0 )
				source.fail( "PlasmaCurrent", "is zero, which is not a plasma: the border would drive the profile scale to zero to satisfy it. Remove the key to leave the amplitude fixed" );
			if ( source.has( "PlasmaCurrent" ) && !std::isfinite( current ) )
				source.fail( "PlasmaCurrent", "must be finite" );
		}

		/*
		 * `[source.axis] R, Z` -- psi_ax AT A PRESCRIBED POINT. See
		 * AxisPointConfig.
		 *
		 * ONE HELPER FOR BOTH NORMALISED SOURCE TYPES, for the reason
		 * refuseReservedVariableKeys() is one: a key that one path reads and
		 * another lists without reading is accepted and ignored on the second.
		 *
		 * A SUB-TABLE, SO ITS KEYS ARE ITS OWN. TOML puts every key after
		 * `[source.axis]` into it until the next header, so a `[source]` key
		 * written below it by mistake lands here -- and rejectUnknownKeys() says
		 * so rather than letting it vanish.
		 */
		void readAxisPoint( Table const & source, std::string const & configFile,
		                    bool normalised, AxisPointConfig & point )
		{
			Table axis( source, "axis", configFile, false );
			axis.rejectUnknownKeys( { "R", "Z" } );
			if ( !axis.isPresent() )
				return;

			if ( !normalised )
				axis.fail( "R", "pins psi_ax at a point, and psi_ax is an unknown only when Normalised = true; without it the profiles are functions of psi itself and there is no psi_ax to pin" );

			// BOTH OR NEITHER, on [boundary.limiter]'s precedent: a point given
			// only its height sits on R = 0, where psi = 0 by construction.
			point.radius = axis.getFloat( "R" );
			point.z = axis.getFloat( "Z" );
			point.given = true;

			if ( !( point.radius > 0.0 ) || !std::isfinite( point.radius ) )
				axis.fail( "R", "the axis label must be at a finite R > 0: psi( 0, z ) = 0 exactly, so a label on the symmetry axis would pin psi_ax to zero whatever the plasma does" );
			if ( !std::isfinite( point.z ) )
				axis.fail( "Z", "must be finite" );
		}

		/// `[source.anisotropy] Type = "closure"`: see AnisotropyConfig. Read
		/// after the species, which it names.
		void readClosure( Table const & closure, SourceConfig & options )
		{
			closure.rejectUnknownKeys( { "Type", "Species", "PinnedSpecies", "Fraction", "PressureFile",
			                             "BracketFile", "ParallelPressureFile" } );
			auto const * rotating = std::get_if<RotatingParameters>( &options.parameters );
			if ( rotating == nullptr )
				closure.fail( "Type", "\"closure\" puts a kinetic code's pressures in one species' place, and only "
				              "[source] Type = \"rotating\" has species" );
			if ( options.labelExtension.smooth )
				closure.fail( "Type", "\"closure\" tables end on the labels, and [source.extension] continues the "
				              "profiles past them" );
			auto named = [ & ]( char const * key )
			{
				std::string const name = closure.getString( key );
				std::string known;
				for ( std::size_t s = 0; s < rotating->species.size(); ++s )
				{
					if ( rotating->species[ s ].name == name )
						return s;
					known += ( s == 0 ? "\"" : ", \"" ) + rotating->species[ s ].name + "\"";
				}
				closure.fail( key, "is \"" + name + "\", and the [[source.species]] are " + known );
			};
			auto file = [ & ]( char const * key, char const * what )
			{
				std::string const path = closure.getString( key );
				if ( path.empty() )
					closure.fail( key, std::string( "must not be empty: it is a table in ( Psi, |z| ) of " ) + what );
				return path;
			};
			AnisotropyConfig & out = options.anisotropy;
			out.given = true;
			out.type = AnisotropyType::Closure;
			out.species = named( "Species" );
			out.pinnedSpecies = named( "PinnedSpecies" );
			out.fraction = closure.getFloatOr( "Fraction", out.fraction );
			if ( !( out.fraction >= 0.0 && out.fraction <= 1.0 ) )
				closure.fail( "Fraction", "is the share of the species the tables' pressures are, between 0 and 1" );
			out.pressureFile = file( "PressureFile", "mu0 ( p_par - p_perp ), T^2" );
			out.bracketFile = file( "BracketFile", "dp_par/dPsi at fixed ( E, mu ), Pa per unit Psi" );
			if ( closure.has( "ParallelPressureFile" ) )
				out.parallelPressureFile = file( "ParallelPressureFile", "p_par, Pa" );
		}

		/*
		 * `[source.anisotropy]` -- A PRESSURE ANISOTROPY. See
		 * AnisotropyConfig.
		 *
		 * ONE READER FOR EVERY SOURCE TYPE, each of which lists the table as
		 * accepted, so that it is refused with its reason wherever it cannot
		 * be posed rather than parsed on one path and ignored on another
		 * (CLAUDE_DRIVER.md, *A reserved key is only reserved on the paths
		 * that call the refusal*). Read after the support shape.
		 *
		 * A BOX MIRROR'S ONLY. Delta reads the labels (Argument::NormalisedFlux),
		 * which only a normalised source has, and the anisotropic operator is
		 * measured on the mirror (AN-3 to AN-5): a tokamak is not on
		 * ANISOTROPY-PLAN.md's path. Beside the box, PlasmaCurrent -- refused
		 * by the solver beside any anisotropy, its constraint integrating F/R,
		 * which is not the toroidal current under Delta -- is already refused.
		 */
		void readAnisotropy( Table const & source, std::string const & configFile,
		                     SourceConfig & options )
		{
			Table anisotropy( source, "anisotropy", configFile, false );
			if ( !anisotropy.isPresent() )
				return;

			if ( !options.isNormalised() || !options.supportIsBox() )
				source.fail( "anisotropy", "is a mirror's: Delta( Psi, z ) reads MEQ's normalised flux "
				             "between a box's two labels, and the anisotropic operator is measured on the "
				             "mirror (ANISOTROPY-PLAN.md AN-3 to AN-5). It needs Type = \"rotating\" or "
				             "\"mhd\" with Normalised = true and SupportShape = \"box\"" );

			AnisotropyConfig & out = options.anisotropy;
			std::string const type = anisotropy.getString( "Type" );
			if ( type == "closure" )
			{
				readClosure( anisotropy, options );
				return;
			}
			if ( type != "prescribed" )
				anisotropy.fail( "Type", "must be \"prescribed\", Delta( Psi, z ) = Amplitude f( Psi ) "
				                 "h( z ) from FluxShapeFile and AxialShapeFile, or \"closure\", one species' "
				                 "pressures from a kinetic code's tables, but is \"" + type + "\"" );
			anisotropy.rejectUnknownKeys( { "Type", "Amplitude", "FluxShapeFile", "AxialShapeFile",
			                                "DpParDpsin", "FastFraction" } );

			// geq's [physics.anisotropy] dp_par_dpsin and fast_fraction: a fast
			// population's own source term and its share of the bulk density,
			// given together. A prescribed Delta is the operator's alone.
			for ( char const * key : { "DpParDpsin", "FastFraction" } )
			{
				if ( !anisotropy.has( key ) )
					continue;
				double const value = anisotropy.getFloat( key );
				if ( value != 0.0 )
					anisotropy.fail( key, std::string( "is geq's " )
					                 + ( std::string( key ) == "DpParDpsin" ? "dp_par_dpsin, a fast species' parallel "
					                                                          "pressure gradient in the source"
					                                                        : "fast_fraction, the fast share of a bulk "
					                                                          "species' density" )
					                 + ", and a prescribed Delta is the operator's alone, with no source term beside it. Only zero "
					                 "is accepted; a species with its own source term is Type = \"closure\"" );
			}

			out.given = true;
			out.amplitude = anisotropy.getFloatOr( "Amplitude", out.amplitude );
			if ( !std::isfinite( out.amplitude ) )
				anisotropy.fail( "Amplitude", "must be finite" );
			out.fluxShapeFile = anisotropy.getString( "FluxShapeFile" );
			if ( out.fluxShapeFile.empty() )
				anisotropy.fail( "FluxShapeFile", "must not be empty: it is f( Psi ), a table of Psi, f "
				                 "and df/dPsi" );
			out.axialShapeFile = anisotropy.getString( "AxialShapeFile" );
			if ( out.axialShapeFile.empty() )
				anisotropy.fail( "AxialShapeFile", "must not be empty: it is h( z ), a table of z, h and "
				                 "dh/dz" );
		}

		/*
		 * `[source.extension]` -- SMOOTH-LABEL-EXTENSION-PLAN.md, SL-0: a box
		 * mirror's profiles continued past its labels. Off unless Type =
		 * "smooth"; a box's only. The fixed rule is required where
		 * [discretisation] is read.
		 */
		void readLabelExtension( Table const & source, std::string const & configFile, SourceConfig & options )
		{
			Table extension( source, "extension", configFile, false );
			extension.rejectUnknownKeys( { "Type", "ZeroOrder", "LabelOrder", "Blend", "Width",
			                               "InnerWidthFraction", "QuadratureExtraOrder", "MinimumWidth",
			                               "TemperatureFloor", "JumpThreshold" } );
			if ( !extension.isPresent() )
				return;
			std::string const type = extension.getStringOr( "Type", "none" );
			if ( type == "none" )
				return;
			if ( type != "smooth" )
				extension.fail( "Type", "must be \"none\" or \"smooth\", but is \"" + type + "\"" );
			if ( !options.supportIsBox() )
				source.fail( "extension", "continues a mirror's profiles past its two labels, and needs "
				             "SupportShape = \"box\"" );
			LabelExtensionConfig & out = options.labelExtension;
			out.smooth = true;
			out.zeroOrder = static_cast< int >( extension.getIntegerOr( "ZeroOrder", out.zeroOrder ) );
			if ( out.zeroOrder < 2 || out.zeroOrder > 5 )
				extension.fail( "ZeroOrder", "is the order m at which C vanishes at its zero, 2 to 5" );
			out.labelOrder = static_cast< int >( extension.getIntegerOr( "LabelOrder", out.labelOrder ) );
			if ( out.labelOrder < 1 || out.labelOrder > 3 )
				extension.fail( "LabelOrder", "is the Taylor continuation's order at a label, 1 to 3" );
			out.blend = extension.getFloatOr( "Blend", out.blend );
			if ( !( out.blend > 0.0 && out.blend <= 1.0 ) )
				extension.fail( "Blend", "must be in ( 0, 1 ]: the fraction of the label's height C rounds off" );
			out.width = extension.getFloatOr( "Width", out.width );
			if ( !( out.width > 0.0 ) || !std::isfinite( out.width ) )
				extension.fail( "Width", "must be positive and finite: the backstop's width in Psi at the outer "
				                "label" );
			out.innerWidthFraction = extension.getFloatOr( "InnerWidthFraction", out.innerWidthFraction );
			if ( !( out.innerWidthFraction > 0.0 && out.innerWidthFraction < 1.0 ) )
				extension.fail( "InnerWidthFraction", "must be in ( 0, 1 ): the fraction of the vacuum's room "
				                "between the inner label and the axis the backstop takes there" );
			out.quadratureExtraOrder = static_cast< int >(
				extension.getIntegerOr( "QuadratureExtraOrder", out.quadratureExtraOrder ) );
			if ( out.quadratureExtraOrder < 0 )
				extension.fail( "QuadratureExtraOrder", "is the fixed source rule's order above 2k where the "
				                "extension acts, and cannot be negative" );
			if ( extension.has( "MinimumWidth" ) )
			{
				out.minimumWidth = extension.getFloat( "MinimumWidth" );
				if ( !( *out.minimumWidth > 0.0 ) || !std::isfinite( *out.minimumWidth ) )
					extension.fail( "MinimumWidth", "must be positive and finite: the narrowest ramp, in Psi, a "
					                "density falling past a label is given" );
				if ( out.labelOrder != 1 )
					extension.fail( "MinimumWidth", "is built at LabelOrder 1: its relaxing slope meets the "
					                "table's value and slope at the label, and at a higher order its switch "
					                "on would not be continuous in the table" );
			}
			out.temperatureFloor = extension.getFloatOr( "TemperatureFloor", out.temperatureFloor );
			if ( !( out.temperatureFloor > 0.0 && out.temperatureFloor < 1.0 ) )
				extension.fail( "TemperatureFloor", "must be in ( 0, 1 ): a temperature falls to this fraction "
				                "of its label value" );
			if ( extension.has( "JumpThreshold" ) )
			{
				out.jumpThreshold = extension.getFloat( "JumpThreshold" );
				if ( !( *out.jumpThreshold > 0.0 && *out.jumpThreshold < 1.0 ) )
					extension.fail( "JumpThreshold", "must be in ( 0, 1 ): F at a label, relative to its peak, "
					                "above which the extension acts there" );
			}
		}

		/*
		 * THE BAND-EDGE EXTENSION'S KEYS ARE REFUSED BY NAME, on every rotating
		 * source: a mirror's band is the whole plasma, psi_N in [ 0, 1 ] from
		 * the electrode's label to the limiter's, so a band table reaches the
		 * labels itself and nothing is extended to them (MIRROR-BAND-PLAN.md
		 * MB-0). Then MidplaneGaugeKnots, a box's only, read after
		 * readSupportShape(): beside anything but a box it would be accepted
		 * and read by nothing.
		 */
		void readBandKeys( Table const & source, SourceConfig & options )
		{
			for ( char const * key : { "BandEdgeOrder", "BandEdgeSmoothness", "BandEdgeIntervals", "BandEdgeKnee",
			                           "BandEdgeWarningRatio", "BandEdgeIonTemperatureOrder",
			                           "BandEdgeElectronTemperatureOrder", "BandEdgeOmegaOrder" } )
				if ( source.has( key ) )
					source.fail( key, "is not a key: a mirror's band is the whole plasma, psi_N in [ 0, 1 ] from "
					             "the electrode's label to the limiter's, so a band table reaches the labels and "
					             "nothing is extended to them. Delete the key" );
			if ( !options.supportIsBox() )
			{
				if ( source.has( "MidplaneGaugeKnots" ) )
					source.fail( "MidplaneGaugeKnots", "sets a mirror's midplane gauge, and only a "
					             "SupportShape = \"box\" plasma has one" );
				return;
			}
			options.midplaneGaugeKnots = source.getIntegerOr( "MidplaneGaugeKnots", options.midplaneGaugeKnots );
			if ( options.midplaneGaugeKnots != 0 && options.midplaneGaugeKnots < 4 )
				source.fail( "MidplaneGaugeKnots", "must be 0, which takes the default of 32, or at least 4: "
				             "the knots of the midplane crossing the Newton carries as unknowns, which the "
				             "not-a-knot interpolant needs four of" );
		}

		/*
		 * `[source] SupportShape` and `AxialEdge` -- THE SHAPE OF THE PLASMA
		 * SUPPORT. See SourceConfig::supportShape.
		 *
		 * Every refusal here is a combination that would otherwise be accepted
		 * and ignored, or that poses a problem nothing has measured, and each
		 * is asserted on both source types that can carry the keys.
		 */
		void readSupportShape( Table const & source, bool normalised, bool confine,
		                       bool qDriven, double plasmaCurrent,
		                       SourceConfig & options )
		{
			bool const shapeGiven = source.has( "SupportShape" );
			bool const edgeGiven = source.has( "AxialEdge" );

			if ( !normalised )
			{
				if ( shapeGiven )
					source.fail( "SupportShape", "shapes the PLASMA SUPPORT, which is decided on the normalised flux Psi; without Normalised = true there is no Psi and no support" );
				if ( edgeGiven )
					source.fail( "AxialEdge", "is the axial end of a SupportShape = \"box\" support, and a source that is not Normalised has no support at all" );
				if ( source.has( "ThroatWarningRatio" ) )
					source.fail( "ThroatWarningRatio", "judges the source on a box's throat, and a source that is not Normalised has no support at all" );
				return;
			}

			std::string const shape = source.getStringOr( "SupportShape", "one-sided" );
			if ( shape == "one-sided" )
				options.supportShape = PlasmaSupportShapeType::OneSided;
			else if ( shape == "box" )
				options.supportShape = PlasmaSupportShapeType::Box;
			else
				source.fail( "SupportShape", "must be \"one-sided\" or \"box\", but is \"" + shape + "\"" );

			if ( !options.supportIsBox() )
			{
				// ACCEPTED AND IGNORED IS THE OUTCOME THIS FILE REFUSES: a
				// one-sided support has no axial end, so an edge beside it is a
				// number nothing reads.
				if ( edgeGiven )
					source.fail( "AxialEdge", "is the axial end of a box support and means nothing without SupportShape = \"box\"; the one-sided support is Psi > 0 alone" );
				if ( source.has( "ThroatWarningRatio" ) )
					source.fail( "ThroatWarningRatio", "judges the source on a box's throat, |z| = AxialEdge, and means nothing without SupportShape = \"box\"" );
				return;
			}

			// A SHAPE OF THE CONFINEMENT, so it does not switch confinement on
			// by implication: every consumer of confinesToPlasma() reads one
			// flag, and a support with a shape but no switch is a contradiction
			// to refuse rather than a default to guess.
			if ( !confine )
				source.fail( "SupportShape", "\"box\" is a shape of the plasma support, and the support is off: set ConfineToPlasma = true as well" );

			if ( !edgeGiven )
				source.fail( "AxialEdge", "is required with SupportShape = \"box\": the box stops the plasma at the throat, |z| <= AxialEdge, and a mirror support without it is the flux-only mask M-168 measured putting the end-plane current five orders above the midplane's" );
			options.axialEdge = source.getFloat( "AxialEdge" );
			if ( !( options.axialEdge > 0.0 ) || !std::isfinite( options.axialEdge ) )
				source.fail( "AxialEdge", "must be finite and positive: it is the throat, in metres from z = 0" );
			// The threshold of the throat's source ratio, mu0 a |j_phi|/B on
			// its faces (EDGE-NEWTON-PLAN.md section 1.9): a parameter, absent
			// for the solver's default.
			if ( source.has( "ThroatWarningRatio" ) )
			{
				options.throatWarningRatio = source.getFloat( "ThroatWarningRatio" );
				if ( !( *options.throatWarningRatio > 0.0 ) || !std::isfinite( *options.throatWarningRatio ) )
					source.fail( "ThroatWarningRatio", "must be finite and positive: it is the ratio mu0 a |j_phi|/B on the throat's faces above which the run warns" );
			}

			// THE BOX'S UPPER BOUND, Psi <= 1, IS A RING CUT OFF A TOKAMAK'S
			// CORE: psi_h overshoots a located psi_ax by a discretisation error.
			// So the box is posed only with the inner label at a point, and
			// that point is the limiting electrode's, [boundary.electrode],
			// which the [boundary] parse requires. [source.axis] pins a
			// TOKAMAK's axis where it is known; beside a box it would be the
			// same row under a name that says something else.
			if ( options.axisPoint.given )
				source.fail( "axis", "pins a tokamak's magnetic axis at a point. A SupportShape = \"box\" mirror has no axis: its inner label psi_inner is the flux at the limiting electrode, so give it as [boundary.electrode] R and Z" );

			// INERT UNDER THE BOX, SO REFUSED. Exclusion acts through the
			// element mask the connectivity fill builds, and the fill is off
			// under the box by a stated branch -- so the attributes would be
			// read and would remove nothing.
			if ( !options.excludeAttributes.empty() )
				source.fail( "ExcludeAttributes", "acts through the connectivity fill's element mask, and SupportShape = \"box\" switches the fill off: the box is pointwise. Remove one of the two" );

			// The q-driven loop extracts flux surfaces about an O-point every
			// map evaluation, and a mirror has none.
			if ( qDriven )
				source.fail( "SafetyFactorFile", "drives g g' through q on closed flux surfaces about a magnetic axis, and a SupportShape = \"box\" plasma has neither" );

			// NOT MEASURED ON THE BOX, AND THE CURRENT BORDER'S ROW IS
			// ASSEMBLED ON THE CONNECTIVITY FILL'S SUPPORT, which the box
			// switches off. Refused until a measured case lifts it.
			if ( plasmaCurrent != 0.0 )
				source.fail( "PlasmaCurrent", "is not measured beside SupportShape = \"box\": the current border has not been solved on a mirror. Remove it, and the profiles' own amplitude sets the current" );
		}

		SourceType toSourceType( Table const & source, std::string const & spelling )
		{
			static std::map< std::string, SourceType > const types =
			{
				{ "soloviev",     SourceType::Soloviev },
				{ "mhd",          SourceType::MHD },
				{ "manufactured", SourceType::Manufactured },
				{ "rotating",     SourceType::Rotating }
			};

			auto found = types.find( spelling );
			if ( found == types.end() )
				source.fail( "Type", "'" + spelling + "' is not a known source; accepted values are: \"soloviev\", \"mhd\", \"manufactured\", \"rotating\"" );

			return found->second;
		}

		ShapeType toShapeType( Table const & shape, std::string const & spelling )
		{
			if ( spelling == "none" )
				return ShapeType::None;
			if ( spelling == "miller" )
				return ShapeType::Miller;
			if ( spelling == "mxh" )
				return ShapeType::Mxh;

			shape.fail( "Type", "'" + spelling + "' is not a known boundary shape; accepted values are: \"none\", \"miller\", \"mxh\"" );
		}

		BoundaryDataType toBoundaryDataType( Table const & boundary, std::string const & spelling )
		{
			static std::map< std::string, BoundaryDataType > const types =
			{
				{ "zero",  BoundaryDataType::Zero },
				{ "exact", BoundaryDataType::Exact }
			};

			auto found = types.find( spelling );
			if ( found == types.end() )
				boundary.fail( "Type", "'" + spelling + "' is not a known boundary condition; accepted values are: \"zero\", \"exact\"" );

			return found->second;
		}

	}

	ConfigError::ConfigError( std::string const & file, std::string const & key, std::string const & message )
		: std::runtime_error( formatMessage( file, key, message ) ), fileName( file ), keyName( key )
	{
	}

	SolovievParameters const & SourceConfig::getSoloviev() const
	{
		if ( type != SourceType::Soloviev )
			throw ConfigError( "", "source.Type", "the configured source is not a Solov'ev source" );
		return std::get< SolovievParameters >( parameters );
	}

	MHDParameters const & SourceConfig::getMHD() const
	{
		if ( type != SourceType::MHD )
			throw ConfigError( "", "source.Type", "the configured source is not an MHD source" );
		return std::get< MHDParameters >( parameters );
	}

	ManufacturedParameters const & SourceConfig::getManufactured() const
	{
		if ( type != SourceType::Manufactured )
			throw ConfigError( "", "source.Type", "the configured source is not a manufactured source" );
		return std::get< ManufacturedParameters >( parameters );
	}

	RotatingParameters const & SourceConfig::getRotating() const
	{
		if ( type != SourceType::Rotating )
			throw ConfigError( "", "source.Type", "the configured source is not a rotating source" );
		return std::get< RotatingParameters >( parameters );
	}

	bool SourceConfig::isNormalised() const
	{
		switch ( type )
		{
			case SourceType::MHD:
				return std::get< MHDParameters >( parameters ).normalised;
			case SourceType::Rotating:
				return std::get< RotatingParameters >( parameters ).normalised;
			case SourceType::Soloviev:
			case SourceType::Manufactured:
				return false;
		}

		return false;
	}

	double SourceConfig::plasmaCurrent() const
	{
		switch ( type )
		{
			case SourceType::MHD:
				return std::get< MHDParameters >( parameters ).plasmaCurrent;
			case SourceType::Rotating:
				return std::get< RotatingParameters >( parameters ).plasmaCurrent;
			case SourceType::Soloviev:
			case SourceType::Manufactured:
				return 0.0;
		}

		return 0.0;
	}

	bool SourceConfig::confinesToPlasma() const
	{
		switch ( type )
		{
			case SourceType::MHD:
				return std::get< MHDParameters >( parameters ).confineToPlasma;
			case SourceType::Rotating:
				return std::get< RotatingParameters >( parameters ).confineToPlasma;
			case SourceType::Soloviev:
			case SourceType::Manufactured:
				return false;
		}

		return false;
	}

	double SourceConfig::permeability() const
	{
		switch ( type )
		{
			case SourceType::MHD:
				return std::get< MHDParameters >( parameters ).mu0;
			case SourceType::Rotating:
				return std::get< RotatingParameters >( parameters ).mu0;
			case SourceType::Soloviev:
			case SourceType::Manufactured:
				break;
		}

		return 4.0e-7*3.14159265358979323846;
	}

	double SourceConfig::psiAxisGuess() const
	{
		switch ( type )
		{
			case SourceType::MHD:
				return std::get< MHDParameters >( parameters ).psiAxis;
			case SourceType::Rotating:
				return std::get< RotatingParameters >( parameters ).psiAxis;
			case SourceType::Soloviev:
			case SourceType::Manufactured:
				return 0.0;
		}

		return 0.0;
	}

	std::string OutputConfig::getMeshFile() const
	{
		return directory.empty() ? prefix + ".mesh" : directory + "/" + prefix + ".mesh";
	}

	std::string OutputConfig::getPsiFile() const
	{
		return directory.empty() ? prefix + "_psi.gf" : directory + "/" + prefix + "_psi.gf";
	}

	std::string OutputConfig::getGradPsiFile() const
	{
		return directory.empty() ? prefix + "_grad_psi.gf" : directory + "/" + prefix + "_grad_psi.gf";
	}

	std::string OutputConfig::getPsiStarFile() const
	{
		return directory.empty() ? prefix + "_psistar.gf" : directory + "/" + prefix + "_psistar.gf";
	}

	std::string OutputConfig::getFluxSurfaceFile() const
	{
		return directory.empty() ? prefix + "_surfaces.nc" : directory + "/" + prefix + "_surfaces.nc";
	}

	Configuration::Configuration( std::string const & fileName )
		: Configuration( parseFile( fileName ), fileName )
	{
		resolveInputPaths( std::filesystem::path( fileName ).parent_path().string() );
	}

	void Configuration::resolveInputPaths( std::string const & directory )
	{
		if ( directory.empty() )
			return;

		auto resolve = [ &directory ]( std::string & path )
		{
			if ( path.empty() || std::filesystem::path( path ).is_absolute() )
				return;
			path = ( std::filesystem::path( directory ) / path ).lexically_normal().string();
		};

		// A generated mesh is the run's product, not the file's input.
		if ( !meshOptions.generate.given )
			resolve( meshOptions.file );

		if ( auto * mhd = std::get_if<MHDParameters>( &sourceOptions.parameters ) )
		{
			resolve( mhd->pPrimeFile );
			resolve( mhd->ggPrimeFile );
			resolve( mhd->safetyFactorFile );
		}
		if ( auto * rotating = std::get_if<RotatingParameters>( &sourceOptions.parameters ) )
		{
			resolve( rotating->omegaFile );
			resolve( rotating->ggPrimeFile );
			for ( SpeciesParameters & one : rotating->species )
			{
				resolve( one.temperatureFile );
				resolve( one.densityFile );
			}
		}

		resolve( sourceOptions.anisotropy.fluxShapeFile );
		resolve( sourceOptions.anisotropy.axialShapeFile );
		resolve( sourceOptions.anisotropy.pressureFile );
		resolve( sourceOptions.anisotropy.bracketFile );
		resolve( sourceOptions.anisotropy.parallelPressureFile );

		resolve( initialGuessOptions.file );
		resolve( initialGuessOptions.meshFile );
	}

	Configuration::Configuration( toml::value const & document, std::string const & source )
		: sourceName( source )
	{
		parse( document );
	}

	void Configuration::setInnerExtensionRoom( double room )
	{
		if ( !( room > 0.0 ) || !std::isfinite( room ) )
			throw std::invalid_argument( "[source.extension]: the vacuum leaves no room between the inner label and "
			                             "the axis (Psi_ax - 1 = " + std::to_string( room ) + "): the electrode's "
			                             "point is not inside the vacuum's flux from the limiter's to the axis" );
		sourceOptions.labelExtension.innerWidth = sourceOptions.labelExtension.innerWidthFraction*room;
	}

	Configuration Configuration::fromString( std::string const & text, std::string const & source )
	{
		return Configuration( parseString( text, source ), source );
	}

	Configuration Configuration::fromString( std::string const & text, std::string const & source,
	                                         std::string const & directory )
	{
		Configuration parsed( parseString( text, source ), source );
		parsed.resolveInputPaths( directory );
		return parsed;
	}

	toml::value Configuration::documentFromFile( std::string const & fileName )
	{
		return parseFile( fileName );
	}

	toml::value Configuration::documentFromString( std::string const & text,
	                                               std::string const & source )
	{
		return parseString( text, source );
	}

	Configuration Configuration::fromDocument( toml::value const & document,
	                                           std::string const & source,
	                                           std::string const & directory )
	{
		Configuration parsed( document, source );
		parsed.resolveInputPaths( directory );
		return parsed;
	}

	void Configuration::parse( toml::value const & document )
	{
		if ( !document.is_table() )
			throw ConfigError( sourceName, "", "the configuration must be a table of tables" );

		// Catch a misspelt or misplaced table before anything reports a key
		// missing from a table that is not the one the author meant to write.
		{
			std::initializer_list< char const * > const tables = { "mesh", "discretisation", "source", "boundary", "solver", "output", "initialguess", "adaptivity", "accuracy", "coils", "circuits", "conductors", "inverse" };
			for ( auto const & entry : document.as_table() )
			{
				auto matches = [ &entry ]( char const * candidate ) { return entry.first == candidate; };
				if ( std::any_of( tables.begin(), tables.end(), matches ) )
					continue;

				std::string message = "is not part of the MEQ schema";
				std::string const suggestion = nearestKey( entry.first, tables );
				if ( !suggestion.empty() )
					message += "; did you mean [" + suggestion + "]?";
				message += " the configuration consists of the tables [" + listOf( tables ) + "]";

				throw ConfigError( sourceName, entry.first, message );
			}
		}

		// [[coils]]
		//
		// An ARRAY OF TABLES, MEQ's second after [[source.species]], and read
		// the same way: getTableArrayOr() names its elements "coils[i]" so a
		// fault in the third one says so rather than reporting a key missing
		// from a table the author never wrote.
		//
		// EMPTY IS LEGAL AND IS THE COMMON CASE. Every fixed-boundary
		// configuration in examples/ has no coils, so absence is not an error;
		// what is an error is a coil that cannot be built.
		{
			Table const rootTable = Table::root( document, sourceName );
			std::vector< Table > const blocks = rootTable.getTableArrayOr( "coils" );
			std::vector< bool > namesCurrent;
			for ( std::size_t i = 0; i < blocks.size(); ++i )
			{
				Table const & one = blocks[ i ];
				one.rejectUnknownKeys( { "Name", "CentreR", "CentreZ", "HalfWidth",
				                         "HalfHeight", "Current", "CurrentDensity",
				                         "FilamentsR", "FilamentsZ", "Free" } );

				CoilParameters coil;
				coil.name = one.getStringOr( "Name", "coil" + std::to_string( i ) );
				coil.centreR = one.getFloat( "CentreR" );
				coil.centreZ = one.getFloat( "CentreZ" );
				coil.halfWidth = one.getFloat( "HalfWidth" );
				coil.halfHeight = one.getFloat( "HalfHeight" );

				if ( !( coil.halfWidth > 0.0 ) )
					one.fail( "HalfWidth", "must be strictly positive: a coil of zero width has no cross-section to carry a current density over" );
				if ( !( coil.halfHeight > 0.0 ) )
					one.fail( "HalfHeight", "must be strictly positive: a coil of zero height has no cross-section to carry a current density over" );

				// THE SAME REFUSAL meq::Coil AND meq::BoundaryShape MAKE, and
				// for the same reason: the Grad-Shafranov operator carries a
				// 1/R that is not integrable through R = 0, so a conductor
				// reaching the axis is not a modelling choice this code can
				// honour. Caught here as well as there so that the diagnostic
				// names the coil and the key rather than arriving from a
				// constructor three layers down.
				if ( !( coil.centreR - coil.halfWidth > 0.0 ) )
					one.fail( "CentreR", "the coil reaches or crosses the axis: CentreR - HalfWidth = "
					          + std::to_string( coil.centreR - coil.halfWidth )
					          + " and must be strictly positive, because the operator's 1/R is not integrable through R = 0" );

				bool const hasCurrent = one.has( "Current" );
				bool const hasDensity = one.has( "CurrentDensity" );

				// EXACTLY ONE. Both is refused rather than resolved by
				// precedence -- an author who writes both has two numbers in
				// mind, and silently honouring one is how a coil set ends up
				// carrying a current nobody chose.
				if ( hasCurrent && hasDensity )
					one.fail( "Current", "names both Current and CurrentDensity; give exactly one. They are related by the area 4 * HalfWidth * HalfHeight = "
					          + std::to_string( 4.0*coil.halfWidth*coil.halfHeight )
					          + " m^2, so writing both says the same thing twice or contradicts itself, and this cannot tell which" );
				// NEITHER IS REFUSED BELOW, once [[circuits]] is read: a coil
				// wired into a circuit takes its current from the circuit and
				// must name none, so whether "no current" is an error depends
				// on a table this loop has not reached.
				namesCurrent.push_back( hasCurrent || hasDensity );

				double const area = 4.0*coil.halfWidth*coil.halfHeight;
				if ( hasDensity )
				{
					coil.densityGiven = true;
					coil.current = one.getFloat( "CurrentDensity" )*area;
				}
				else if ( hasCurrent )
				{
					coil.current = one.getFloat( "Current" );
				}

				// AN UNKNOWN, NOT DATA: `Current` is where the inverse solve
				// starts, which is why it is still required beside it.
				coil.free = one.getBooleanOr( "Free", false );

				/*
				 * THIS BLOCK'S OWN FILAMENT STACK, overriding [conductors]
				 * FilamentSize.
				 *
				 * BOTH OR NEITHER. An author who names one has a number in
				 * mind for that direction and none for the other, and taking
				 * the missing one from the size would leave a block's stack
				 * half explicit and half derived with nothing saying which.
				 * Refused rather than filled in, exactly as Current beside
				 * CurrentDensity is -- and 1 is a legal count, so the
				 * instruction the message gives is always writable.
				 *
				 * WHETHER THE MODEL CAN HONOUR THEM IS NOT ASKED HERE, because
				 * [conductors] has not been read yet: that refusal is below,
				 * where both halves are in hand.
				 */
				bool const hasFilamentsR = one.has( "FilamentsR" );
				bool const hasFilamentsZ = one.has( "FilamentsZ" );
				if ( hasFilamentsR != hasFilamentsZ )
					one.fail( hasFilamentsR ? "FilamentsR" : "FilamentsZ",
					          "names one of FilamentsR and FilamentsZ and not the other; give both. They are a stack in two directions and there is no default for the one left out -- taking it from [conductors] FilamentSize would make this block's stack half explicit and half derived, with the file saying neither. 1 is a legal count and is the single filament in that direction" );

				if ( hasFilamentsR )
				{
					coil.filamentsR = one.getInteger( "FilamentsR" );
					coil.filamentsZ = one.getInteger( "FilamentsZ" );

					if ( coil.filamentsR < 1 || coil.filamentsZ < 1 )
						one.fail( coil.filamentsR < 1 ? "FilamentsR" : "FilamentsZ",
						          "must be at least 1; 1 x 1 is the single filament at the rectangle's centre, which is what a block without these keys gets, and there is no reading of a count of zero that is a conductor" );

					// The library's own cap, caught here so the diagnostic
					// names the block and the keys rather than arriving from
					// meq::filamentStack three layers down.
					long long const total = static_cast<long long>( coil.filamentsR )
					                        *static_cast<long long>( coil.filamentsZ );
					if ( total > maximumFilamentsPerCoil )
						one.fail( "FilamentsR", "FilamentsR x FilamentsZ = "
						          + std::to_string( total ) + " filaments for one rectangle, against a limit of "
						          + std::to_string( maximumFilamentsPerCoil )
						          + ". A stack this fine is a cell size given in the wrong units far more often than a modelling choice; if it is the choice, Model = \"subtracted\" integrates the same rectangle exactly at a fixed cost" );
				}

				coilOptions.coils.push_back( coil );
			}

			/*
			 * [[circuits]] -- CONDUCTORS ON ONE SUPPLY.
			 * INVERSE-AND-RECONSTRUCTION-PLAN.md section 7.2, and see
			 * CircuitParameters for why a flat coil list is not enough.
			 *
			 * Every member is a [[coils]] block BY NAME, so a member must exist
			 * and be the only block of that name; it belongs to one circuit;
			 * and it names no current or Free of its own, since the circuit's
			 * current is the one number and the circuit's Free the one
			 * unknown. Each of those is refused rather than resolved by
			 * precedence, for the reason Current beside CurrentDensity is.
			 *
			 * THE MULTIPLIER IS REQUIRED. It is signed -- an anti-series pair
			 * is a -1 -- and a default of 1 would wire a pair in series that
			 * the author meant the other way, silently and with a plausible
			 * equilibrium at the end.
			 */
			std::vector< Table > const circuitBlocks = rootTable.getTableArrayOr( "circuits" );
			std::vector< std::string > circuitNames;
			for ( std::size_t c = 0; c < circuitBlocks.size(); ++c )
			{
				Table const & one = circuitBlocks[ c ];
				one.rejectUnknownKeys( { "Name", "Current", "Free", "Coils" } );

				CircuitParameters circuit;
				circuit.name = one.getString( "Name" );
				// "default" IS THE OUTPUT'S NAME FOR THE UNWIRED COILS, a
				// grouping with no supply (meq::defaultCircuitName). A supplied
				// circuit of that name would merge with them in the file.
				if ( circuit.name == defaultCircuitName )
					one.fail( "Name", "\"" + circuit.name + "\" is reserved: the output groups every coil outside a [[circuits]] block into a circuit of that name, which has no supply, and a supplied circuit called the same would merge with it. Choose another name" );
				if ( std::find( circuitNames.begin(), circuitNames.end(), circuit.name )
				     != circuitNames.end() )
					one.fail( "Name", "\"" + circuit.name + "\" names a second circuit; circuit names must be distinct, because they are how a result reports which current it chose" );
				circuitNames.push_back( circuit.name );

				if ( !one.has( "Current" ) )
					one.fail( "Current", "a circuit needs a current: the TOTAL its supply drives, in amperes, which each member carries times its Multiplier -- and the starting value when Free = true" );
				circuit.current = one.getFloat( "Current" );
				circuit.free = one.getBooleanOr( "Free", false );

				std::vector< Table > const members = one.getTableArrayOr( "Coils" );
				if ( members.empty() )
					one.fail( "Coils", "a circuit needs at least one member: Coils = [ { Name = \"...\", Multiplier = 1.0 }, ... ], each Name a [[coils]] block" );

				for ( Table const & member : members )
				{
					member.rejectUnknownKeys( { "Name", "Multiplier" } );
					CircuitMember entry;
					entry.coil = member.getString( "Name" );
					if ( !member.has( "Multiplier" ) )
						member.fail( "Multiplier", "is required: it is this coil's signed share of the circuit's current, and a default of 1 would wire an anti-series pair in series without saying so" );
					entry.multiplier = member.getFloat( "Multiplier" );
					if ( !std::isfinite( entry.multiplier ) || entry.multiplier == 0.0 )
						member.fail( "Multiplier", "must be finite and non-zero; a coil that carries none of the circuit's current is not in the circuit" );

					std::size_t found = coilOptions.coils.size();
					for ( std::size_t k = 0; k < coilOptions.coils.size(); ++k )
					{
						if ( coilOptions.coils[ k ].name != entry.coil )
							continue;
						if ( found != coilOptions.coils.size() )
							member.fail( "Name", "\"" + entry.coil + "\" names more than one [[coils]] block, so this cannot tell which is in the circuit; give the coils distinct names" );
						found = k;
					}
					if ( found == coilOptions.coils.size() )
						member.fail( "Name", "\"" + entry.coil + "\" is not the Name of any [[coils]] block" );

					CoilParameters & coil = coilOptions.coils[ found ];
					Table const & coilTable = blocks[ found ];
					if ( !coil.circuit.empty() )
						member.fail( "Name", "\"" + entry.coil + "\" is already in circuit \"" + coil.circuit + "\"; a conductor is on one supply" );
					if ( namesCurrent[ found ] )
						coilTable.fail( coilTable.has( "Current" ) ? "Current" : "CurrentDensity",
						                "this coil is in circuit \"" + circuit.name + "\", whose Current times this coil's Multiplier IS its current; naming one here as well says the same thing twice or contradicts it, and this cannot tell which" );
					if ( coilTable.has( "Free" ) )
						coilTable.fail( "Free", "this coil is in circuit \"" + circuit.name + "\", and a circuit has one current: write Free on the [[circuits]] block, where the unknown is" );

					coil.circuit = circuit.name;
					coil.multiplier = entry.multiplier;
					coil.current = entry.multiplier*circuit.current;
					entry.index = found;
					circuit.members.push_back( entry );
				}

				coilOptions.circuits.push_back( circuit );
			}

			// AND NOW "NO CURRENT" CAN BE DECIDED: a coil outside every
			// circuit still needs exactly one, with the message it always had.
			for ( std::size_t i = 0; i < blocks.size(); ++i )
				if ( !namesCurrent[ i ] && coilOptions.coils[ i ].circuit.empty() )
					blocks[ i ].fail( "Current", "a coil needs a current: give either Current, the TOTAL through the cross-section in amperes, or CurrentDensity, the uniform j_phi in A/m^2 -- or wire it into a [[circuits]] block, which then supplies it" );
		}

		// [conductors] -- HOW the blocks above enter the equation.
		//
		// READ AFTER [[coils]] BECAUSE IT IS ABOUT THEM, and the refusal below
		// needs to know whether there are any. A table with no [[coils]] to
		// act on is refused rather than accepted and ignored: an
		// accepted-and-ignored key is exactly the failure CLAUDE.md records
		// twice already -- ConfineToPlasma on the rotating source, and the
		// reserved profile keys on "mhd" -- and this one would be worse, since
		// a user who asked for the split and got the meshed route would read a
		// run that is slower than it should be rather than one that is wrong,
		// and would have nothing to look at.
		{
			Table conductors( document, "conductors", sourceName, false );
			conductors.rejectUnknownKeys( { "Model", "QuadratureOrder",
			                                "FilamentSize", "CacheFile",
			                                "InterpolatedFlux", "UpDownSymmetric" } );

			std::string const model = conductors.getStringOr( "Model", "meshed" );
			if ( model == "meshed" )
				conductorOptions.model = ConductorModel::Meshed;
			else if ( model == "subtracted" )
				conductorOptions.model = ConductorModel::Subtracted;
			else if ( model == "filament" )
				conductorOptions.model = ConductorModel::Filament;
			else
				conductors.fail( "Model", "must be meshed, subtracted or filament, "
				                 "but is \"" + model + "\". \"meshed\" carries each "
				                 "[[coils]] rectangle as a domain source and needs the "
				                 "mesh to resolve it; \"subtracted\" integrates the same "
				                 "rectangle analytically and solves for psi - psi_c, so "
				                 "the mesh need not carry it; \"filament\" does the same "
				                 "with a point filament at each rectangle's centre, "
				                 "which is a different and cheaper conductor model "
				                 "rather than the same one computed differently" );

			conductorOptions.quadratureOrder =
				conductors.getIntegerOr( "QuadratureOrder",
				                         conductorOptions.quadratureOrder );

			if ( conductorOptions.subtracts() && coilOptions.coils.empty() )
				conductors.fail( "Model", "= \"" + model + "\" takes the conductors out "
				                 "of the mesh, and this file describes none: there are "
				                 "no [[coils]] blocks for it to act on. Written as it "
				                 "stands the key would be accepted and do nothing" );

			if ( conductorOptions.quadratureOrder != 0 )
			{
				if ( conductorOptions.model == ConductorModel::Filament )
					conductors.fail( "QuadratureOrder", "a filament has no "
					                 "cross-section to integrate over -- its field is "
					                 "one closed-form evaluation -- so this key would "
					                 "be accepted and ignored under Model = "
					                 "\"filament\"" );
				if ( conductorOptions.model == ConductorModel::Meshed )
					conductors.fail( "QuadratureOrder", "this is the quadrature "
					                 "meq::ConductorField integrates a SUBTRACTED "
					                 "rectangle's cross-section with, and Model = "
					                 "\"meshed\" subtracts nothing: the mesh's own "
					                 "quadrature is what integrates a meshed coil, and "
					                 "[discretisation] is where that is set" );
				if ( conductorOptions.quadratureOrder < 2 )
					conductors.fail( "QuadratureOrder", "must be at least 2 Gauss "
					                 "points per direction; omit the key for "
					                 "meq::ConductorField's own default" );
			}

			/*
			 * THE FILAMENT STACK, AND BOTH HALVES OF IT ARE CHECKED HERE.
			 *
			 * [conductors] FilamentSize sets every block's stack by a target
			 * CELL size; a [[coils]] block naming FilamentsR and FilamentsZ
			 * overrides it for that block alone. Both are meaningless under
			 * the other two models and are refused rather than accepted and
			 * ignored -- CLAUDE.md records that failure three times now, and
			 * this one would be the quiet kind: a file asking for a subdivided
			 * solenoid and getting one filament at its centre reads as a
			 * converged machine that is not the machine asked for.
			 *
			 * THE PER-BLOCK KEYS ARE CHECKED HERE AND NOT IN THE LOOP ABOVE
			 * because the loop runs before this table is read, so it cannot
			 * know which model is in force.
			 */
			conductorOptions.filamentSize =
				conductors.getFloatOr( "FilamentSize",
				                       conductorOptions.filamentSize );

			std::size_t stackedBlock = coilOptions.coils.size();
			for ( std::size_t i = 0; i < coilOptions.coils.size(); ++i )
				if ( coilOptions.coils[ i ].stackGiven() )
				{
					stackedBlock = i;
					break;
				}
			bool const anyBlockStacked = stackedBlock < coilOptions.coils.size();

			if ( conductorOptions.model != ConductorModel::Filament )
			{
				if ( conductorOptions.filamentSize != 0.0 )
					conductors.fail( "FilamentSize", "divides each [[coils]] rectangle into a stack of point filaments, which only Model = \"filament\" carries. \"meshed\" puts the rectangle in the mesh and \"subtracted\" integrates it exactly -- both of which already resolve the cross-section, so a stack would be a worse answer at more cost" );

				if ( anyBlockStacked )
					conductors.fail( "Model", "= \"" + model + "\" does not divide a rectangle into filaments, and [[coils]] block "
					                 + std::to_string( stackedBlock ) + " ("
					                 + coilOptions.coils[ stackedBlock ].name
					                 + ") names FilamentsR and FilamentsZ. Set Model = \"filament\" or remove the keys; written as it stands they would be accepted and do nothing" );
			}
			/*
			 * REFUSED UNDER "meshed" RATHER THAN ACCEPTED AND IGNORED. A
			 * meshed run subtracts nothing, so there is no psi_c to cache and
			 * the key would name a file that is never written and never read
			 * -- the accepted-and-ignored failure this file records under the
			 * reserved profile keys, and which recurred once already with
			 * ConfineToPlasma on the rotating source.
			 */
			conductorOptions.cacheFile =
				conductors.getStringOr( "CacheFile",
				                        conductorOptions.cacheFile );

			conductorOptions.interpolatedFlux =
				conductors.getBooleanOr( "InterpolatedFlux",
				                      conductorOptions.interpolatedFlux );

			// THE MARK IS CHECKED AGAINST THE COILS IT IS ABOUT; what reads it
			// is checked below, once [source] says whether it is a box.
			conductorOptions.upDownSymmetric =
				conductors.getBooleanOr( "UpDownSymmetric", conductorOptions.upDownSymmetric );
			if ( conductorOptions.upDownSymmetric )
				for ( CoilParameters const & coil : coilOptions.coils )
				{
					auto const same = []( double a, double b )
					{ return std::abs( a - b ) <= 1.0e-9*std::max( std::abs( a ), std::abs( b ) ); };
					// As many coils at its image as at its own place, itself
					// among the second.
					auto const like = [ & ]( double centreZ )
					{
						return std::count_if( coilOptions.coils.begin(), coilOptions.coils.end(),
							[ & ]( CoilParameters const & other )
							{
								return same( coil.centreR, other.centreR ) && same( centreZ, other.centreZ )
								       && same( coil.halfWidth, other.halfWidth )
								       && same( coil.halfHeight, other.halfHeight ) && same( coil.current, other.current )
								       && coil.filamentsR == other.filamentsR && coil.filamentsZ == other.filamentsZ;
							} );
					};
					if ( like( -coil.centreZ ) != like( coil.centreZ ) )
						conductors.fail( "UpDownSymmetric", "says the coils are their own image about z = 0, and \"" + coil.name
						                 + "\", at R = " + std::to_string( coil.centreR ) + ", Z = "
						                 + std::to_string( coil.centreZ ) + ", has no partner at -Z with its size, current "
						                 "and filaments. Remove the key, or give the coil its partner" );
				}

			if ( conductorOptions.interpolatedFlux
			     && !conductorOptions.subtracts() )
				conductors.fail( "InterpolatedFlux", "interpolates q_c, the field the SUBTRACTED conductors contribute, and Model = \"meshed\" puts the conductors in the mesh instead -- so there is no q_c for this run to interpolate. Set Model = \"subtracted\" or \"filament\", or remove the key" );

			if ( !conductorOptions.cacheFile.empty()
			     && !conductorOptions.subtracts() )
				conductors.fail( "CacheFile", "caches psi_c, the field the SUBTRACTED conductors contribute, and Model = \"meshed\" puts the conductors in the mesh instead -- so there is no psi_c for this run to cache. Set Model = \"subtracted\" or \"filament\", or remove the key" );

			if ( conductorOptions.model == ConductorModel::Filament
			     && conductorOptions.filamentSize != 0.0
			     && !( conductorOptions.filamentSize > 0.0 ) )
				conductors.fail( "FilamentSize", "must be strictly positive, in metres: it is an upper bound on a filament cell's extent, so each block gets ceil( 2*HalfWidth/FilamentSize ) x ceil( 2*HalfHeight/FilamentSize ) filaments. Omit the key for one filament per block, which is what a file without it means" );
		}

		// [mesh]
		{
			Table mesh( document, "mesh", sourceName, true );
			mesh.rejectUnknownKeys( { "RMin", "RMax", "ZMin", "ZMax", "NR", "NZ", "RefinementLevels", "File", "generate" } );

			meshOptions.file = mesh.getStringOr( "File", "" );
			meshOptions.refinementLevels = mesh.getIntegerOr( "RefinementLevels", 0 );

			if ( meshOptions.refinementLevels < 0 )
				mesh.fail( "RefinementLevels", "must not be negative" );

			if ( !meshOptions.fromFile() )
			{
				meshOptions.minRadius = mesh.getFloat( "RMin" );
				meshOptions.maxRadius = mesh.getFloat( "RMax" );
				meshOptions.zMin = mesh.getFloat( "ZMin" );
				meshOptions.zMax = mesh.getFloat( "ZMax" );
				meshOptions.nR = mesh.getIntegerOr( "NR", 1 );
				meshOptions.nZ = mesh.getIntegerOr( "NZ", 1 );

				if ( meshOptions.minRadius < 0.0 )
					mesh.fail( "RMin", "must not be negative: R is a cylindrical radius" );
				if ( meshOptions.maxRadius <= meshOptions.minRadius )
					mesh.fail( "RMax", "must be greater than RMin (RMin = " + std::to_string( meshOptions.minRadius ) + ")" );
				if ( meshOptions.zMax <= meshOptions.zMin )
					mesh.fail( "ZMax", "must be greater than ZMin (ZMin = " + std::to_string( meshOptions.zMin ) + ")" );
				if ( meshOptions.nR < 1 )
					mesh.fail( "NR", "must be at least 1" );
				if ( meshOptions.nZ < 1 )
					mesh.fail( "NZ", "must be at least 1" );
			}

			// [mesh.generate] -- the mesh as a BUILD PRODUCT of this file.
			//
			// MEQ does not run the generator: `meq` links MFEM and not gmsh,
			// for the reasons tools/mesh/README.md records. What it does with
			// this block is print the generator's argument list on request
			// (`meq --mesh-command`) and REFUSE to solve without
			// `--mesh-ready`, so that an edited geometry cannot be answered
			// from the mesh the previous geometry made. `meq-run` is the
			// caller that does both, and it is the single executable the user
			// runs.
			//
			// THE COILS ARE NOT HERE. They come from the [[coils]] blocks, in
			// file order, which is the order halfdisc.py assigns its 10 + i
			// element attributes in. Writing a machine's conductors twice --
			// once on a command line and once in the file the solve reads --
			// is what this block exists to stop.
			{
				Table generate( mesh, "generate", sourceName, false );
				generate.rejectUnknownKeys( { "Tool", "Radius", "Size", "Order", "CoilSize",
				                              "PlasmaRMin", "PlasmaRMax", "PlasmaZMin", "PlasmaZMax",
				                              "PlasmaSize", "SizeFromSource", "LimiterR", "LimiterZ", "LimiterRadius",
				                              "Vessel", "Transition", "Check",
				                              "Symmetric", "AlignPlasma", "AlignConductors" } );

				MeshGeneratorConfig & g = meshOptions.generate;
				g.given = generate.has( "Tool" );

				// TOOL IS THE BLOCK, AND THE TEST IS "ANY KEY AT ALL" RATHER
				// THAN A LIST. A geometry with no generator named is a set of
				// numbers nothing will read -- which is the accepted-and-
				// ignored failure this schema refuses everywhere else -- and
				// reporting it against the key that is MISSING is more useful
				// than reporting it against whichever one happens to be first.
				if ( !g.given && !generate.isEmpty() )
					generate.fail( "Tool", "[mesh.generate] needs a Tool to name which generator makes the mesh; \"halfdisc\" is the one there is" );

				if ( g.given )
				{
					g.tool = generate.getString( "Tool" );
					if ( g.tool != "halfdisc" )
						generate.fail( "Tool", "unknown mesh generator \"" + g.tool + "\"; the generators are [halfdisc], which is tools/mesh/halfdisc.py -- a semicircle reaching R = 0 exactly, with the conductors fragmented in" );

					// A generator with nowhere to write is not a run. File is
					// also what the solve then READS, so the two are the same
					// path by construction rather than by the author keeping
					// two lines in step.
					if ( !meshOptions.fromFile() )
						generate.fail( "Tool", "[mesh.generate] makes the mesh [mesh] File names, so File is required with it: it is where the generator writes and where the solve reads" );

					g.radius = generate.getFloat( "Radius" );
					g.size = generate.getFloat( "Size" );
					g.order = generate.getIntegerOr( "Order", 1 );
					g.coilSize = generate.getFloatOr( "CoilSize", 0.0 );
					g.transition = generate.getFloatOr( "Transition", 0.0 );
					g.check = generate.getBooleanOr( "Check", true );
					g.symmetric = generate.getBooleanOr( "Symmetric", false );
					g.alignPlasma = generate.getBooleanOr( "AlignPlasma", false );
					g.alignConductors = generate.getBooleanOr( "AlignConductors", false );

					if ( !( g.radius > 0.0 ) )
						generate.fail( "Radius", "the disc's radius must be positive. NOTE it is the BACKGROUND's radius and not Gamma's: with an exterior coupling, D_h is cut from this mesh at [boundary.exterior] Radius, which has to fit strictly inside it" );
					if ( !( g.size > 0.0 ) )
						generate.fail( "Size", "the background element size must be positive" );
					if ( g.order < 1 )
						generate.fail( "Order", "the geometric order must be at least 1; above 1 the arc's mid-edge nodes are placed on the true circle rather than on the chord" );
					if ( g.coilSize < 0.0 )
						generate.fail( "CoilSize", "the element size inside the conductors must not be negative; omit it for the background Size" );

					// COILSIZE GRADES THE MESH AROUND A --coil, AND A
					// SUBTRACTED CONDUCTOR IS NEVER EMITTED AS ONE.
					//
					// The driver's mesh command omits every --coil under a
					// subtracting [conductors] Model -- that is the whole of
					// how the key reaches the geometry -- so a CoilSize beside
					// it names an element size for a region the generator is
					// never told about. Accepted and ignored is the one
					// outcome this schema refuses everywhere, and here it is
					// the outcome a user would MOST easily misread: the point
					// of the split is that the mesh gets cheaper, and a key
					// that looks like it is still paying for the conductors is
					// exactly the wrong thing to leave sitting in the file.
					if ( generate.has( "CoilSize" ) && conductorOptions.subtracts() )
						generate.fail( "CoilSize", "[conductors] Model takes the conductors OUT of the mesh, so the generator is never told where they are and there is nothing for this element size to grade. Remove the key -- the background Size is what meshes that region now -- or set Model = \"meshed\" to carry the conductors as a domain source again" );
					// ALIGNCONDUCTORS IS THE SUBTRACTING MODELS' --coil, AS
					// GEOMETRY ONLY. Under "meshed" every rectangle is already
					// fragmented in with its attribute, so the key would be
					// accepted and do nothing. A subtracting model with no
					// [[coils]] is refused above, so there is always something
					// to align when this passes.
					if ( g.alignConductors && !conductorOptions.subtracts() )
						generate.fail( "AlignConductors", "aligns the mesh to the [[coils]] rectangles under a subtracting [conductors] Model, and Model = \"meshed\" already fragments every one of them in as a --coil with its own attribute. Remove the key, or set Model = \"subtracted\" or \"filament\"" );
					if ( g.transition < 0.0 )
						generate.fail( "Transition", "the graded transition's width must not be negative; omit it for four background sizes" );

					// THE REFINED BOX, IN MEQ's OWN CONVENTION. halfdisc.py
					// takes a corner and two extents and [mesh] takes four
					// bounds; the driver converts when it prints the command,
					// so one file never carries two meanings of four numbers.
					bool const boxGiven = generate.has( "PlasmaRMin" ) || generate.has( "PlasmaRMax" )
					                      || generate.has( "PlasmaZMin" ) || generate.has( "PlasmaZMax" );
					g.sizeFromSource = generate.getBooleanOr( "SizeFromSource", false );
					if ( g.sizeFromSource && generate.has( "PlasmaSize" ) )
						generate.fail( "SizeFromSource", "sizes the plasma's elements from the source, and PlasmaSize gives them one size: remove one of the two" );
					g.plasmaGiven = boxGiven || g.sizeFromSource || generate.has( "PlasmaSize" );
					if ( g.plasmaGiven )
					{
						// BOTH OR NEITHER, for halfdisc.py's own reason: a
						// region with no size refines nothing and a size with
						// no region has nowhere to act.
						g.plasmaRMin = generate.getFloat( "PlasmaRMin" );
						g.plasmaRMax = generate.getFloat( "PlasmaRMax" );
						g.plasmaZMin = generate.getFloat( "PlasmaZMin" );
						g.plasmaZMax = generate.getFloat( "PlasmaZMax" );
						if ( !g.sizeFromSource )
							g.plasmaSize = generate.getFloat( "PlasmaSize" );

						if ( g.plasmaRMin < 0.0 )
							generate.fail( "PlasmaRMin", "must not be negative: R is a cylindrical radius" );
						if ( g.plasmaRMax <= g.plasmaRMin )
							generate.fail( "PlasmaRMax", "must be greater than PlasmaRMin" );
						if ( g.plasmaZMax <= g.plasmaZMin )
							generate.fail( "PlasmaZMax", "must be greater than PlasmaZMin" );
						if ( !g.sizeFromSource && !( g.plasmaSize > 0.0 ) )
							generate.fail( "PlasmaSize", "the element size in the refined box must be positive" );
					}

					/*
					 * `AlignPlasma` -- THE BOX AS GEOMETRY, and halfdisc.py's own
					 * refusals made again at parse time, where they cost nothing:
					 * there is a box to align, it stays inside the arc, and
					 * under Symmetric it is its own reflection, since aligned it
					 * is geometry rather than a size field.
					 */
					if ( g.alignPlasma )
					{
						if ( !g.plasmaGiven )
							generate.fail( "AlignPlasma", "aligns the mesh to the Plasma* box, and there is none: give PlasmaRMin, PlasmaRMax, PlasmaZMin, PlasmaZMax and PlasmaSize" );
						if ( std::hypot( g.plasmaRMax, std::max( std::abs( g.plasmaZMin ), std::abs( g.plasmaZMax ) ) ) >= g.radius )
							generate.fail( "AlignPlasma", "the Plasma* box reaches the disc's arc at Radius = " + std::to_string( g.radius ) + ", and an aligned box is geometry that has to lie inside it" );
						if ( g.symmetric && g.plasmaZMin != -g.plasmaZMax )
							generate.fail( "AlignPlasma", "makes the Plasma* box geometry, so Symmetric = true needs it symmetric about z = 0, PlasmaZMin = -PlasmaZMax; it is z in [ " + std::to_string( g.plasmaZMin ) + ", " + std::to_string( g.plasmaZMax ) + " ]" );
					}

					// THE LIMITER, FRAGMENTED IN RATHER THAN CUT. Written as
					// element attribute 20, which is what [boundary.limiter]
					// SurfaceAttribute reads; the two are checked against each
					// other where that block is parsed.
					g.limiterGiven = generate.has( "LimiterR" ) || generate.has( "LimiterZ" )
					                 || generate.has( "LimiterRadius" );
					if ( g.limiterGiven )
					{
						g.limiterR = generate.getFloat( "LimiterR" );
						g.limiterZ = generate.getFloat( "LimiterZ" );
						g.limiterRadius = generate.getFloat( "LimiterRadius" );

						if ( !( g.limiterRadius > 0.0 ) )
							generate.fail( "LimiterRadius", "a limiter of zero radius has no interior to give an attribute to" );
						if ( !( g.limiterR - g.limiterRadius > 0.0 ) )
							generate.fail( "LimiterR", "the limiter circle reaches or crosses the axis: LimiterR - LimiterRadius = "
							               + std::to_string( g.limiterR - g.limiterRadius )
							               + " and must be strictly positive, because a closed plasma surface through R = 0 carries a non-integrable 1/R" );
					}

					/*
					 * `Vessel` -- THE REGION THAT CAN NEVER BE PLASMA, CHECKED
					 * HERE BECAUSE A SOLVE CANNOT CHECK IT AT ALL.
					 *
					 * The mesher writes attribute 30 outside this polygon and
					 * `[source] ExcludeAttributes` names it; a polygon with
					 * fewer than three points, an odd count of numbers, a
					 * negative radius or zero area produces a mesh that is
					 * wrong in a way the solve reads as an ordinary geometry.
					 * Putting the geometry in the file is what turns those into
					 * parse errors, which is this block's whole argument.
					 */
					g.vessel = generate.getFloatArrayOr( "Vessel" );
					if ( !g.vessel.empty() )
					{
						if ( g.vessel.size() % 2 != 0 )
							generate.fail( "Vessel", "is alternating R and Z, so it takes an EVEN count of numbers; this has "
							               + std::to_string( g.vessel.size() ) );
						if ( g.vessel.size() < 6 )
							generate.fail( "Vessel", "is a closed polygon and needs at least three points, so at least six numbers; this has "
							               + std::to_string( g.vessel.size() ) );
						double area = 0.0;
						for ( std::size_t k = 0; k < g.vessel.size(); k += 2 )
						{
							if ( g.vessel[ k ] < 0.0 )
								generate.fail( "Vessel", "reaches R = "
								               + std::to_string( g.vessel[ k ] )
								               + ", and the domain is R >= 0" );
							std::size_t const n = ( k + 2 ) % g.vessel.size();
							area += g.vessel[ k ]*g.vessel[ n + 1 ]
							        - g.vessel[ n ]*g.vessel[ k + 1 ];
						}
						if ( std::abs( area )/2.0 <= 0.0 )
							generate.fail( "Vessel", "has zero area: its points are collinear or repeated" );
					}
				}
			}
		}

		// [discretisation] -- the degree here, the stabilisation after
		// [source], since a box support changes its default.
		{
			Table discretisation( document, "discretisation", sourceName, true );
			discretisation.rejectUnknownKeys( { "PolynomialDegree", "Tau", "TauScaling", "TauFloorRadius",
			                                     "TauFollowsReaction", "CutRule", "LabelReading",
			                                     "ContentMomentOrder", "ContentMomentInterfaceOrder",
			                                     "ContentMomentForm", "cut" } );

			discretisationOptions.polynomialDegree = discretisation.getInteger( "PolynomialDegree" );
			if ( discretisationOptions.polynomialDegree < 0 )
				discretisation.fail( "PolynomialDegree", "must not be negative" );
		}

		// [source]
		{
			Table source( document, "source", sourceName, true );

			sourceOptions.type = toSourceType( source, source.getString( "Type" ) );

			switch ( sourceOptions.type )
			{
				case SourceType::Soloviev:
				{
					source.rejectUnknownKeys( { "Type", "A", "anisotropy" } );
					SolovievParameters parameters;
					parameters.a = source.getFloat( "A" );
					sourceOptions.parameters = parameters;
					break;
				}
				case SourceType::MHD:
				{
					source.rejectUnknownKeys( { "Type", "PPrimeFile", "GGPrimeFile", "Mu0",
					                            "PPrimeScale", "GGPrimeScale",
					                            "PPrimeVariable", "PPrimeFit",
					                            "GGPrimeVariable", "GGPrimeFit",
					                            "SafetyFactorFile", "SafetyFactorDegree", "ToroidalKnotCount",
					                            "ToroidalFieldGuess", "R0B0", "ToroidalFlux",
					                            "Normalised", "PsiAxis", "ConfineToPlasma", "PlasmaCurrent",
					                            "ExcludeAttributes", "axis", "SupportShape", "AxialEdge",
					                            "ThroatWarningRatio", "ProfileFile", "anisotropy" } );
					refuseReservedProfileFile( source );
					// The "mhd" source has no constant form for either profile,
					// so it reads both files directly and does not go through
					// readEitherProfile. These two calls are what keeps the
					// reserved keys refused here as well; without them all four
					// were accepted and ignored, which is the one failure mode
					// this file exists to prevent.
					refuseReservedVariableKeys( source, "PPrime", false );
					refuseReservedVariableKeys( source, "GGPrime", false );
					MHDParameters parameters;
					parameters.pPrimeFile = source.getString( "PPrimeFile" );
					parameters.mu0 = source.getFloatOr( "Mu0", parameters.mu0 );
					parameters.pPrimeScale = source.getFloatOr( "PPrimeScale", 1.0 );
					parameters.ggPrimeScale = source.getFloatOr( "GGPrimeScale", 1.0 );
					parameters.normalised = source.getBooleanOr( "Normalised", false );
					readToroidalFieldTarget( source, parameters );
					if ( !std::isfinite( parameters.pPrimeScale ) )
						source.fail( "PPrimeScale", "must be finite" );
					if ( !std::isfinite( parameters.ggPrimeScale ) )
						source.fail( "GGPrimeScale", "must be finite" );
					if ( parameters.pPrimeFile.empty() )
						source.fail( "PPrimeFile", "must not be empty" );
					if ( !( parameters.mu0 > 0.0 ) )
						source.fail( "Mu0", "must be positive" );
					readNormalisation( source, parameters.normalised, parameters.psiAxis );
					readPlasmaSupport( source, parameters.normalised, parameters.confineToPlasma );
					readPlasmaExclusion( source, parameters.normalised, sourceOptions.excludeAttributes );
					readPlasmaCurrent( source, parameters.normalised, parameters.plasmaCurrent );
					readScalePin( source, parameters );
					readAxisPoint( source, sourceName, parameters.normalised, sourceOptions.axisPoint );
					readSupportShape( source, parameters.normalised, parameters.confineToPlasma,
					                  !parameters.safetyFactorFile.empty(),
					                  parameters.plasmaCurrent, sourceOptions );
					sourceOptions.parameters = parameters;
					break;
				}
				case SourceType::Rotating:
				{
					source.rejectUnknownKeys( { "Type", "species", "Omega", "OmegaFile", "OmegaScale",
					                            "OmegaVariable", "OmegaFit",
					                            "GGPrime", "GGPrimeFile", "GGPrimeScale",
					                            "GGPrimeVariable", "GGPrimeFit",
					                            "ReferenceRadius", "Mu0", "Normalised", "PsiAxis",
					                            "ConfineToPlasma", "ExcludeAttributes", "PlasmaCurrent", "ProfileFile",
					                            "axis", "SupportShape", "AxialEdge", "ThroatWarningRatio", "Gauge",
					                            "BandEdgeOrder", "BandEdgeSmoothness", "BandEdgeIntervals",
					                            "BandEdgeKnee", "BandEdgeWarningRatio", "MidplaneGaugeKnots",
					                            "BandEdgeIonTemperatureOrder", "BandEdgeElectronTemperatureOrder",
					                            "BandEdgeOmegaOrder", "anisotropy", "extension" } );
					refuseReservedProfileFile( source );
					RotatingParameters parameters;

					// THE DEFAULT IS THE MIDPLANE BESIDE A BOX (MANTA-EQUILIBRIUM-
					// PLAN.md, DM3): a fixed R_ref need not cut every flux
					// surface, and the fixed radius re-references a surface
					// through a Boltzmann factor at a radius it never reaches
					// (MEASUREMENTS.md M-SESSION-11). A ReferenceRadius states
					// the fixed radius, so a box that gives one keeps it.
					bool const boxSupport = source.getStringOr( "SupportShape", "" ) == "box";
					std::string const gauge = source.getStringOr( "Gauge",
						boxSupport && !source.has( "ReferenceRadius" ) ? "midplane" : "fixed-radius" );
					if ( gauge == "fixed-radius" )
						parameters.gauge = RotatingGaugeType::FixedRadius;
					else if ( gauge == "midplane" )
						parameters.gauge = RotatingGaugeType::Midplane;
					else if ( gauge == "vacuum-midplane" )
						parameters.gauge = RotatingGaugeType::VacuumMidplane;
					else
						source.fail( "Gauge", "must be \"fixed-radius\", \"midplane\" or \"vacuum-midplane\", but is \"" + gauge + "\"" );
					bool const vacuum = parameters.gauge == RotatingGaugeType::VacuumMidplane;
					// Both crossing gauges, which share every refusal below but
					// one: neither has a radius, and both are a mirror's.
					bool const midplane = parameters.gauge == RotatingGaugeType::Midplane || vacuum;

					// REFUSED RATHER THAN IGNORED: the midplane gauges pin phi_0
					// on a crossing of z = 0 and read no radius, so a
					// ReferenceRadius beside one would parse and do nothing.
					if ( midplane && source.has( "ReferenceRadius" ) )
						source.fail( "ReferenceRadius", "is the fixed-radius gauge's constant R_ref, and Gauge = \"" + gauge + "\" pins phi_0 where flux surfaces cross z = 0 instead, so there is no radius to give. Remove one of the two" );
					parameters.referenceRadius = midplane ? 0.0
						: source.getFloatOr( "ReferenceRadius", parameters.referenceRadius );
					parameters.mu0 = source.getFloatOr( "Mu0", parameters.mu0 );
					parameters.normalised = source.getBooleanOr( "Normalised", false );

					if ( !midplane && !( parameters.referenceRadius > 0.0 ) )
						source.fail( "ReferenceRadius", "must be positive: it is the radius at which phi_0 vanishes and at which each Density is the physical density" );
					if ( !( parameters.mu0 > 0.0 ) )
						source.fail( "Mu0", "must be positive" );

					// Rotation is OPTIONAL. Both keys absent means omega = 0, and
					// the source then reduces to the static equation, which is a
					// useful thing to be able to ask for from the same file.
					readEitherProfile( source, "Omega", parameters.omega, parameters.omegaFile,
					                   parameters.omegaScale, parameters.omegaGiven, false );
					bool ggGiven = false;
					readEitherProfile( source, "GGPrime", parameters.ggPrime, parameters.ggPrimeFile,
					                   parameters.ggPrimeScale, ggGiven, true );

					readNormalisation( source, parameters.normalised, parameters.psiAxis );
					readPlasmaSupport( source, parameters.normalised, parameters.confineToPlasma );
					readPlasmaExclusion( source, parameters.normalised, sourceOptions.excludeAttributes );
					readPlasmaCurrent( source, parameters.normalised, parameters.plasmaCurrent );
					readAxisPoint( source, sourceName, parameters.normalised, sourceOptions.axisPoint );
					readSupportShape( source, parameters.normalised, parameters.confineToPlasma,
					                  false, parameters.plasmaCurrent, sourceOptions );
					readBandKeys( source, sourceOptions );
					readLabelExtension( source, sourceName, sourceOptions );

					// THE MIDPLANE GAUGE IS A MIRROR'S, and both refusals say why.
					// Its crossings are re-tabulated once per Newton iteration of
					// the BORDERED solve, which a source without Normalised does
					// not take; and it needs psi monotone along z = 0, which a box
					// between two midplane labels has and a tokamak -- whose
					// midplane crosses every surface twice -- does not.
					if ( midplane && !parameters.normalised )
						source.fail( "Gauge", "\"" + gauge + "\" needs Normalised = true: the solver tabulates the surfaces' midplane crossings in Psi, at the labels of the bordered Newton, which is the normalised path" );
					if ( midplane && sourceOptions.supportShape != PlasmaSupportShapeType::Box )
						source.fail( "Gauge", "\"" + gauge + "\" is a mirror's gauge and needs SupportShape = \"box\": it pins phi_0 where each flux surface crosses z = 0, which is one condition per surface only where psi is monotone along the midplane. A tokamak's midplane crosses every surface twice; use the fixed-radius gauge" );

					// THE VACUUM IS THE SUBTRACTED CONDUCTORS' OWN FIELD, psi_c,
					// and only under the split is it known before the solve:
					// meshed coils make the vacuum a solve of its own, and a
					// curve read off anything else -- the starting guess, a
					// previous answer -- would make what each Density means
					// depend on it. docs/rotation.rst, The vacuum-midplane gauge.
					if ( vacuum && !conductorOptions.subtracts() )
						source.fail( "Gauge", "\"vacuum-midplane\" states each Density where the VACUUM's flux surface crosses z = 0, and reads the vacuum as the conductors' own field, which is known before the solve only when they are subtracted; set [conductors] Model = \"filament\" or \"subtracted\", or use Gauge = \"midplane\"" );

					std::vector< Table > const species = source.getTableArrayOr( "species" );
					if ( species.size() < 2 )
						source.fail( "species", "a rotating source needs at least two species, written as [[source.species]] blocks; quasineutrality is what determines phi_0 and it needs charges of both signs" );

					// The ceiling belongs here as well as in the source, and not
					// only for symmetry: meq::RotatingSource does refuse an
					// over-long set, but it does so after the factory has opened
					// and parsed every profile file the species named. Failing at
					// the parse means the diagnostic is about the configuration
					// rather than about the ninth file.
					if ( species.size() > maxSpecies )
						source.fail( "species", "a rotating source carries at most " + std::to_string( maxSpecies )
						             + " species and this one has " + std::to_string( species.size() )
						             + "; the cap is meq::maxSpecies, which exists so that the per-quadrature-point work allocates nothing" );

					int neutralising = 0;
					bool anyPositive = false;
					bool anyNegative = false;
					for ( std::size_t i = 0; i < species.size(); ++i )
					{
						Table const & one = species[ i ];
						one.rejectUnknownKeys( { "Name", "Mass", "Charge", "Temperature",
						                         "TemperatureFile", "TemperatureScale",
						                         "TemperatureVariable", "TemperatureFit",
						                         "Density", "DensityFile", "DensityScale",
						                         "DensityVariable", "DensityFit",
						                         "Neutralising" } );

						SpeciesParameters entry;
						entry.name = one.getStringOr( "Name", "species" + std::to_string( i ) );
						entry.mass = one.getFloat( "Mass" );
						entry.charge = one.getFloat( "Charge" );
						entry.neutralising = one.getBooleanOr( "Neutralising", false );

						if ( !( entry.mass > 0.0 ) )
							one.fail( "Mass", "must be positive" );
						if ( entry.charge == 0.0 )
							one.fail( "Charge", "must not be zero: it is Z_s, signed and dimensionless, so +1 for a proton and -1 for an electron" );

						bool temperatureGiven = false;
						readEitherProfile( one, "Temperature", entry.temperature,
						                   entry.temperatureFile, entry.temperatureScale,
						                   temperatureGiven, true );

						bool densityGiven = false;
						readEitherProfile( one, "Density", entry.density, entry.densityFile,
						                   entry.densityScale, densityGiven, false );

						if ( entry.neutralising )
						{
							++neutralising;
							if ( densityGiven )
								one.fail( "Density", "must not be given for the Neutralising species: its density is what charge neutrality determines, which is the whole point of marking it" );
						}
						else if ( !densityGiven )
						{
							one.fail( "Density", "is required unless this species is Neutralising; give it, or a DensityFile, or set Neutralising = true on exactly one species" );
						}

						anyPositive = anyPositive || entry.charge > 0.0;
						anyNegative = anyNegative || entry.charge < 0.0;

						parameters.species.push_back( entry );
					}

					if ( neutralising != 1 )
						source.fail( "species", "exactly one species must set Neutralising = true, and " + std::to_string( neutralising ) + " did. Fixing the gauge removes one function's worth of freedom from the densities, so for n species there are n - 1 independent ones" );
					if ( !anyPositive || !anyNegative )
						source.fail( "species", "the species must carry charges of both signs, or quasineutrality has no solution" );

					sourceOptions.parameters = parameters;
					break;
				}

				case SourceType::Manufactured:
				{
					source.rejectUnknownKeys( { "Type", "R0", "Kr", "Kz", "anisotropy" } );
					ManufacturedParameters parameters;
					parameters.radius0 = source.getFloat( "R0" );
					parameters.kr = source.getFloat( "Kr" );
					parameters.kz = source.getFloat( "Kz" );
					sourceOptions.parameters = parameters;
					break;
				}
			}

			readAnisotropy( source, sourceName, sourceOptions );

			/*
			 * THE BOX'S CUTOFF AND THE MESH, WHERE THE MESH IS THIS FILE'S OWN
			 * BUILD PRODUCT. The source JUMPS at |z| = AxialEdge, and a jump
			 * across a line that cuts elements costs the order silently --
			 * theAlignedCutoffKeepsTheOrder, M-262. Where the file also says how
			 * the mesh is made, MEQ can see whether the line will be a set of
			 * element faces, so it is checked here rather than measured later;
			 * SurfaceAttribute against LimiterR is the precedent. A mesh made
			 * somewhere else is left alone, since this parser cannot read it.
			 */
			if ( sourceOptions.supportIsBox() && meshOptions.generate.given )
			{
				MeshGeneratorConfig const & g = meshOptions.generate;
				double const edge = sourceOptions.axialEdge;
				if ( !g.alignPlasma )
					throw ConfigError( sourceName, "mesh.generate.AlignPlasma", "SupportShape = \"box\" cuts the source off at |z| = AxialEdge, where it jumps, and [mesh.generate] would cut elements across that line, which costs the order silently. Set [mesh.generate] AlignPlasma = true with PlasmaZMin = -AxialEdge and PlasmaZMax = AxialEdge" );
				if ( sourceOptions.anisotropy.isClosure() && !g.symmetric )
					throw ConfigError( sourceName, "mesh.generate.Symmetric", "must be true beside [source.anisotropy] Type = \"closure\": its tables are in |z|, with a slope at z = 0 and so a corner across it, and only the symmetric mesh has faces there. An element across the corner costs the order silently" );
				if ( g.plasmaZMin != -edge )
					throw ConfigError( sourceName, "mesh.generate.PlasmaZMin", "is " + std::to_string( g.plasmaZMin ) + ", and the box support's cutoff is at z = -AxialEdge = " + std::to_string( -edge ) + ": the aligned box has to BE the cutoff for its faces to carry the jump" );
				if ( g.plasmaZMax != edge )
					throw ConfigError( sourceName, "mesh.generate.PlasmaZMax", "is " + std::to_string( g.plasmaZMax ) + ", and the box support's cutoff is at z = AxialEdge = " + std::to_string( edge ) + ": the aligned box has to BE the cutoff for its faces to carry the jump" );
			}
		}

		/*
		 * [discretisation]'s STABILISATION, READ AFTER [source] BECAUSE A BOX
		 * SUPPORT CHANGES ITS DEFAULT. A mirror's plasma sits where nu = 1/R is
		 * 3 to 10 and a constant tau = 1 folds inside one element there, so a
		 * SupportShape = "box" run defaults to MirrorStabilisation, the
		 * diffusion-scaled tau the mirror suites were swept to choose
		 * (MEASUREMENTS.md M-293); every other run keeps constant
		 * tau = 1, which its fixtures were measured at. Beside the box, Tau
		 * without TauScaling is AMBIGUOUS -- tau0 in m^-1 by the box's
		 * default, a constant tau in m^-2 by every other run's, a factor 1/R
		 * between them -- so it is refused rather than read either way.
		 */
		{
			Table discretisation( document, "discretisation", sourceName, true );
			bool const box = sourceOptions.supportIsBox();
			bool const scalingGiven = discretisation.has( "TauScaling" );
			discretisationOptions.tauGiven = scalingGiven || discretisation.has( "Tau" )
			                                 || discretisation.has( "TauFloorRadius" );
			std::string const scaling = discretisation.getStringOr( "TauScaling",
				box ? "diffusion" : "constant" );
			if ( scaling == "constant" )
				discretisationOptions.tauScaling = TauScalingType::Constant;
			else if ( scaling == "diffusion" )
				discretisationOptions.tauScaling = TauScalingType::Diffusion;
			else
				discretisation.fail( "TauScaling", "must be one of constant, diffusion, but is \""
				                     + scaling + "\"" );
			bool const diffusion = discretisationOptions.tauScaling == TauScalingType::Diffusion;

			if ( box && !scalingGiven && discretisation.has( "Tau" ) )
			{
				std::ostringstream mirror;
				mirror << "tau = " << MirrorStabilisation::tau0 << "/max( R, "
				       << MirrorStabilisation::floorRadius << " m )";
				discretisation.fail( "Tau", "is ambiguous beside [source] SupportShape = \"box\" without TauScaling: "
				                     "a box support's default stabilisation reads it as tau0 in "
				                     "tau = Tau/max( R, R_f ), in m^-1, and every other run as a constant tau in "
				                     "m^-2. Say which with TauScaling = \"diffusion\" or \"constant\"; with "
				                     "neither key the mirror's default is " + mirror.str() );
			}
			discretisationOptions.tau = discretisation.getFloatOr( "Tau",
				box && diffusion ? MirrorStabilisation::tau0 : 1.0 );

			if ( discretisation.has( "TauFloorRadius" ) )
			{
				if ( !diffusion )
					discretisation.fail( "TauFloorRadius", "means nothing under a constant tau: it is R_f in "
					                     "tau = Tau/max( R, R_f ), which TauScaling = \"diffusion\" -- or a box "
					                     "support's default -- applies, and a constant tau never reads R" );
				discretisationOptions.tauFloorRadius = discretisation.getFloat( "TauFloorRadius" );
				if ( !( std::isfinite( discretisationOptions.tauFloorRadius )
				        && discretisationOptions.tauFloorRadius > 0.0 ) )
					discretisation.fail( "TauFloorRadius", "must be a positive length in m; R_f = 0 is the unbounded "
					                     "tau = Tau/R, which costs the flux half an order on a mesh reaching the axis" );
			}

			if ( !( discretisationOptions.tau > 0.0 ) )
				discretisation.fail( "Tau", "must be positive; the HDG stabilisation is tau = O(1) and defaults to 1.0" );

			if ( discretisation.has( "TauFollowsReaction" ) )
			{
				discretisationOptions.tauFollowsReaction = discretisation.getFloat( "TauFollowsReaction" );
				if ( !( std::isfinite( discretisationOptions.tauFollowsReaction )
				        && discretisationOptions.tauFollowsReaction > 0.0 ) )
					discretisation.fail( "TauFollowsReaction", "must be a positive margin theta in "
					                     "tau = max( tau_b, theta |K|/( ( k + 1 )|dK| ) (1/R) dF/dpsi )" );
				if ( sourceOptions.type == SourceType::Soloviev )
					discretisation.fail( "TauFollowsReaction", "means nothing beside a Solov'ev source, "
					                     "whose F does not depend on psi: there is no reaction to follow" );
			}

			/*
			 * `CutRule` -- THE PLASMA EDGE INTEGRATED EXACTLY (EDGE-NEWTON-PLAN.md,
			 * meq::CutPlasmaEdge), or on the fixed rule with the pointwise gate.
			 * A DISCRETISATION CHOICE, NOT A SOLVER KNOB: both are discretisations
			 * of one equilibrium, 1.5e-07 of psi_inner apart on geq's mirror
			 * (M-476). True by default wherever the plasma has an edge the rule
			 * cuts: a box support (CE-8), and a normalised source confined to the
			 * plasma on a one-sided support, which the driver solves with no
			 * sweeps and no freeze (CE-5). False elsewhere, where there is no
			 * edge to cut, and refused there.
			 */
			bool const cutEdge = box || ( sourceOptions.confinesToPlasma() && sourceOptions.isNormalised() );
			discretisationOptions.cutRule = discretisation.getBooleanOr( "CutRule", cutEdge );
			discretisationOptions.cutRuleGiven = discretisation.has( "CutRule" );
			if ( discretisationOptions.cutRule && !cutEdge )
				discretisation.fail( "CutRule", "is the exact cut rule at the plasma edge, and this source has no "
				                     "edge to cut: it applies to a normalised source ([source] Normalised = true) "
				                     "confined to the plasma ([source] ConfineToPlasma = true, or SupportShape = "
				                     "\"box\"). Remove the key" );
			/*
			 * `LabelReading` -- WHERE A LABEL AT A POINT IS READ FROM: psi_h
			 * there ("potential", the default) or psi* there ("post-processed",
			 * GradShafranovSolver::LabelReading::PostProcessed). A
			 * discretisation choice, like CutRule: it moves psi_ax by the
			 * label's own error, k+1 against k+2 (MEASUREMENTS.md M-623). Read
			 * after [source] because a label is an unknown only on a
			 * normalised source; without one there is no label to read, and
			 * the solver would refuse the solve.
			 */
			{
				std::string const reading = discretisation.getStringOr( "LabelReading", "potential" );
				if ( reading == "potential" )
					discretisationOptions.labelReading = LabelReadingType::Potential;
				else if ( reading == "post-processed" )
					discretisationOptions.labelReading = LabelReadingType::PostProcessed;
				else
					discretisation.fail( "LabelReading", "must be one of potential, post-processed, but is \""
					                     + reading + "\"" );
				if ( discretisationOptions.labelReading == LabelReadingType::PostProcessed
				     && !sourceOptions.isNormalised() )
					discretisation.fail( "LabelReading", "\"post-processed\" reads the labels psi_ax and "
					                     "psi_bnd from psi* at their points, and without [source] "
					                     "Normalised = true neither is an unknown: there is no label to read" );
			}

			// ContentMomentOrder: route A's moments' base order, absent for
			// derived from [accuracy] Target (meq::contentMomentOrderFor()).
			if ( discretisation.has( "ContentMomentOrder" ) )
			{
				int const order = discretisation.getInteger( "ContentMomentOrder" );
				if ( order < 1 || order > contentMomentRuleCap )
					discretisation.fail( "ContentMomentOrder", "is the content moments' triangle rule order, 1 to "
					                     + std::to_string( contentMomentRuleCap ) + " (MFEM's last tabulated "
					                     "rule)" );
				discretisationOptions.contentMomentOrder = order;
			}
			if ( discretisation.has( "ContentMomentInterfaceOrder" ) )
			{
				int const m = discretisation.getInteger( "ContentMomentInterfaceOrder" );
				if ( m < 1 || m > 16 )
					discretisation.fail( "ContentMomentInterfaceOrder", "is the order of the interface element "
					                     "placing a knot in the moments' cut parts, 1 (the chord) to 16" );
				discretisationOptions.contentMomentInterfaceOrder = m;
			}
			{
				std::string const form = discretisation.getStringOr( "ContentMomentForm", "strips" );
				if ( form != "strips" && form != "quadtree" )
					discretisation.fail( "ContentMomentForm", "must be one of strips, quadtree, but is \"" + form
					                     + "\"" );
				discretisationOptions.contentMomentQuadtree = form == "quadtree";
			}

			// [discretisation.cut]: the exact cut rule's orders, depth and
			// tolerance, each absent for derived (meq::CutPlasmaEdge). Ranges
			// that are the rule's own -- m above 16, a Gauss count it cannot
			// build at this degree -- are the solver's to refuse, with its
			// message.
			Table cut( discretisation, "cut", sourceName, false );
			cut.rejectUnknownKeys( { "InterfaceOrder", "VolumeDegree", "MaximumDepth", "InterfaceTolerance",
			                         "OrderLadder" } );
			if ( cut.has( "OrderLadder" ) )
				discretisationOptions.cutOrderLadder = cut.getBooleanOr( "OrderLadder", true );
			if ( cut.has( "InterfaceOrder" ) )
			{
				discretisationOptions.cutInterfaceOrder = cut.getInteger( "InterfaceOrder" );
				if ( *discretisationOptions.cutInterfaceOrder < 1 )
					cut.fail( "InterfaceOrder", "is the interface element's order m, at least 1" );
			}
			if ( cut.has( "VolumeDegree" ) )
			{
				discretisationOptions.cutVolumeDegree = cut.getInteger( "VolumeDegree" );
				if ( *discretisationOptions.cutVolumeDegree < 0 )
					cut.fail( "VolumeDegree", "is the degree the volume rules integrate exactly, and must not be negative" );
			}
			if ( cut.has( "MaximumDepth" ) )
			{
				discretisationOptions.cutMaximumDepth = cut.getInteger( "MaximumDepth" );
				if ( *discretisationOptions.cutMaximumDepth < 0 )
					cut.fail( "MaximumDepth", "is the subdivision depth, and must not be negative" );
			}
			if ( cut.has( "InterfaceTolerance" ) )
			{
				discretisationOptions.cutInterfaceTolerance = cut.getFloat( "InterfaceTolerance" );
				if ( !( *discretisationOptions.cutInterfaceTolerance > 0.0 ) )
					cut.fail( "InterfaceTolerance", "is R5's distance in reference length, and must be positive "
					          "(inf switches R5 off)" );
			}
		}

		// [boundary]
		{
			Table boundary( document, "boundary", sourceName, false );
			boundary.rejectUnknownKeys( { "Type", "shape", "limiter", "electrode", "xpoint", "exterior" } );

			boundaryOptions.type = toBoundaryDataType( boundary, boundary.getStringOr( "Type", "zero" ) );

			if ( boundaryOptions.type == BoundaryDataType::Exact && sourceOptions.type == SourceType::MHD )
				boundary.fail( "Type", "\"exact\" needs a source with a known exact solution; the \"mhd\" source has none" );
			// THE VACUUM GAUGE READS THE VACUUM AS psi_c WITH A ZERO REMAINDER,
			// which non-zero data on Gamma would make false.
			if ( boundaryOptions.type != BoundaryDataType::Zero && sourceOptions.type == SourceType::Rotating
			     && sourceOptions.getRotating().gauge == RotatingGaugeType::VacuumMidplane )
				boundary.fail( "Type", "is not \"zero\", and [source] Gauge = \"vacuum-midplane\" reads the vacuum as the subtracted conductors' field with a ZERO remainder, which data on Gamma would contradict" );

			// [boundary.shape]
			{
				Table shape( boundary, "shape", sourceName, false );
				shape.rejectUnknownKeys( { "Type", "R0", "Z0", "MinorRadius", "Elongation",
				                           "Triangularity", "Squareness",
				                           "CosCoefficients", "SinCoefficients" } );

				ShapeConfig & s = boundaryOptions.shape;
				s.type = toShapeType( shape, shape.getStringOr( "Type", "none" ) );

				if ( s.type != ShapeType::None )
				{
					s.majorRadius = shape.getFloat( "R0" );
					s.centreHeight = shape.getFloatOr( "Z0", 0.0 );
					s.minorRadius = shape.getFloat( "MinorRadius" );
					s.elongation = shape.getFloatOr( "Elongation", 1.0 );
				}

				// Refuse the keys of the other shape rather than ignore them. A
				// Triangularity sitting unread under Type = "mxh" is a config that
				// says one thing and does another, which is exactly the class of
				// silent wrong answer this file's asFloat() note is about.
				if ( s.type == ShapeType::Miller )
				{
					s.triangularity = shape.getFloatOr( "Triangularity", 0.0 );
					s.squareness = shape.getFloatOr( "Squareness", 0.0 );
					if ( shape.has( "CosCoefficients" ) || shape.has( "SinCoefficients" ) )
						shape.fail( "Type", "\"miller\" takes Triangularity and Squareness, not harmonic coefficients; use \"mxh\" for those" );
				}
				else if ( s.type == ShapeType::Mxh )
				{
					s.cosCoefficients = shape.getFloatArrayOr( "CosCoefficients" );
					s.sinCoefficients = shape.getFloatArrayOr( "SinCoefficients" );
					if ( shape.has( "Triangularity" ) || shape.has( "Squareness" ) )
						shape.fail( "Type", "\"mxh\" takes CosCoefficients and SinCoefficients, not Triangularity or Squareness; those are \"miller\" spellings" );
					if ( s.cosCoefficients.empty() && s.sinCoefficients.empty() )
						shape.fail( "Type", "\"mxh\" was given no harmonics at all, which describes an ellipse; say Type = \"miller\" with Triangularity = 0 if that is what is meant" );
				}
			}

			// [boundary.limiter] -- what pins psi_bnd, FB-3: a prescribed
			// contact, or the meshed limiter surface to find one on.
			{
				Table limiter( boundary, "limiter", sourceName, false );
				limiter.rejectUnknownKeys( { "R", "Z", "SurfaceAttribute" } );

				LimiterConfig & l = boundaryOptions.limiter;
				bool const pointGiven = limiter.has( "R" ) || limiter.has( "Z" );
				bool const surfaceGiven = limiter.has( "SurfaceAttribute" );

				// THE POINT AND THE CURVE ARE ALTERNATIVES. Both converge, and
				// to equilibria that differ by the O( h ) a prescribed contact
				// costs -- so a precedence rule here would decide which answer
				// the run reports on the strength of key order. Refuse instead.
				if ( pointGiven && surfaceGiven )
					limiter.fail( "SurfaceAttribute", "a limiter is a point OR a curve, not both: [boundary.limiter] SurfaceAttribute finds the contact on the meshed limiter surface, while R and Z prescribe it. Remove one" );

				l.given = pointGiven || surfaceGiven;
				if ( surfaceGiven )
				{
					l.surfaceAttribute = limiter.getInteger( "SurfaceAttribute" );
					if ( l.surfaceAttribute <= 0 )
						limiter.fail( "SurfaceAttribute", "the limiter region's element attribute must be positive; MFEM numbers attributes from 1, and tools/mesh/halfdisc.py --limiter writes the enclosed region as 20" );

					// WHERE THE MESH IS THIS FILE'S OWN BUILD PRODUCT, THE
					// ATTRIBUTE IS KNOWN AND CAN BE CHECKED. Without this the
					// mistake is found at the solve, where the symptom is
					// "psi_bnd = max psi_h over the empty set" -- an attribute
					// no element carries -- rather than a key that is wrong.
					if ( meshOptions.generate.given )
					{
						if ( !meshOptions.generate.limiterGiven )
							limiter.fail( "SurfaceAttribute", "[mesh.generate] makes this mesh and was not asked for a limiter, so no element will carry this attribute; give [mesh.generate] LimiterR, LimiterZ and LimiterRadius, or pin the contact with [boundary.limiter] R and Z" );
						if ( l.surfaceAttribute != generatedLimiterAttribute )
							limiter.fail( "SurfaceAttribute", "[mesh.generate] writes the limiter's interior as attribute "
							              + std::to_string( generatedLimiterAttribute ) + ", so that is what this must be" );
					}
				}
				if ( pointGiven )
				{
					// BOTH OR NEITHER. A limiter given only its height sits at
					// R = 0, which is the axis; honouring that would pin psi_bnd
					// on the one part of the boundary that is not a limiter.
					l.radius = limiter.getFloat( "R" );
					l.z = limiter.getFloat( "Z" );

					if ( !( l.radius > 0.0 ) )
						limiter.fail( "R", "the limiter contact must be at R > 0; the axis is not a limiter, and the operator's 1/R is not integrable there" );
				}
				// psi_bnd is read ONLY through Psi, so without a normalisation
				// this is an unknown nothing consumes -- a file that would
				// converge, at full order, to an equilibrium it did not
				// describe. Reported against whichever key the file actually
				// used: naming "R" on a file that wrote SurfaceAttribute would
				// point at a key that is not there.
				if ( l.given && !sourceOptions.isNormalised() )
					limiter.fail( surfaceGiven ? "SurfaceAttribute" : "R",
					              "a limiter pins psi_bnd, which only enters through the normalised flux; set [source] Normalised = true or remove [boundary.limiter]" );

				// A MIRROR'S OUTER LABEL IS THIS POINT. The box is posed between
				// two labels read at prescribed points, and a contact FOUND on a
				// limiter surface is a maximum over a curve -- a tokamak's
				// question, with no meaning on a negative span.
				if ( sourceOptions.supportIsBox() )
				{
					if ( surfaceGiven )
						limiter.fail( "SurfaceAttribute", "[source] SupportShape = \"box\" reads the outer label at a PRESCRIBED point; give [boundary.limiter] R and Z instead of a surface" );
					if ( !pointGiven )
						limiter.fail( "R", "is required with [source] SupportShape = \"box\": the box lies between two labels at prescribed points, [boundary.electrode] R, Z the inner and [boundary.limiter] R, Z the outer" );
				}

				// THE TWO LABELS AT ONE POINT make the span identically zero, and
				// Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd ) is then undefined
				// everywhere. Here a tokamak's [source.axis]; the electrode's
				// twin of this check is below, where the electrode is read.
				if ( pointGiven && sourceOptions.axisPoint.given
				     && l.radius == sourceOptions.axisPoint.radius
				     && l.z == sourceOptions.axisPoint.z )
					limiter.fail( "R", "is the same point as [source.axis], so psi_ax and psi_bnd are the same flux and the normalised flux is undefined; the two labels must be different points" );
			}

			/*
			 * [boundary.electrode] -- A MIRROR'S INNER LABEL, psi_inner, AT ITS
			 * LIMITING ELECTRODE. The twin of [boundary.limiter] R, Z for the
			 * outer label, and the same row underneath as [source.axis]: the
			 * solver's AxisConstraint::PrescribedPoint, filled into
			 * SourceConfig::axisPoint so that there is one record of where the
			 * inner label is read.
			 *
			 * UNDER [boundary] BECAUSE IT IS THE MACHINE. Where the electrode
			 * is decides psi_inner; the label floats with the solve, and its
			 * starting value is the starting state's flux there, which is why
			 * [source] PsiAxis is refused beside it.
			 */
			{
				Table electrode( boundary, "electrode", sourceName, false );
				electrode.rejectUnknownKeys( { "R", "Z" } );
				bool const pointGiven = electrode.has( "R" ) || electrode.has( "Z" );

				if ( pointGiven && !sourceOptions.supportIsBox() )
					electrode.fail( "R", "is a mirror's inner label and is read only beside [source] SupportShape = \"box\". A tokamak's inner label is its magnetic axis, located by the solve or pinned with [source.axis]" );

				if ( sourceOptions.supportIsBox() )
				{
					if ( !pointGiven )
						electrode.fail( "R", "is required with [source] SupportShape = \"box\": the box lies between two labels at prescribed points, and the inner one, psi_inner, is the flux at the limiting electrode. Give [boundary.electrode] R and Z" );

					// BOTH OR NEITHER, on [boundary.limiter]'s precedent: a point
					// given only its height sits on R = 0, where psi = 0 by
					// construction.
					AxisPointConfig & point = sourceOptions.axisPoint;
					point.radius = electrode.getFloat( "R" );
					point.z = electrode.getFloat( "Z" );
					point.given = true;

					if ( !( point.radius > 0.0 ) || !std::isfinite( point.radius ) )
						electrode.fail( "R", "the electrode must be at a finite R > 0: psi( 0, z ) = 0 exactly, so a label on the symmetry axis would pin psi_inner to zero whatever the plasma does" );
					if ( !std::isfinite( point.z ) )
						electrode.fail( "Z", "must be finite" );

					// THE TWO LABELS AT ONE POINT make the span identically zero,
					// and Psi = ( psi - psi_bnd )/( psi_inner - psi_bnd ) is then
					// undefined everywhere.
					LimiterConfig const & l = boundaryOptions.limiter;
					if ( point.radius == l.radius && point.z == l.z )
						electrode.fail( "R", "is the same point as [boundary.limiter], so psi_inner and psi_bnd are the same flux and the normalised flux is undefined; the two labels must be different points" );
				}
			}

			// [boundary.xpoint] -- psi_bnd at an X-POINT THAT IS ITSELF TWO
			// UNKNOWNS, XP-3. The block above prescribes the point; this one
			// seeds it and lets the Newton move it.
			{
				Table xpoint( boundary, "xpoint", sourceName, false );
				xpoint.rejectUnknownKeys( { "R", "Z" } );

				XPointConfig & x = boundaryOptions.xpoint;
				x.given = xpoint.has( "R" ) || xpoint.has( "Z" );
				if ( x.given )
				{
					// BOTH OR NEITHER, for [boundary.limiter]'s reason: a seed
					// given only its height starts the search on the symmetry
					// axis, where q has near-zeros that sweep() reports as
					// saddles and that no divertor put there.
					x.radius = xpoint.getFloat( "R" );
					x.z = xpoint.getFloat( "Z" );

					if ( !( x.radius > 0.0 ) )
						xpoint.fail( "R", "the X-point seed must be at R > 0; the symmetry axis carries near-zeros of q that are not X-points, and the flux mass ( R q, v ) degenerates there" );

					// BEFORE the limiter pairing below, so that a mirror file
					// is told about its box rather than about the limiter it
					// was required to give.
					if ( sourceOptions.supportIsBox() )
						xpoint.fail( "R", "[source] SupportShape = \"box\" reads psi_bnd at the prescribed point [boundary.limiter] R, Z, and a mirror's outer label is not a separatrix; remove [boundary.xpoint]" );

					// ALL THREE ROUTES PIN ONE UNKNOWN. GradShafranovSolver
					// refuses the combination too, but arriving there would
					// name a method rather than the two blocks a file wrote.
					if ( boundaryOptions.limiter.given )
						xpoint.fail( "R", "[boundary.limiter] and [boundary.xpoint] both pin psi_bnd and are alternatives: the limiter PRESCRIBES the bounding point, which is right for a material limiter, and the X-point is an UNKNOWN the Newton moves. Remove one" );

					// psi_bnd is read ONLY through Psi, exactly as for a
					// limiter: without a normalisation this solves two extra
					// unknowns and a constraint nothing consumes.
					if ( !sourceOptions.isNormalised() )
						xpoint.fail( "R", "an X-point pins psi_bnd, which only enters through the normalised flux; set [source] Normalised = true or remove [boundary.xpoint]" );
				}
			}

			// THE FLUX PIN NEEDS AN EDGE THAT DOES NOT MOVE. Beside a limiter
			// or an X-point psi_bnd is an unknown, and the delivered flux
			// integrates g( 0 ) = R0B0 != 0 up to the edge it moves, so it jumps
			// as quadrature points cross it (meq::SafetyFactorEquilibrium).
			if ( auto const *mhd = std::get_if<MHDParameters>( &sourceOptions.parameters );
			     mhd && mhd->toroidalFlux != 0.0
			     && ( boundaryOptions.limiter.given || boundaryOptions.limiter.surfaceAttribute > 0
			          || boundaryOptions.xpoint.given ) )
				boundary.fail( boundaryOptions.xpoint.given ? "xpoint" : "limiter",
					"frees psi_bnd, and [source] ToroidalFlux is refused beside a free plasma edge: the "
					"delivered flux integrates g( 0 ) != 0 up to an edge that moves, so it is not "
					"differentiable in the state. Pin R0B0 or PlasmaCurrent instead" );

			// A FOLLOWING TAU BESIDE THE CUT RULE AND THE X-POINT BORDER IS NOT
			// BUILT: its face term reads each element by its own level set, and
			// the cut rule reads the X-point's patch by its dividing line
			// (GradShafranovSolver::setTauFollowsReaction()). Without the key
			// the run takes a fixed tau there.
			if ( boundaryOptions.xpoint.given && discretisationOptions.cutRule
			     && discretisationOptions.tauFollowsReaction > 0.0 )
				boundary.fail( "xpoint", "beside the exact cut rule ([discretisation] CutRule) takes a fixed tau, "
				               "and the file sets [discretisation] TauFollowsReaction: the following tau's face "
				               "term reads each element by its own level set, and the cut rule reads the "
				               "X-point's patch by its dividing line, which that term does not "
				               "(EDGE-NEWTON-PLAN.md section 1.6). Remove TauFollowsReaction, or set CutRule = false" );

			// [boundary.exterior] -- the exact exterior DtN, FB-5, and what
			// makes a run FREE boundary.
			{
				Table exterior( boundary, "exterior", sourceName, false );
				exterior.rejectUnknownKeys( { "Radius", "CentreZ", "Modes" } );

				ExteriorConfig & e = boundaryOptions.exterior;
				e.given = exterior.has( "Radius" ) || exterior.has( "Modes" )
				          || exterior.has( "CentreZ" );
				if ( e.given )
				{
					e.radius = exterior.getFloat( "Radius" );
					e.centreZ = exterior.getFloatOr( "CentreZ", 0.0 );
					e.modes = exterior.getIntegerOr( "Modes", 4 );

					if ( !( e.radius > 0.0 ) )
						exterior.fail( "Radius", "the artificial boundary's radius must be positive" );
					if ( e.modes < 1 )
						exterior.fail( "Modes", "at least one Gegenbauer mode is needed; the exterior map is diagonal, so this is a truncation and not a discretisation" );

					// ALTERNATIVES, NOT LAYERS. This block defines Gamma as a
					// semicircle centred on the axis; [boundary.shape] defines
					// it as a closed MXH surface that may not reach R = 0. A
					// file naming both has described two different curves and
					// silently taking one is how a run ends up solving on a
					// domain nobody asked for.
					if ( boundaryOptions.shape.type != ShapeType::None )
						exterior.fail( "Radius", "[boundary.exterior] defines Gamma as a semicircle about the axis and [boundary.shape] defines it as a closed surface; they are alternatives, so remove one" );

					// The exterior is a VACUUM: psi -> 0 at infinity is what the
					// decaying modes represent. A datum of "exact" on Gamma
					// would impose a second, contradictory condition there.
					if ( boundaryOptions.type != BoundaryDataType::Zero )
						exterior.fail( "Radius", "[boundary] Type must be \"zero\" with an exterior coupling: Gamma carries the transmission condition, not a prescribed datum" );

					// TWO SEMICIRCLES, AND GAMMA IS THE INNER ONE. It is
					// tempting to read [mesh.generate] Radius and this one as
					// the same number and they are not: the generated arc is
					// the BACKGROUND mesh's outer edge, and D_h is cut FROM
					// that mesh as the elements inside Gamma, with the band
					// between the resulting staircase and Gamma bridged by the
					// Cockburn-Solano transfer. So Gamma has to fit STRICTLY
					// inside the disc, which is what the driver checks against
					// the loaded mesh's bounding box -- and what can be
					// checked here, before gmsh has run at all, whenever the
					// disc is this file's own build product.
					if ( meshOptions.generate.given
					     && std::abs( e.centreZ ) + e.radius >= meshOptions.generate.radius )
						exterior.fail( "Radius", "Gamma must fit strictly inside the generated disc, and [mesh.generate] Radius = "
						               + std::to_string( meshOptions.generate.radius )
						               + " does not leave room for it: D_h is CUT FROM that mesh, so the arc gmsh draws is the background's outer edge and not Gamma. Give the generator the larger radius" );
				}
			}
		}

		// [inverse] -- the targets that determine the Free currents.
		//
		// READ AFTER [[coils]] AND [boundary], because both refusals that
		// matter are pairings with them: a Free current and a target come
		// together or not at all, and Track = true pins the X-point that
		// [boundary.xpoint] makes an unknown.
		{
			Table inverse( document, "inverse", sourceName, false );
			inverse.rejectUnknownKeys( { "Gamma", "isoflux", "xpoint" } );
			InverseConfig & v = inverseOptions;
			v.given = inverse.isPresent() && !inverse.isEmpty();

			v.gamma = inverse.getFloatOr( "Gamma", 0.0 );
			if ( !( v.gamma >= 0.0 ) || !std::isfinite( v.gamma ) )
				inverse.fail( "Gamma", "must be finite and non-negative: it is the weight on the step in each free current, in flux per ampere, and zero is no regularisation" );

			for ( Table const & one : inverse.getTableArrayOr( "isoflux" ) )
			{
				one.rejectUnknownKeys( { "R1", "Z1", "R2", "Z2" } );
				IsofluxTargetConfig t;
				t.r1 = one.getFloat( "R1" );
				t.z1 = one.getFloat( "Z1" );
				t.r2 = one.getFloat( "R2" );
				t.z2 = one.getFloat( "Z2" );
				if ( !std::isfinite( t.r1 ) || !std::isfinite( t.z1 )
				     || !std::isfinite( t.r2 ) || !std::isfinite( t.z2 ) )
					one.fail( "R1", "every coordinate must be finite" );
				if ( t.r1 == t.r2 && t.z1 == t.z2 )
					one.fail( "R2", "the two points coincide, so the row is identically zero and constrains nothing" );
				v.isoflux.push_back( t );
			}

			int tracked = 0;
			for ( Table const & one : inverse.getTableArrayOr( "xpoint" ) )
			{
				one.rejectUnknownKeys( { "R", "Z", "Track" } );
				XPointTargetConfig t;
				t.radius = one.getFloat( "R" );
				t.z = one.getFloat( "Z" );
				t.track = one.getBooleanOr( "Track", true );
				if ( !( t.radius > 0.0 ) || !std::isfinite( t.radius ) || !std::isfinite( t.z ) )
					one.fail( "R", "the target must be finite and at R > 0: the symmetry axis carries near-zeros of q that are not X-points" );
				if ( t.track && !boundaryOptions.xpoint.given )
					one.fail( "Track", "Track = true pins the X-point the solve TRACKS, and there is none without [boundary.xpoint]; give one, or Track = false to ask for a critical point at this place without tracking it" );
				if ( t.track && ++tracked > 1 )
					one.fail( "Track", "a second tracked X-point target pins the same two unknowns somewhere else; a solve tracks one X-point" );
				v.xpoint.push_back( t );
			}

			if ( v.given && v.rowCount() == 0 )
				inverse.fail( "isoflux", "[inverse] names no target: give [[inverse.isoflux]] or [[inverse.xpoint]] blocks, which are what determine the Free currents" );
			if ( v.given && !sourceOptions.isNormalised() )
				inverse.fail( v.isoflux.empty() ? "xpoint" : "isoflux", "an inverse solve's currents are border unknowns of the bordered Newton, which runs only on a normalised source; set [source] Normalised = true" );
			if ( v.given && sourceOptions.supportIsBox() )
				inverse.fail( v.isoflux.empty() ? "xpoint" : "isoflux", "an inverse solve has not been measured on a [source] SupportShape = \"box\" plasma -- a mirror -- and its targets are posed on a tokamak's separatrix; remove [inverse]" );
			if ( v.given && conductorOptions.subtracts() )
				inverse.fail( v.isoflux.empty() ? "xpoint" : "isoflux", "free currents are solved for MESHED conductors only: under [conductors] Model = \"subtracted\" or \"filament\" a current also enters the analytic conductor field, which the inverse border's column does not measure" );
			if ( v.given && !coilOptions.anyFree() )
				inverse.fail( v.isoflux.empty() ? "xpoint" : "isoflux", "there are targets and no Free current to meet them: mark a [[coils]] or [[circuits]] block Free = true, or remove [inverse]" );
			if ( !v.given && coilOptions.anyFree() )
			{
				std::string where;
				for ( std::size_t i = 0; i < coilOptions.coils.size() && where.empty(); ++i )
					if ( coilOptions.coils[ i ].free )
						where = "coils[" + std::to_string( i ) + "].Free";
				for ( std::size_t c = 0; c < coilOptions.circuits.size() && where.empty(); ++c )
					if ( coilOptions.circuits[ c ].free )
						where = "circuits[" + std::to_string( c ) + "].Free";
				throw ConfigError( sourceName, where, "makes a current an unknown and nothing determines it: an inverse solve needs targets, so add an [inverse] table with [[inverse.isoflux]] or [[inverse.xpoint]] blocks, or remove Free to solve with the given Current as data" );
			}
		}

		// [solver]
		{
			Table solver( document, "solver", sourceName, false );
			solver.rejectUnknownKeys( { "PicardSweeps", "PicardBlend", "BorderRegularisation",
			                            "BorderCollinearityRegularisation", "TopologyRetry",
			                            "UpDownSymmetry",
			                            "NewtonMaxIterations", "NewtonRelativeTolerance", "NewtonAbsoluteTolerance",
			                            "PlasmaSupportSweeps", "XPointMeritWeight", "LineSearchMerit",
			                            "CurrentContinuationStart", "CurrentContinuationGrowth",
			                            "CurrentContinuationRetries", "AssemblyMode",
			                            "LocalFactorMode", "TraceAssemblyMode", "TraceSolver", "TraceSolverReproducible",
			                            "TraceSolverThreads",
			                            "LinearMaxIterations", "LinearTolerance",
			                            "CompensatedResidual", "CompensatedAssembly" } );

			solverOptions.newtonMaxIterations = solver.getIntegerOr( "NewtonMaxIterations", solverOptions.newtonMaxIterations );
			solverOptions.newtonRelativeTolerance = solver.getFloatOr( "NewtonRelativeTolerance", solverOptions.newtonRelativeTolerance );
			solverOptions.newtonAbsoluteTolerance = solver.getFloatOr( "NewtonAbsoluteTolerance", solverOptions.newtonAbsoluteTolerance );
			solverOptions.newtonToleranceGiven = solver.has( "NewtonRelativeTolerance" ) || solver.has( "NewtonAbsoluteTolerance" );
			if ( solver.has( "CompensatedResidual" ) )
				solverOptions.compensatedResidual = solver.getBooleanOr( "CompensatedResidual", false );
			if ( solver.has( "CompensatedAssembly" ) )
				solverOptions.compensatedAssembly = solver.getBooleanOr( "CompensatedAssembly", false );
			refuseIterativeSolverKeys( solver );

			/*
			 * THE REMOVED KEYS, REFUSED BY NAME (EDGE-NEWTON-PLAN.md section 9):
			 * a file that still sets one asked for a stage the driver no longer
			 * has, and reading it silently would answer a different question.
			 */
			if ( solver.has( "PlasmaSupportSweeps" ) )
				solver.fail( "PlasmaSupportSweeps", "is removed: the plasma support is no longer frozen within a solve and re-decided between sweeps. The bordered Newton carries the moving edge's derivative on the exact cut rule ([discretisation] CutRule, the default beside a confined normalised source) and re-decides the support at every residual, one loop to convergence, holding a decision that cycles (EDGE-NEWTON-PLAN.md, CE-5). Remove the key" );
			if ( solver.has( "PicardSweeps" ) )
				solver.fail( "PicardSweeps", "is removed: the Picard pre-stage on the normalisation is gone, and the bordered Newton starts from the initial guess. A diverted run on the cut rule chooses its branch on the X-point element alone before the configured patch (EDGE-NEWTON-PLAN.md, CE-5); a different linearisation per step is meq::LinearisationPolicy's, in the library. Remove the key" );
			if ( solver.has( "PicardBlend" ) )
				solver.fail( "PicardBlend", "under-relaxed the removed Picard pre-stage ([solver] PicardSweeps), which the driver no longer has (EDGE-NEWTON-PLAN.md, CE-5). Remove the key" );

			/*
			 * `XPointMeritWeight` -- HOW HEAVILY XP-3's TWO ROWS COUNT IN THE
			 * LINE SEARCH, and NOT in the equation. The border still solves
			 * q_r = q_z = 0 either way, so this may change how many iterations
			 * a solve costs and must not change what it converges to.
			 *
			 * Refused without an X-point border, for the reason every other key
			 * here is: a weight on rows that do not exist is a number nothing
			 * will read, which is the accepted-and-ignored failure this schema
			 * refuses everywhere.
			 */
			solverOptions.borderRegularisation = solver.getFloatOr( "BorderRegularisation", solverOptions.borderRegularisation );
			if ( !( solverOptions.borderRegularisation >= 0.0 ) )
				solver.fail( "BorderRegularisation", "must be finite and non-negative; zero is off and leaves the border solve bit-identical" );
			solverOptions.borderCollinearityRegularisation = solver.getFloatOr( "BorderCollinearityRegularisation", solverOptions.borderCollinearityRegularisation );
			if ( !( solverOptions.borderCollinearityRegularisation >= 0.0 ) )
				solver.fail( "BorderCollinearityRegularisation", "must be finite and non-negative; zero leaves the plain Levenberg form" );
			if ( solverOptions.borderCollinearityRegularisation > 0.0
			     && !( solverOptions.borderRegularisation > 0.0 ) )
				solver.fail( "BorderCollinearityRegularisation", "weights a penalty that multiplies BorderRegularisation's lambda, so it does nothing on its own: set BorderRegularisation as well, or remove this key" );
			solverOptions.topologyRetry = solver.getIntegerOr( "TopologyRetry", solverOptions.topologyRetry );
			solverOptions.upDownSymmetry = solver.getBooleanOr( "UpDownSymmetry", solverOptions.upDownSymmetry );
			/*
			 * AND IT IS REFUSED ON A GENERATED MESH THAT IS NOT SYMMETRIC,
			 * BECAUSE THE ALTERNATIVE IS A THROW A LONG WAY IN.
			 *
			 * buildMirrorMaps() runs inside the bordered Newton driver and not
			 * in prepare(), so the refusal arrives after the mesh, the spaces,
			 * the assembly and the guess -- measured, past 150 s on MAST-U at
			 * k = 2. Where the file also says HOW the mesh is made, MEQ knows
			 * at parse time that the answer will be no.
			 *
			 * ONLY WHERE [mesh.generate] IS PRESENT. A mesh somebody else made
			 * may be symmetric and this parser cannot read it, so a bare
			 * [mesh] File is left alone and finds out the old way.
			 */
			if ( solverOptions.upDownSymmetry && meshOptions.generate.given
			     && !meshOptions.generate.symmetric )
				solver.fail( "UpDownSymmetry", "averages every dof with the dof at its own reflection, so it needs a mirror-symmetric MESH -- and gmsh's triangulation of a symmetric geometry is not symmetric, it picks a diagonal and picks freely. This file generates its mesh, so say [mesh.generate] Symmetric = true, which meshes z >= 0 and reflects it" );
			if ( solverOptions.topologyRetry < 0 )
				solver.fail( "TopologyRetry", "cannot be negative; zero is off" );
			solverOptions.xPointMeritWeight = solver.getFloatOr( "XPointMeritWeight", solverOptions.xPointMeritWeight );
			if ( !( solverOptions.xPointMeritWeight > 0.0 ) )
				solver.fail( "XPointMeritWeight", "must be positive: it multiplies the length R h that converts q into a flux, and zero or negative would make the X-point rows count for nothing or against themselves in the merit" );
			/*
			 * `LineSearchMerit` -- WHAT THE ARMIJO BACKTRACKING COMPARES, and
			 * not what is solved or when it stops. `augmented` is the field
			 * residual plus every weighted border constraint, which is what MEQ
			 * has always used; `field` is `|| R ||` alone, which is the only
			 * part of it the Newton step LINEARISES.
			 */
			{
				std::string const merit =
					solver.getStringOr( "LineSearchMerit", "augmented" );
				if ( merit == "augmented" )
					solverOptions.lineSearchMerit = LineSearchMeritChoice::Augmented;
				else if ( merit == "field" )
					solverOptions.lineSearchMerit = LineSearchMeritChoice::Field;
				else
					solver.fail( "LineSearchMerit", "must be \"augmented\" or \"field\"" );
			}

			/*
			 * THE X-POINT BORDER'S OWN CONTROLS, WHICH THE DRIVER SETS ONLY
			 * BESIDE THAT BORDER -- so on a mirror, which has no X-point and
			 * refuses [boundary.xpoint], each would be accepted and ignored.
			 */
			if ( conductorOptions.upDownSymmetric && !sourceOptions.supportIsBox() )
				Table( document, "conductors", sourceName, false )
					.fail( "UpDownSymmetric", "makes a box mirror's field lines their own image about z = 0, and this run has none: its [source] has no SupportShape = \"box\", so the key would be read and do nothing. Remove it" );
			if ( sourceOptions.supportIsBox() )
			{
				if ( solverOptions.upDownSymmetry )
					solver.fail( "UpDownSymmetry", "is applied with the X-point border, and a [source] SupportShape = \"box\" run has none, so the key would be read and do nothing. Remove it" );
				if ( solverOptions.topologyRetry > 0 )
					solver.fail( "TopologyRetry", "is applied with the X-point border, and a [source] SupportShape = \"box\" run has none, so the key would be read and do nothing. Remove it" );
				if ( solverOptions.borderRegularisation > 0.0 )
					solver.fail( "BorderRegularisation", "is applied with the X-point border, and a [source] SupportShape = \"box\" run has none, so the key would be read and do nothing. Remove it" );
			}

			/*
			 * THE COLD SOLVE'S CONTINUATION IN THE CURRENT (EDGE-NEWTON-PLAN.md
			 * section 9). Read only beside a prescribed [source] PlasmaCurrent,
			 * which is what it continues in; refused without one, since it would
			 * be read and do nothing.
			 */
			solverOptions.continuationGiven = solver.has( "CurrentContinuationStart" )
			                                  || solver.has( "CurrentContinuationGrowth" )
			                                  || solver.has( "CurrentContinuationRetries" );
			solverOptions.continuationStart = solver.getFloatOr( "CurrentContinuationStart", solverOptions.continuationStart );
			solverOptions.continuationGrowth = solver.getFloatOr( "CurrentContinuationGrowth", solverOptions.continuationGrowth );
			solverOptions.continuationRetries = solver.getIntegerOr( "CurrentContinuationRetries", solverOptions.continuationRetries );
			if ( !( solverOptions.continuationStart > 0.0 && solverOptions.continuationStart <= 1.0 ) )
				solver.fail( "CurrentContinuationStart", "is the fraction of [source] PlasmaCurrent the cold solve starts at, so it must lie in ( 0, 1 ]; 1 asks for the current at once" );
			if ( !( solverOptions.continuationGrowth > 1.0 ) || !std::isfinite( solverOptions.continuationGrowth ) )
				solver.fail( "CurrentContinuationGrowth", "multiplies the current from one continuation stage to the next, so it must be finite and greater than one" );
			if ( solverOptions.continuationRetries < 0 )
				solver.fail( "CurrentContinuationRetries", "counts the cuts a failed continuation stage gets, and cannot be negative; zero fails at the first" );
			for ( char const *key : { "CurrentContinuationStart", "CurrentContinuationGrowth", "CurrentContinuationRetries" } )
				if ( solver.has( key ) && sourceOptions.plasmaCurrent() == 0.0 )
					solver.fail( key, "schedules the cold solve's continuation in [source] PlasmaCurrent, and this file prescribes no current, so the key would be read and do nothing. Remove it" );
				else if ( solver.has( key ) && sourceOptions.supportIsBox() )
					solver.fail( key, "schedules a tokamak's cold continuation in [source] PlasmaCurrent, and a [source] SupportShape = \"box\" run -- a mirror -- solves at its current directly, so the key would be read and do nothing. Remove it" );

			if ( solver.has( "XPointMeritWeight" ) && !boundaryOptions.xpoint.given )
				solver.fail( "XPointMeritWeight", "weights the X-point rows of the bordered Newton, and this file has no [boundary.xpoint] for them to weight" );
			// AssemblyMode and TraceSolver. Both are performance keys and
			// neither may change the answer, which is why they can be exposed at
			// all: the two assembly modes are bit-identical and the three trace
			// solvers agree to 1e-14.
			//
			// The spellings are lower case, as every other Type key in this file
			// is, and the values are compared literally -- there is no
			// case-folding anywhere in Config, so "Threaded" is a fault and says
			// so rather than being quietly accepted.
			//
			// AVAILABILITY IS NOT CHECKED HERE, and that is the MFEM-free rule
			// rather than an omission: whether this build has OpenMP, or
			// PARDISO, or cuDSS is a question about the linked library, and this
			// translation unit is one CI compiles without it. src/meq/Run.cpp asks
			// GradShafranovSolver::assemblyModeAvailable() and
			// traceSolverAvailable() and refuses there, with a message naming
			// the build option. So a wrong SPELLING fails at parse and an
			// unavailable CHOICE fails at startup -- two different faults with
			// two different messages.
			{
				solverOptions.assemblyModeWasGiven = solver.has( "AssemblyMode" );
				std::string const mode = solver.getStringOr( "AssemblyMode", "threaded" );
				if ( mode == "serial" )
					solverOptions.assemblyMode = AssemblyModeType::Serial;
				else if ( mode == "threaded" )
					solverOptions.assemblyMode = AssemblyModeType::Threaded;
				else if ( mode == "batched" )
					solverOptions.assemblyMode = AssemblyModeType::Batched;
				else
					solver.fail( "AssemblyMode", "must be one of serial, threaded, batched, but is \""
					             + mode + "\"" );

				// THE OTHER TWO BATCHED AXES, AS SEPARATE KEYS. They have
				// different preconditions, different measured host costs, and
				// -- for the trace one -- different bit-exactness, so one key
				// covering all three would make a regression unattributable.
				solverOptions.localFactorModeWasGiven = solver.has( "LocalFactorMode" );
				std::string const local = solver.getStringOr( "LocalFactorMode", "serial" );
				if ( local == "serial" )
					solverOptions.localFactorMode = LocalFactorModeType::Serial;
				else if ( local == "batched" )
					solverOptions.localFactorMode = LocalFactorModeType::Batched;
				else
					solver.fail( "LocalFactorMode", "must be one of serial, batched, but is \""
					             + local + "\"" );

				std::string const traceAsm = solver.getStringOr( "TraceAssemblyMode", "batched" );
				if ( traceAsm == "serial" )
					solverOptions.traceAssemblyMode = TraceAssemblyModeType::Serial;
				else if ( traceAsm == "batched" )
					solverOptions.traceAssemblyMode = TraceAssemblyModeType::Batched;
				else
					solver.fail( "TraceAssemblyMode", "must be one of serial, batched, but is \""
					             + traceAsm + "\"" );

				solverOptions.traceSolverWasGiven = solver.has( "TraceSolver" );
				std::string const trace = solver.getStringOr( "TraceSolver", "pardiso" );
				if ( trace == "umfpack" )
					solverOptions.traceSolver = TraceSolverType::UMFPack;
				else if ( trace == "pardiso" )
					solverOptions.traceSolver = TraceSolverType::Pardiso;
				else if ( trace == "cudss" )
					solverOptions.traceSolver = TraceSolverType::cuDSS;
				else
					solver.fail( "TraceSolver", "must be one of umfpack, pardiso, cudss, "
					             "but is \"" + trace + "\"" );
			}
			// TraceSolverThreads: MKL's threads for PARDISO's own calls,
			// "openmp" (the run's OpenMP budget) or a count, 0 for MKL's own.
			// Reproducibility is TraceSolverReproducible's, not this key's.
			if ( solver.holdsString( "TraceSolverThreads" ) )
			{
				if ( solver.getString( "TraceSolverThreads" ) != "openmp" )
					solver.fail( "TraceSolverThreads", "is \"openmp\" (the run's OpenMP threads), 0 for MKL's "
					             "inherited count, or a count N > 0, not \"" + solver.getString( "TraceSolverThreads" )
					             + "\". The same bits at every thread count is TraceSolverReproducible = N" );
				solverOptions.traceSolverThreads = -1;
			}
			else if ( solver.has( "TraceSolverThreads" ) )
			{
				solverOptions.traceSolverThreads = solver.getInteger( "TraceSolverThreads" );
				if ( solverOptions.traceSolverThreads < 0 )
					solver.fail( "TraceSolverThreads", "is \"openmp\" (the run's OpenMP threads), 0 for MKL's "
					             "inherited count, or a count N > 0, and cannot be negative. The same bits at every "
					             "thread count is TraceSolverReproducible = N" );
			}
			solverOptions.traceSolverReproducible = solver.getIntegerOr( "TraceSolverReproducible",
			                                                             solverOptions.traceSolverReproducible );
			if ( solverOptions.traceSolverReproducible < 0 )
				solver.fail( "TraceSolverReproducible", "is 0 for off, or the fixed N > 0 PARDISO's reproducible "
				             "mode sums for, and cannot be negative" );

			if ( solverOptions.newtonMaxIterations < 1 )
				solver.fail( "NewtonMaxIterations", "must be at least 1" );
			if ( !( solverOptions.newtonRelativeTolerance > 0.0 ) )
				solver.fail( "NewtonRelativeTolerance", "must be positive" );
			if ( !( solverOptions.newtonAbsoluteTolerance > 0.0 ) )
				solver.fail( "NewtonAbsoluteTolerance", "must be positive" );
		}

		// [output]
		{
			Table output( document, "output", sourceName, false );
			output.rejectUnknownKeys( { "Directory", "Prefix", "GridNR", "GridNZ",
			                            "GridRMin", "GridRMax", "GridZMin", "GridZMax",
			                            "GridFunctions", "VTK",
			                            "FluxSurfaces", "FluxSurfaceCount",
			                            "FluxAngleCount", "FluxInnerCut",
			                            "FluxOuterCut", "MirrorLineCount",
			                            "MirrorNodeCount", "MirrorBandEdge",
			                            "MirrorStatusTolerance", "MirrorBandPsiNodes",
			                            "MirrorBandSigmaNodes", "MirrorBandStartNodes",
			                            "MirrorBandMaxNodes", "MirrorBandWarmStart", "MirrorBandNewtonKrylov",
			                            "MirrorBandKrylovIterations", "MirrorBandPsiBasis",
			                            "MirrorBandPsiEdges" } );

			outputOptions.directory = output.getStringOr( "Directory", outputOptions.directory );
			outputOptions.prefix = output.getStringOr( "Prefix", outputOptions.prefix );
			outputOptions.gridNR = output.getIntegerOr( "GridNR", outputOptions.gridNR );
			outputOptions.gridNZ = output.getIntegerOr( "GridNZ", outputOptions.gridNZ );

			if ( outputOptions.prefix.empty() )
				output.fail( "Prefix", "must not be empty; it is the stem of every output file name" );
			if ( outputOptions.gridNR < 2 )
				output.fail( "GridNR", "must be at least 2: these are grid NODES, so the "
				             "spacing is ( RMax - RMin )/( GridNR - 1 )" );
			if ( outputOptions.gridNZ < 2 )
				output.fail( "GridNZ", "must be at least 2: these are grid NODES, so the "
				             "spacing is ( ZMax - ZMin )/( GridNZ - 1 )" );

			// THE EXTENT, IN PAIRS. One end without the other would leave the
			// grid half the default box and half the author's, which is a
			// box nobody wrote down.
			auto extent = [ &output ]( char const *lowKey, char const *highKey,
			                           double &low, double &high )
			{
				if ( output.has( lowKey ) != output.has( highKey ) )
					output.fail( output.has( lowKey ) ? highKey : lowKey,
					             std::string( "must be given with " )
					             + ( output.has( lowKey ) ? lowKey : highKey )
					             + ": the grid's extent is set as a pair or not at all" );
				if ( !output.has( lowKey ) )
					return;
				low = output.getFloat( lowKey );
				high = output.getFloat( highKey );
				if ( !std::isfinite( low ) )
					output.fail( lowKey, "must be finite" );
				if ( !std::isfinite( high ) )
					output.fail( highKey, "must be finite" );
				if ( !( high > low ) )
					output.fail( highKey, std::string( "must exceed " ) + lowKey
					             + ": the grid's extent must be positive" );
			};
			extent( "GridRMin", "GridRMax", outputOptions.gridRMin, outputOptions.gridRMax );
			extent( "GridZMin", "GridZMax", outputOptions.gridZMin, outputOptions.gridZMax );
			if ( outputOptions.hasGridRadii() && outputOptions.gridRMin < 0.0 )
				output.fail( "GridRMin", "must not be negative: R is the major radius, "
				             "and the solve is the half-plane R >= 0" );

			// The formats beside the .nc; OutputConfig says why both are off.
			outputOptions.gridFunctions =
				output.getBooleanOr( "GridFunctions", outputOptions.gridFunctions );
			outputOptions.vtk = output.getBooleanOr( "VTK", outputOptions.vtk );

			// The ( Psi, theta ) file: stage IN-6. See
			// OutputConfig for why it is off by default and why both ends of
			// the cut are cut.
			outputOptions.fluxSurfaces =
				output.getBooleanOr( "FluxSurfaces", outputOptions.fluxSurfaces );
			outputOptions.fluxSurfaceCount =
				output.getIntegerOr( "FluxSurfaceCount", outputOptions.fluxSurfaceCount );
			outputOptions.fluxAngleCount =
				output.getIntegerOr( "FluxAngleCount", outputOptions.fluxAngleCount );
			outputOptions.fluxInnerCut =
				output.getFloatOr( "FluxInnerCut", outputOptions.fluxInnerCut );
			outputOptions.fluxOuterCut =
				output.getFloatOr( "FluxOuterCut", outputOptions.fluxOuterCut );

			// VALIDATED WHETHER OR NOT THE FILE IS BEING WRITTEN, which is the
			// same stance the grid sizes take: a key that is present is a key
			// the author meant, and refusing it at parse costs milliseconds
			// where refusing it after the solve costs the solve.
			if ( outputOptions.fluxSurfaceCount < 2 )
				output.fail( "FluxSurfaceCount", "must be at least 2: a family with one "
				             "surface has nothing to interpolate between" );
			if ( outputOptions.fluxAngleCount < 3 )
				output.fail( "FluxAngleCount", "must be at least 3: fewer nodes than that "
				             "enclose nothing" );
			if ( !( outputOptions.fluxInnerCut > 0.0 ) )
				output.fail( "FluxInnerCut", "must be greater than zero: Psi_N = 0 is the "
				             "magnetic axis, where the surface is a point and the geometry "
				             "derivative is unbounded" );
			if ( !( outputOptions.fluxOuterCut < 1.0 ) )
				output.fail( "FluxOuterCut", "must be less than one: Psi_N = 1 is the "
				             "plasma boundary, where the surface is the boundary itself and "
				             "1/| grad psi | diverges if it is a separatrix" );
			if ( !( outputOptions.fluxInnerCut < outputOptions.fluxOuterCut ) )
				output.fail( "FluxInnerCut", "must be less than FluxOuterCut; the two are "
				             "the ends of the range of normalised flux the family covers" );

			// A MIRROR'S FILE IS ITS OPEN FIELD LINES (PYTHON-PLAN.md, PY-5),
			// sized by its own four keys; each family's keys beside the other's
			// support would be accepted and ignored, so both are refused.
			outputOptions.mirrorLineCount =
				output.getIntegerOr( "MirrorLineCount", outputOptions.mirrorLineCount );
			outputOptions.mirrorNodeCount =
				output.getIntegerOr( "MirrorNodeCount", outputOptions.mirrorNodeCount );
			outputOptions.mirrorBandPsiNodes =
				output.getIntegerOr( "MirrorBandPsiNodes", outputOptions.mirrorBandPsiNodes );
			outputOptions.mirrorBandSigmaNodes =
				output.getIntegerOr( "MirrorBandSigmaNodes", outputOptions.mirrorBandSigmaNodes );
			outputOptions.mirrorBandStartNodes =
				output.getIntegerOr( "MirrorBandStartNodes", outputOptions.mirrorBandStartNodes );
			outputOptions.mirrorBandMaxNodes =
				output.getIntegerOr( "MirrorBandMaxNodes", outputOptions.mirrorBandMaxNodes );
			outputOptions.mirrorBandWarmStart =
				output.getBooleanOr( "MirrorBandWarmStart", outputOptions.mirrorBandWarmStart );
			outputOptions.mirrorBandNewtonKrylov =
				output.getBooleanOr( "MirrorBandNewtonKrylov", outputOptions.mirrorBandNewtonKrylov );
			outputOptions.mirrorBandKrylovIterations =
				output.getIntegerOr( "MirrorBandKrylovIterations", outputOptions.mirrorBandKrylovIterations );
			{
				std::string const basis = output.getStringOr( "MirrorBandPsiBasis", "chebyshev" );
				if ( basis == "elements" )
					outputOptions.mirrorBandPsiElements = true;
				else if ( basis != "chebyshev" )
					output.fail( "MirrorBandPsiBasis", "must be \"chebyshev\", one domain over the band, or "
					             "\"elements\", elements in psi on the data's kinks (INVERSE-EQUILIBRIUM-PLAN.md, "
					             "*Elements in psi*)" );
			}
			outputOptions.mirrorBandPsiEdges = output.getFloatArrayOr( "MirrorBandPsiEdges" );
			{
				std::vector<double> const &edges = outputOptions.mirrorBandPsiEdges;
				for ( std::size_t i = 0; i < edges.size(); ++i )
					if ( !( edges[ i ] > ( i > 0 ? edges[ i - 1 ] : 0.0 ) && edges[ i ] < 1.0 ) )
						output.fail( "MirrorBandPsiEdges", "must ascend strictly inside ( 0, 1 ): the normalised flux "
						             "of each interior edge of the band's elements, the band's own two edges "
						             "being 0 and 1" );
				if ( !edges.empty() && output.getStringOr( "MirrorBandPsiBasis", "elements" ) != "elements" )
					output.fail( "MirrorBandPsiEdges", "names the edges of elements in psi, and MirrorBandPsiBasis "
					             "asks for one Chebyshev domain. Delete one of the two" );
				if ( !edges.empty() )
					outputOptions.mirrorBandPsiElements = true;
			}
			if ( outputOptions.mirrorBandKrylovIterations < 0 )
				output.fail( "MirrorBandKrylovIterations", "must be 0, which derives GMRES's cap from the band's "
				             "size, or a positive count of GMRES iterations a band Newton step takes before it "
				             "refactorises" );
			if ( outputOptions.mirrorBandStartNodes != 0 && outputOptions.mirrorBandStartNodes < 3 )
				output.fail( "MirrorBandStartNodes", "must be 0, which is 9, or at least 3: the first count of "
				             "the band's counts ladder" );
			if ( outputOptions.mirrorBandMaxNodes != 0 && outputOptions.mirrorBandMaxNodes
			     < ( outputOptions.mirrorBandStartNodes != 0 ? outputOptions.mirrorBandStartNodes : 9 ) )
				output.fail( "MirrorBandMaxNodes", "must be 0, which is 65, or at least the first count "
				             "(MirrorBandStartNodes, 9 by default): it is the ladder's cap, and the cap is "
				             "what stops it short of round-off" );
			for ( char const *key : { "MirrorBandPsiNodes", "MirrorBandSigmaNodes" } )
			{
				int const count = std::string( key ) == "MirrorBandPsiNodes" ? outputOptions.mirrorBandPsiNodes
				                                                             : outputOptions.mirrorBandSigmaNodes;
				if ( count != 0 && count < 3 )
					output.fail( key, "must be 0, which derives it from the band's coefficient tails, or "
					             "at least 3: the band's Chebyshev nodes in that direction" );
			}
			if ( output.has( "MirrorBandEdge" ) )
				output.fail( "MirrorBandEdge", "is not a key: a mirror's band is the whole plasma, psi_N in "
				             "[ 0, 1 ] from the electrode's label to the limiter's, so there is no edge to set "
				             "(MIRROR-BAND-PLAN.md MB-0). Delete the key" );
			outputOptions.mirrorStatusTolerance =
				output.getFloatOr( "MirrorStatusTolerance", outputOptions.mirrorStatusTolerance );
			if ( outputOptions.mirrorLineCount < 0 || outputOptions.mirrorLineCount == 1 )
				output.fail( "MirrorLineCount", "must be 0, which derives it, or at least 2: a "
				             "family of one line has nothing to interpolate between" );
			if ( outputOptions.mirrorNodeCount != 0
			     && ( outputOptions.mirrorNodeCount < 3 || outputOptions.mirrorNodeCount % 2 == 0 ) )
				output.fail( "MirrorNodeCount", "must be 0, which derives it, or odd and at least "
				             "3: the nodes are Chebyshev-Gauss-Lobatto points on each half of the "
				             "line, s in [ -1, 0 ] and [ 0, 1 ], sharing the midplane s = 0" );
			if ( !( outputOptions.mirrorStatusTolerance >= 0.0
			        && outputOptions.mirrorStatusTolerance < 1.0 ) )
				output.fail( "MirrorStatusTolerance", "must be in [ 0, 1 ): it is delta, and a status "
				             "bit is set where a ratio of two field strengths along a line is below "
				             "1 - delta, so 1 or more sets none; 0 reads the bits at each line's B "
				             "fit's own residual" );
			if ( sourceOptions.supportIsBox() )
			{
				for ( char const *key : { "FluxSurfaceCount", "FluxAngleCount", "FluxInnerCut",
				                          "FluxOuterCut" } )
					if ( output.has( key ) )
						output.fail( key, "sizes the closed flux surfaces about a magnetic axis, and "
						             "a [source] SupportShape = \"box\" plasma -- a mirror -- has "
						             "neither: its FluxSurfaces are open field lines, sized by "
						             "MirrorLineCount, MirrorNodeCount and MirrorStatusTolerance" );
			}
			else
			{
				for ( char const *key : { "MirrorLineCount", "MirrorNodeCount",
				                          "MirrorStatusTolerance", "MirrorBandPsiNodes",
				                          "MirrorBandSigmaNodes", "MirrorBandStartNodes",
				                          "MirrorBandMaxNodes", "MirrorBandWarmStart", "MirrorBandNewtonKrylov",
				                          "MirrorBandKrylovIterations", "MirrorBandPsiBasis", "MirrorBandPsiEdges" } )
					if ( output.has( key ) )
						output.fail( key, "configures a mirror's open field lines, and only a [source] "
						             "SupportShape = \"box\" plasma has them" );
			}
		}

		// [initialguess]
		{
			Table guess( document, "initialguess", sourceName, false );
			guess.rejectUnknownKeys( { "Type", "File", "MeshFile", "Content",
			                           "Amplitude",
			                           "CentreR", "CentreZ", "RadiusR", "RadiusZ" } );

			std::string const type = guess.getStringOr( "Type", "none" );
			if ( type == "none" )
				initialGuessOptions.type = InitialGuessType::None;
			else if ( type == "ramp" )
				initialGuessOptions.type = InitialGuessType::Ramp;
			else if ( type == "bump" )
				initialGuessOptions.type = InitialGuessType::Bump;
			else if ( type == "conductors" )
				initialGuessOptions.type = InitialGuessType::Conductors;
			else if ( type == "gridfunction" )
				initialGuessOptions.type = InitialGuessType::GridFunction;
			else
				guess.fail( "Type", "must be one of none, ramp, bump, conductors, gridfunction, but is \"" + type + "\"" );

			// CONDUCTORS NEEDS CONDUCTORS, and saying so at parse time beats a
			// solve that starts from an identically zero guess and calls it a
			// cold start. An empty [[coils]] with this Type is a file that asked
			// for the vacuum field of nothing.
			if ( initialGuessOptions.type == InitialGuessType::Conductors
			     && coilOptions.coils.empty() )
				guess.fail( "Type", "= \"conductors\" builds the guess from this file's own [[coils]], and there are none" );

			initialGuessOptions.file = guess.getStringOr( "File", "" );
			initialGuessOptions.meshFile = guess.getStringOr( "MeshFile", "" );
			initialGuessOptions.amplitude =
				guess.getFloatOr( "Amplitude", initialGuessOptions.amplitude );

			if ( initialGuessOptions.type == InitialGuessType::GridFunction )
			{
				if ( initialGuessOptions.file.empty() )
					guess.fail( "File", "is required when Type = \"gridfunction\"" );
				// A .nc MEQ WROTE CARRIES ITS MESH AND SAYS WHAT IT HOLDS, so the
				// two keys a .gf needs beside it would only be a second answer to
				// questions the file already answers.
				if ( initialGuessOptions.fromNetCDF() )
				{
					if ( guess.has( "MeshFile" ) )
						guess.fail( "MeshFile", "is not read beside a .nc File: the .nc carries "
						            "the mesh its coefficients live on" );
					if ( guess.has( "Content" ) )
						guess.fail( "Content", "is not read beside a .nc File: the .nc says "
						            "what it holds, in its content attribute" );
				}
				else if ( initialGuessOptions.meshFile.empty() )
					guess.fail( "MeshFile", "is required when Type = \"gridfunction\" reads a "
					            ".gf: a GridFunction cannot be read without the mesh it lives on. "
					            "A .nc MEQ wrote carries its own" );
			}

			// WHAT THE STORED FILE HOLDS. See Config.hpp for why a .gf cannot
			// say this for itself and why the default is "remainder".
			std::string const content = guess.getStringOr( "Content", "remainder" );
			if ( content == "remainder" )
				initialGuessOptions.content = GuessContent::Remainder;
			else if ( content == "total" )
				initialGuessOptions.content = GuessContent::Total;
			else
				guess.fail( "Content", "must be \"total\" or \"remainder\", but is \"" + content
				            + "\". A .gf carries the coefficients and the space and nothing else, so "
				              "under [conductors] Model it cannot say whether it holds psi or "
				              "psi - psi_c; this is where the file's author says. \"remainder\" is "
				              "what a subtracted run writes and what every file written before this "
				              "key existed means" );

			if ( guess.has( "Content" )
			     && initialGuessOptions.type != InitialGuessType::GridFunction )
				guess.fail( "Content", "describes a STORED guess and there is none: it is read "
				            "only with Type = \"gridfunction\". Every other Type builds the guess "
				            "from this file, in whichever field the run solves for" );

			if ( initialGuessOptions.type == InitialGuessType::Conductors )
			{
				/*
				 * THE PLASMA COLUMN IS OPTIONAL AND COSTS TWO NUMBERS.
				 *
				 * With no CentreR this is the conductors' own vacuum field and
				 * nothing else, which is a complete and useful guess: it
				 * carries the machine's scale and topology and is
				 * Delta*-harmonic off the conductors. MEASURED on freegsnke's
				 * MAST-U, it converges in 9 iterations -- to an X-point 1.574 m
				 * from its seed, which is M-26's hazard reached by a guess that
				 * describes no plasma.
				 *
				 * CentreR is therefore the guessed MAGNETIC AXIS, and
				 * `[source] PlasmaCurrent` is spread over an ELLIPSE about it.
				 * That is closer to the physics than a paraboloid -- a plasma
				 * IS a current distribution, and a column of one has a
				 * separatrix and an X-point where a paraboloid has no null at
				 * all -- and it asks the user for something they know.
				 *
				 * **AND IT IS AN ELLIPSE RATHER THAN A FILAMENT BECAUSE A
				 * FILAMENT IS SINGULAR AT THE ONE POINT THAT MATTERS.**
				 * meq::filamentPsi() diverges logarithmically AT the filament,
				 * so carrying I_p on one at the guessed axis puts an unbounded
				 * spike exactly where the axis search has to look: on MAST-U it
				 * reads 6.667e-01 at 3 mm from the guess against a reference
				 * psi_axis of 9.187e-02. A rectangle would be bounded, and the
				 * ellipse is preferred over one because a uniform current
				 * density on a rectangle carries a logarithm in its second
				 * derivatives at each of four corners, which is an artefact of
				 * the shape and not of the equilibrium.
				 *
				 * RadiusR and RadiusZ are its semi-axes, and default to half
				 * the guessed major radius, circular. That default cannot
				 * reach the axis whatever CentreR is, which is the refusal it
				 * would otherwise meet; an explicit RadiusR can, and does.
				 * CentreZ defaults to 0 because an up-down symmetric machine
				 * is the common case. Amplitude is NOT read here and is a
				 * bump's business.
				 */
				initialGuessOptions.centreR = guess.getFloatOr( "CentreR", 0.0 );
				initialGuessOptions.centreZ = guess.getFloatOr( "CentreZ", 0.0 );
				if ( initialGuessOptions.centreR < 0.0 )
					guess.fail( "CentreR", "is the guessed magnetic axis and must be at R > 0. "
					            "Leave it out altogether for the conductors' own field with no "
					            "plasma column in it" );

				initialGuessOptions.radiusR =
					guess.getFloatOr( "RadiusR", 0.5*initialGuessOptions.centreR );
				initialGuessOptions.radiusZ =
					guess.getFloatOr( "RadiusZ", initialGuessOptions.radiusR );

				if ( initialGuessOptions.centreR > 0.0 )
				{
					if ( !( initialGuessOptions.radiusR > 0.0 )
					     || !( initialGuessOptions.radiusZ > 0.0 ) )
						guess.fail( "RadiusR", "the semi-axes of the plasma column must both be "
						            "positive" );

					if ( !( initialGuessOptions.centreR
					        - initialGuessOptions.radiusR > 0.0 ) )
						guess.fail( "RadiusR", "the plasma column reaches the axis: "
						            "CentreR - RadiusR must be strictly positive, because psi is "
						            "identically zero on R = 0 and a conductor there would sit in "
						            "its own zero" );
				}
			}

			if ( initialGuessOptions.type == InitialGuessType::Bump )
			{
				initialGuessOptions.centreR = guess.getFloat( "CentreR" );
				initialGuessOptions.centreZ = guess.getFloatOr( "CentreZ", 0.0 );
				initialGuessOptions.radiusR = guess.getFloat( "RadiusR" );
				initialGuessOptions.radiusZ =
					guess.getFloatOr( "RadiusZ", initialGuessOptions.radiusR );

				if ( !( initialGuessOptions.centreR > 0.0 ) )
					guess.fail( "CentreR", "the magnetic axis is at R > 0; a bump centred on "
					            "or across the axis describes no plasma" );
				if ( !( initialGuessOptions.radiusR > 0.0 )
				     || !( initialGuessOptions.radiusZ > 0.0 ) )
					guess.fail( "RadiusR", "must be positive" );
				if ( !( initialGuessOptions.amplitude > 0.0 ) )
					guess.fail( "Amplitude", "must be positive: it is the peak of the bump, and "
					            "a flat one is the trivial branch this guess exists to avoid" );
				// The bump must not straddle the axis, where psi is pinned and the
				// operator's 1/R is not integrable.
				if ( initialGuessOptions.centreR - initialGuessOptions.radiusR <= 0.0 )
					guess.fail( "RadiusR", "the bump reaches R <= 0; CentreR - RadiusR must be "
					            "strictly positive" );
			}

			if ( initialGuessOptions.type == InitialGuessType::Ramp
			     && !( initialGuessOptions.amplitude > 0.0 ) )
				guess.fail( "Amplitude", "must be positive: the point of the ramp is that psi "
				            "crosses zero in the INTERIOR, and an amplitude of zero puts the "
				            "iteration straight onto the trivial branch it exists to avoid" );
		}

		// [adaptivity]
		{
			Table adaptivity( document, "adaptivity", sourceName, false );
			adaptivity.rejectUnknownKeys( { "Enabled", "MaxIterations", "Strategy",
			                                "Theta", "TargetError", "SessionMargin", "LabelRate",
			                                "OneShot" } );

			adaptivityOptions.enabled =
				adaptivity.getBooleanOr( "Enabled", adaptivityOptions.enabled );
			adaptivityOptions.maxIterations =
				adaptivity.getIntegerOr( "MaxIterations", adaptivityOptions.maxIterations );
			adaptivityOptions.theta =
				adaptivity.getFloatOr( "Theta", adaptivityOptions.theta );
			adaptivityOptions.targetError =
				adaptivity.getFloatOr( "TargetError", adaptivityOptions.targetError );
			adaptivityOptions.targetErrorGiven = adaptivity.has( "TargetError" );
			adaptivityOptions.oneShot =
				adaptivity.getBooleanOr( "OneShot", adaptivityOptions.oneShot );
			adaptivityOptions.labelRate =
				adaptivity.getFloatOr( "LabelRate", adaptivityOptions.labelRate );
			adaptivityOptions.sessionMargin =
				adaptivity.getFloatOr( "SessionMargin", adaptivityOptions.sessionMargin );

			std::string const strategy = adaptivity.getStringOr( "Strategy", "doerfler" );
			if ( strategy == "doerfler" )
				adaptivityOptions.strategy = MarkingStrategy::Doerfler;
			else if ( strategy == "maximum" )
				adaptivityOptions.strategy = MarkingStrategy::Maximum;
			else
				adaptivity.fail( "Strategy", "must be doerfler or maximum, but is \"" + strategy + "\"" );

			if ( adaptivityOptions.maxIterations < 1 )
				adaptivity.fail( "MaxIterations", "must be at least 1" );
			if ( !( adaptivityOptions.theta > 0.0 ) || adaptivityOptions.theta > 1.0 )
				adaptivity.fail( "Theta", "must be in ( 0, 1 ]: it is the fraction of the total "
				                 "estimated error the marked elements must carry" );
			if ( !( adaptivityOptions.targetError > 0.0 ) )
				adaptivity.fail( "TargetError", "must be positive" );
			if ( !( adaptivityOptions.sessionMargin > 0.0 ) || adaptivityOptions.sessionMargin > 1.0 )
				adaptivity.fail( "SessionMargin", "must be in ( 0, 1 ]: the label term marks an element whose "
				                 "estimate exceeds this share of [accuracy] Target" );
			if ( !( adaptivityOptions.labelRate > 0.0 ) || !std::isfinite( adaptivityOptions.labelRate ) )
				adaptivity.fail( "LabelRate", "must be finite and positive: it is the power of h the label "
				                 "term falls as, by which the one-shot marking predicts how often to refine "
				                 "an element a label cuts" );
			// The residual estimator's terms are the isotropic operator's
			// (meq::ResidualEstimator refuses an anisotropy).
			if ( adaptivityOptions.enabled && sourceOptions.anisotropy.given )
				adaptivity.fail( "Enabled", "drives the mesh by the residual estimator, whose terms are the "
				                 "isotropic operator's, and [source.anisotropy] puts ( 1 - Delta ) in it; not "
				                 "built beside an anisotropy. Refine by [mesh.generate] PlasmaSize instead" );
		}

		// [accuracy]
		{
			Table accuracy( document, "accuracy", sourceName, false );
			accuracy.rejectUnknownKeys( { "Target", "BandTailTolerance", "BandStepTolerance",
			                              "BandEdgeTolerance", "BandDeliveredShare", "QSolveTolerance",
			                              "TracerTolerance" } );
			if ( accuracy.has( "BandDeliveredShare" ) )
			{
				double const share = accuracy.getFloat( "BandDeliveredShare" );
				if ( !( share > 0.0 && share <= 1.0 ) )
					accuracy.fail( "BandDeliveredShare", "must be in ( 0, 1 ]: the share of Target the band's "
					               "delivered quantities may still change by when its counts stop" );
				accuracyOptions.bandDeliveredShare = share;
			}

			if ( accuracy.has( "BandEdgeTolerance" ) )
				accuracy.fail( "BandEdgeTolerance", "is not a key: a mirror's band is the whole plasma, so nothing "
				               "is tabulated beyond it to a tolerance (MIRROR-BAND-PLAN.md MB-0). Delete the key" );
			accuracyOptions.target = accuracy.getFloatOr( "Target", accuracyOptions.target );
			accuracyOptions.targetGiven = accuracy.has( "Target" );
			if ( !( accuracyOptions.target > 0.0 && accuracyOptions.target < 1.0 ) )
				accuracy.fail( "Target", "must be in ( 0, 1 ): it is the relative accuracy asked of a "
				               "final quantity, 5e-7 by default, and the tolerances that follow it are "
				               "multiples of it" );
			struct Override
			{
				char const *key;
				std::optional< double > AccuracyConfig::*member;
			};
			for ( Override const &entry : { Override{ "BandTailTolerance", &AccuracyConfig::bandTailTolerance },
			                                Override{ "BandStepTolerance", &AccuracyConfig::bandStepTolerance },
			                                Override{ "QSolveTolerance", &AccuracyConfig::qSolveTolerance },
			                                Override{ "TracerTolerance", &AccuracyConfig::tracerTolerance } } )
			{
				if ( !accuracy.has( entry.key ) )
					continue;
				double const value = accuracy.getFloat( entry.key );
				if ( !( value > 0.0 ) || !std::isfinite( value ) )
					accuracy.fail( entry.key, "must be finite and positive: it replaces the tolerance "
					               "derived from Target" );
				accuracyOptions.*( entry.member ) = value;
			}
		}

		/*
		 * [mesh.generate] SizeFromSource, where every table it reads is known.
		 * psi_N is known before the solve only where both labels are points of
		 * the coils' own field, a box mirror's.
		 */
		if ( meshOptions.generate.sizeFromSource )
		{
			auto const refuse = [ this ]( std::string const &why )
			{
				throw ConfigError( sourceName, "mesh.generate.SizeFromSource", why );
			};
			if ( !sourceOptions.isNormalised() || !sourceOptions.supportIsBox() )
				refuse( "reads the source on the vacuum's normalised flux, which is known before the solve only beside [source] Normalised = true and SupportShape = \"box\", a mirror's. Give PlasmaSize" );
			if ( coilOptions.coils.empty() )
				refuse( "reads the source on the [[coils]]' vacuum field, and there are none" );
			if ( !sourceOptions.axisPoint.given || !boundaryOptions.limiter.given || boundaryOptions.limiter.surfaceAttribute > 0 )
				refuse( "takes the labels' vacuum flux at two points, and needs [boundary.electrode] R, Z and [boundary.limiter] R, Z" );
			if ( !meshOptions.generate.alignPlasma )
				refuse( "sees no jump at the box's ends, which have to be element faces: set AlignPlasma = true" );
			if ( sourceOptions.plasmaCurrent() != 0.0 )
				refuse( "reads the source at its stated size, and [source] PlasmaCurrent makes its scale an unknown of the solve. Give PlasmaSize" );
			if ( discretisationOptions.polynomialDegree < 2 )
				refuse( "is calibrated at [discretisation] PolynomialDegree of 2 and above; give PlasmaSize at degree 1 and below" );
			if ( !accuracyOptions.targetGiven )
				refuse( "sizes the mesh for [accuracy] Target, so the file has to give one, the error of psi over the flux between the labels: 1e-3 or 1e-4, say" );
		}

		// [source.extension]'s threshold follows the target, and its curve
		// runs between the two label points (SMOOTH-LABEL-EXTENSION-PLAN.md,
		// section 3, Where it acts).
		if ( sourceOptions.labelExtension.smooth )
		{
			LabelExtensionConfig &e = sourceOptions.labelExtension;
			if ( !e.jumpThreshold )
				e.jumpThreshold = accuracyOptions.target;
			if ( !( boundaryOptions.limiter.given && boundaryOptions.limiter.surfaceAttribute <= 0 ) )
				throw ConfigError( sourceName, "source.extension", "tests F's jump at the outer label on the "
				                   "line from [boundary.limiter] R, Z to [boundary.electrode] R, Z, and needs the "
				                   "limiter as a point" );
			e.outerRadius = boundaryOptions.limiter.radius;
			e.innerRadius = sourceOptions.axisPoint.radius;
		}
	}

}
