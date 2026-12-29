#include "SourceFactory.hpp"

#include "LabelExtension.hpp"
#include "RotatingSource.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <limits>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <string>
#include <vector>

namespace meq
{
	namespace
	{
		/*
		 * The manufactured source of refs/HDG-GradShafranov.pdf Example 5,
		 * for the exact solution psi = sin( kr ( R + R_0 ) ) cos( kz z ):
		 *
		 *     F( R, z, psi ) = ( kr^2 + kz^2 ) psi
		 *                    + ( kr / R ) cos( kr ( R + R_0 ) ) cos( kz z )
		 *                    + R ( sc^2 - psi^2 + exp( -sc ) - exp( -psi ) )
		 *
		 * with sc the exact flux at ( R, z ). Note that F depends on position
		 * both through R and through sc, and that it returns F rather than F/R,
		 * as meq::Source::f() requires.
		 *
		 * It is file-local because nothing outside the factory should reach it:
		 * a manufactured source is a thing to run, not a thing to build against.
		 *
		 * THE SAME FORMULA IS IN tests/analytic/ManufacturedNonlinear.hpp, which
		 * additionally carries the exact solution and its gradient. That is a
		 * duplication, and deliberately not resolved by having the library
		 * depend on a test fixture or the reverse. It is closed instead by
		 * tests/unit/SourceFactoryTests.cpp, which asserts the two agree
		 * pointwise -- so if either drifts, that test fails rather than a
		 * convergence study quietly measuring the wrong problem.
		 */
		class ManufacturedSource : public Source
		{
			public:
				ManufacturedSource( double radius0In, double krIn, double kzIn )
					: r0Value( radius0In ), krValue( krIn ), kzValue( kzIn )
				{
				}

				double f( double radius, double z, double psiValue ) const override
				{
					double const sc = exactPsi( radius, z );
					double const linear = ( krValue*krValue + kzValue*kzValue )*psiValue;
					double const geometric = ( krValue/radius )
					                         *std::cos( krValue*( radius + r0Value ) )
					                         *std::cos( kzValue*z );
					double const nonlinear = sc*sc - psiValue*psiValue
					                         + std::exp( -sc ) - std::exp( -psiValue );
					return linear + geometric + radius*nonlinear;
				}

				double dFdPsi( double radius, double, double psiValue ) const override
				{
					return krValue*krValue + kzValue*kzValue
					       + radius*( -2.0*psiValue + std::exp( -psiValue ) );
				}

				bool d2FdPsi2( double radius, double, double psiValue, double &out ) const override
				{
					out = radius*( -2.0 - std::exp( -psiValue ) );
					return true;
				}

			private:
				double exactPsi( double radius, double z ) const
				{
					return std::sin( krValue*( radius + r0Value ) )*std::cos( kzValue*z );
				}

				double r0Value, krValue, kzValue;
		};

		/// Load one profile, turning any failure into a ConfigError that names
		/// the file and the key it came from.
		std::shared_ptr<Profile const> loadProfile( std::string const &fileName,
		                                            std::string const &key,
		                                            std::string const &configFileName )
		{
			try
			{
				return std::make_shared<SplineProfile const>( SplineProfile::fromFile( fileName ) );
			}
			catch ( std::exception const &error )
			{
				throw ConfigError( configFileName, "source." + key,
				                   "could not read the profile file '" + fileName
				                   + "': " + error.what() );
			}
		}

		/// A profile given EITHER as a constant OR as a table, with a scale
		/// applied to whichever it was. Null when neither was given, which is
		/// how an optional profile -- omega, meaning no rotation -- is spelled.
		///
		/// The scale is folded into a constant rather than wrapped, and a table
		/// at scale 1 is returned unwrapped, so the common cases cost nothing:
		/// this is called once per profile at construction, but the result is
		/// evaluated at every quadrature point of every Newton iteration.
		std::shared_ptr<Profile const> loadEitherProfile( double value, std::string const &fileName,
		                                                  double scale, bool given,
		                                                  std::string const &key,
		                                                  std::string const &configFileName )
		{
			if ( !given )
				return nullptr;

			if ( fileName.empty() )
				return std::make_shared<ConstantProfile const>( value*scale );

			std::shared_ptr<Profile const> table = loadProfile( fileName, key + "File", configFileName );
			if ( scale == 1.0 )
				return table;

			return std::make_shared<ScaledProfile const>( std::move( table ), scale );
		}

		/**
		 * THE TABLES A FRONT END HANDED IN, slot by slot, and which were used.
		 *
		 * A slot takes its table only where the configuration gave the key
		 * the table replaces, so the configuration still says which profiles
		 * the problem has -- a table cannot add rotation to a file that has
		 * none -- and a table nothing took is refused rather than ignored,
		 * since a misspelt slot would otherwise solve with the file's profile
		 * and say nothing.
		 */
		class TableLookup
		{
			public:
				TableLookup( ProfileTables const &tablesIn, bool normalisedIn,
				             bool boxIn, std::shared_ptr<Profile const> crossingIn,
				             std::string const &configFileNameIn, SlotTables *slotTablesIn = nullptr )
					: tables( tablesIn ), normalised( normalisedIn ), box( boxIn ),
					  crossing( std::move( crossingIn ) ), configFileName( configFileNameIn ),
					  slotTables( slotTablesIn )
				{
					if ( slotTables )
						slotTables->clear();
				}

				bool empty() const
				{
					return tables.empty();
				}

				/// The profile for `slot`, or null when no table names it.
				std::shared_ptr<Profile const> take( std::string const &slot,
				                                     std::string const &key,
				                                     bool given, double scale )
				{
					auto const found = tables.find( slot );
					if ( found == tables.end() )
						return nullptr;
					taken.push_back( slot );

					if ( !given )
						throw ConfigError( configFileName, "source." + key,
							"a table was handed in for \"" + slot + "\", and the "
							"configuration has no " + key + " for it to replace. The "
							"configuration says which profiles the problem has; give "
							"the key -- a constant will do -- and the table replaces it" );
					if ( scale != 1.0 )
						throw ConfigError( configFileName, "source." + key + "Scale",
							"a table was handed in for \"" + slot + "\" and the "
							"configuration scales that profile. A table is the profile "
							"itself, so the two cannot both be meant: take the scale out "
							"of the file, or into the table" );
					ProfileAbscissa const abscissa = found->second.abscissa;
					if ( !normalised && abscissa != ProfileAbscissa::PoloidalFlux )
						throw ConfigError( configFileName, "source.Normalised",
							std::string( "the table for \"" ) + slot + "\" is in "
							+ profileAbscissaName( abscissa )
							+ ", a normalised flux, and this source is not normalised: "
							"its profiles are functions of psi itself, so a table is in "
							"\"psi\"" );
					if ( abscissa == ProfileAbscissa::RMidplane )
					{
						if ( !box )
							throw ConfigError( configFileName, "source.SupportShape",
								"the table for \"" + slot + "\" is in R_midplane, a "
								"mirror's: beside a located axis each surface crosses "
								"z = 0 twice, and which crossing is meant is not a choice "
								"to make by default. It takes SupportShape = \"box\"" );
						if ( !crossing )
							throw ConfigError( configFileName, "source",
								"the table for \"" + slot + "\" is in R_midplane, which "
								"is mapped into Psi through a midplane crossing held for "
								"the solve, the last answer's -- and there is no answer "
								"before the first solve. Solve once with the profiles in "
								"Psi, psi_n, sqrt_psi_n or psi, or from the file, and "
								"then set it" );
					}
					try
					{
						std::shared_ptr<Profile const> const made = profileFromTable( found->second );
						// The slot's table as the source will name it in its
						// table derivatives: the object itself.
						if ( slotTables )
							if ( auto spline = std::dynamic_pointer_cast<SplineProfile const>( made ) )
								( *slotTables )[ slot ] = spline;
						if ( abscissa == ProfileAbscissa::RMidplane )
							return std::make_shared<CompositeProfile const>( made, crossing );
						if ( normalised && abscissa == ProfileAbscissa::PoloidalFlux )
						{
							inFlux.push_back( slot );
							// GGPrime is a flux derivative, every other slot a
							// value (meq::FluxTableProfile's k).
							return std::make_shared<FluxTableProfile const>(
								made, fluxLabels(), slot == "GGPrime" ? 1 : 0 );
						}
						return made;
					}
					catch ( std::invalid_argument const &error )
					{
						throw ConfigError( configFileName, "source." + key,
						                   "the table for \"" + slot + "\": " + error.what() );
					}
				}

				/// A slot the configuration's own file supplied.
				void noteFile( std::string const &slot )
				{
					fromFiles.push_back( slot );
				}

				/// The labels every table in psi of this source reads, made on
				/// the first one.
				std::shared_ptr<FluxLabels> fluxLabels()
				{
					if ( !labels )
						labels = std::make_shared<FluxLabels>();
					return labels;
				}

				/// Whether any table is in psi, for a normalised source: then
				/// no profile may be in Psi, so that F is label-free at fixed
				/// psi (meq::FluxTableProfile), and the gauge must not tabulate
				/// in Psi either.
				bool anyInFlux() const
				{
					return !inFlux.empty();
				}

				void requireNothingInPsi( RotatingParameters const &parameters ) const
				{
					if ( parameters.gauge != RotatingGaugeType::FixedRadius )
						throw ConfigError( configFileName, "source.Gauge",
							"a table in psi beside a midplane gauge: the gauge "
							"tabulates its crossings in Psi, which would bring the "
							"labels back into F. Tables in psi take the fixed-radius "
							"gauge" );
					std::vector<std::string> inPsi = fromFiles;
					for ( std::string const &slot : taken )
						if ( std::find( inFlux.begin(), inFlux.end(), slot ) == inFlux.end() )
							inPsi.push_back( slot );
					if ( !inPsi.empty() )
						throw ConfigError( configFileName, "source",
							"\"" + inFlux.front() + "\" is a table in psi and \""
							+ inPsi.front() + "\" is a profile of Psi. A normalised "
							"source with a table in psi takes every profile in psi, or "
							"as a constant: one in each would make F depend on the labels "
							"neither as the Psi form nor not at all. Give \""
							+ inPsi.front() + "\" in psi too" );
					// A CONSTANT GGPrime is d( g^2/2 )/dPsi, which the source
					// divides by the span, so it moves with the labels unless
					// it is zero. Every other constant is a value, and does not.
					bool const ggTable = std::find( inFlux.begin(), inFlux.end(), "GGPrime" )
					                     != inFlux.end();
					if ( !ggTable && parameters.ggPrimeFile.empty()
					     && parameters.ggPrime*parameters.ggPrimeScale != 0.0 )
						throw ConfigError( configFileName, "source.GGPrime",
							"a constant GGPrime beside tables in psi: a normalised "
							"source's GGPrime is d( g^2/2 )/dPsi, and a constant one "
							"is a d( g^2/2 )/dpsi that moves with the span. Give it as "
							"a table in psi, or zero" );
				}

				/// Refuse every table nothing took, naming the slots there are.
				void requireAllTaken( std::vector<std::string> const &slots ) const
				{
					for ( auto const &entry : tables )
					{
						if ( std::find( taken.begin(), taken.end(), entry.first ) != taken.end() )
							continue;
						std::string known;
						for ( std::string const &slot : slots )
							known += ( known.empty() ? "" : ", " ) + slot;
						throw ConfigError( configFileName, "source",
							"a table was handed in for \"" + entry.first + "\", which "
							"is not a profile of this source; its slots are " + known
							+ ". A Neutralising species' density is quasineutrality's "
							"and takes no table" );
					}
				}

			private:
				ProfileTables const &tables;
				bool normalised;
				bool box;
				std::shared_ptr<Profile const> crossing;
				std::string const &configFileName;
				SlotTables *slotTables;
				std::vector<std::string> taken;
				std::vector<std::string> inFlux;
				std::vector<std::string> fromFiles;
				std::shared_ptr<FluxLabels> labels;
		};

		/// A table if one names the slot, else the configuration's own.
		std::shared_ptr<Profile const> loadSlot( TableLookup &lookup, std::string const &slot,
		                                         double value, std::string const &fileName,
		                                         double scale, bool given,
		                                         std::string const &key,
		                                         std::string const &configFileName )
		{
			if ( auto table = lookup.take( slot, key, given, scale ) )
				return table;
			if ( given && !fileName.empty() )
				lookup.noteFile( slot );
			return loadEitherProfile( value, fileName, scale, given, key, configFileName );
		}

		/// A species' slot prefix: its Name, as the configuration gives it.
		std::string speciesSlot( SpeciesParameters const &one, std::size_t index )
		{
			return "species."
			       + ( one.name.empty() ? "[" + std::to_string( index ) + "]" : one.name )
			       + ".";
		}

		/// The species of a rotating source, with the one marked Neutralising
		/// given the density charge neutrality implies.
		///
		/// Profiles are loaded in index order into named locals, for the reason
		/// the MHD case records below: C++17 does not fix argument evaluation
		/// order, and a diagnostic that blames an arbitrary one of several bad
		/// files sends the reader to fix a file that may be perfectly fine.
		std::vector<Species> buildSpecies( RotatingParameters const &parameters,
		                                   std::string const &configFileName,
		                                   TableLookup &lookup,
		                                   std::vector<std::string> &slots )
		{
			std::vector<Species> species( parameters.species.size() );
			std::size_t neutralising = parameters.species.size();

			for ( std::size_t i = 0; i < parameters.species.size(); ++i )
			{
				SpeciesParameters const &one = parameters.species[ i ];
				std::string const where = "species[" + std::to_string( i ) + "].";

				species[ i ].mass = one.mass;
				species[ i ].charge = one.charge;
				std::string const slot = speciesSlot( one, i );
				slots.push_back( slot + "Temperature" );
				species[ i ].temperature = loadSlot( lookup, slot + "Temperature",
					one.temperature, one.temperatureFile,
					one.temperatureScale, true, where + "Temperature", configFileName );

				if ( one.neutralising )
				{
					neutralising = i;
					continue;
				}

				slots.push_back( slot + "Density" );
				species[ i ].density = loadSlot( lookup, slot + "Density",
					one.density, one.densityFile,
					one.densityScale, true, where + "Density", configFileName );
			}

			// The parser has already refused a set without exactly one of these,
			// so this is a consistency check on that rather than a second policy.
			if ( neutralising == parameters.species.size() )
				throw ConfigError( configFileName, "source.species",
				                   "no species is marked Neutralising, so one density is undetermined" );

			species[ neutralising ].density = neutralisingDensity( species, neutralising );
			return species;
		}

		/// Everything a rotating source needs except its normalisation, which
		/// is what the two factories below differ in.
		struct RotatingPieces
		{
			std::vector<Species> species;
			std::shared_ptr<Profile const> omega;
			std::shared_ptr<Profile const> ggPrime;
		};

		RotatingPieces loadRotating( RotatingParameters const &parameters,
		                             std::string const &configFileName,
		                             TableLookup &lookup )
		{
			std::vector<std::string> slots;
			RotatingPieces pieces;
			pieces.species = buildSpecies( parameters, configFileName, lookup, slots );
			slots.push_back( "Omega" );
			pieces.omega = loadSlot( lookup, "Omega", parameters.omega, parameters.omegaFile,
				parameters.omegaScale, parameters.omegaGiven, "Omega", configFileName );
			slots.push_back( "GGPrime" );
			pieces.ggPrime = loadSlot( lookup, "GGPrime", parameters.ggPrime,
				parameters.ggPrimeFile, parameters.ggPrimeScale, true, "GGPrime",
				configFileName );
			lookup.requireAllTaken( slots );
			return pieces;
		}

		/**
		 * SMOOTH-LABEL-EXTENSION-PLAN.md section 3, SL-0: each ion's density
		 * and every temperature extended past both labels, omega by its Taylor
		 * continuation, and the one negative species' density on the band as
		 * configured and quasineutrality's of the extended ions beyond it.
		 * Returns the support's range in Psi: the ions' outermost zeros.
		 */
		/*
		 * WHERE F JUMPS: F at each label against its peak, read off the
		 * UNEXTENDED source by RotatingSource::labelCheck() on the straight
		 * curve from the limiter's point ( Psi = 0 ) to the electrode's
		 * ( Psi = 1 ), and compared with the threshold. Under the fixed radius
		 * F is pointwise and the curve gives only the radii; under the
		 * midplane gauge its R_0' at a label is the answer's, and the line's
		 * stands in for it (SMOOTH-LABEL-EXTENSION-PLAN.md section 3, Where
		 * it acts). Each label's relative F is printed, so a run shows why.
		 */
		std::array<bool, 2> labelJumps( NormalisedRotatingSource const &plain, LabelExtensionConfig const &config )
		{
			double const outer = config.outerRadius, inner = config.innerRadius;
			if ( !( outer > 0.0 && inner > 0.0 ) )
				throw std::invalid_argument( "meq::makeNormalisedSource: [source.extension] needs both label "
				                             "points' radii" );
			auto const curve = std::make_shared<SplineProfile const>( std::vector<Knot>{
				{ 0.0, outer, inner - outer }, { 1.0, inner, inner - outer } } );
			RotatingSource::LabelCheck const check = plain.unnormalised().labelCheck( curve );
			double const threshold = config.jumpThreshold.value_or( defaultAccuracyTarget );
			std::array<bool, 2> out{};
			for ( int side = 0; side < 2; ++side )
			{
				double const worst = check.worstAt[ static_cast<std::size_t>( side ) ];
				double const relative = check.peak > 0.0 ? worst/check.peak
				                                         : ( worst > 0.0 ? std::numeric_limits<double>::infinity() : 0.0 );
				out[ static_cast<std::size_t>( side ) ] = relative > threshold;
				std::printf( "MEQ: [source.extension]: F at the %s label is %.3e of its peak on the line between "
				             "the label points, %s %.1e: %s\n", side == 0 ? "outer" : "inner", relative,
				             out[ static_cast<std::size_t>( side ) ] ? "above" : "at or below", threshold,
				             out[ static_cast<std::size_t>( side ) ] ? "the profiles are extended past it"
				                                                    : "today's support ends there" );
			}
			return out;
		}

		/// The largest |value| of @a profile over [ 0, 1 ], on 4096 equal steps.
		double profileScale( Profile const &profile )
		{
			double scale = 0.0;
			int const steps = 4096;
			for ( int i = 0; i <= steps; ++i )
				scale = std::max( scale, std::fabs( profile( static_cast<double>( i )/steps ) ) );
			return scale;
		}

		/// labelExtensionSides(), here for the factory's own use.
		std::array<bool, 2> extensionSides( Profile const &profile, LabelExtensionKind kind,
		                                    std::array<bool, 2> const &jumps, double threshold )
		{
			double const scale = profileScale( profile );
			std::array<bool, 2> out{};
			for ( int side = 0; side < 2; ++side )
				out[ static_cast<std::size_t>( side ) ] = jumps[ static_cast<std::size_t>( side ) ]
					&& ( kind == LabelExtensionKind::Density ? profile( side ) > threshold*scale
					                                         : std::fabs( profile.prime( side ) ) > threshold*scale );
			return out;
		}

		/*
		 * THE SMOOTH EXTENSION PAST A MIRROR'S LABELS, SMOOTH-LABEL-EXTENSION-
		 * PLAN.md sections 2 and 3, acting at a label only where F jumps there
		 * (@a jumps, read by the caller off the unextended source) and, at
		 * such a label, per profile:
		 *   - an ion's density is extended to its zero unless it is zero at
		 *     the label (below the threshold times its peak): the plasma must
		 *     end with F continuous, so a density flat there is extended too;
		 *   - a temperature and omega are extended unless flat at the label
		 *     (|slope| below the threshold times the largest |value|), and a
		 *     flat one is the table as it stands, today's path;
		 *   - the one negative species is quasineutrality's past a label where
		 *     an ion is extended, and its table elsewhere.
		 * Returns the support's range; ( 0, 1 ) with the pieces untouched
		 * where nothing acts, so the run is today's.
		 */
		std::pair<double, double> extendPastLabels( RotatingPieces & pieces, LabelExtensionConfig const & config,
		                                            std::array<bool, 2> const & jumps,
		                                            std::string const & configFileName )
		{
			if ( !jumps[ 0 ] && !jumps[ 1 ] )
				return { 0.0, 1.0 };
			LabelExtensionOptions const options = labelExtensionOptions( config );
			double const threshold = config.jumpThreshold.value_or( defaultAccuracyTarget );

			std::size_t negative = pieces.species.size();
			for ( std::size_t i = 0; i < pieces.species.size(); ++i )
				if ( pieces.species[ i ].charge < 0.0 )
				{
					if ( negative != pieces.species.size() )
						throw ConfigError( configFileName, "source.species", "[source.extension] derives the "
						                   "one negative species' density past the labels from the ions', and "
						                   "this source has more than one" );
					negative = i;
				}

			auto sloped = [ & ]( Profile const &profile )
			{
				return extensionSides( profile, LabelExtensionKind::Temperature, jumps, threshold );
			};
			auto nonzero = [ & ]( Profile const &profile )
			{
				return extensionSides( profile, LabelExtensionKind::Density, jumps, threshold );
			};

			double lower = 0.0, upper = 1.0;
			std::array<bool, 2> ionExtended{};
			std::vector<Species> extended = pieces.species;
			try
			{
				for ( std::size_t i = 0; i < extended.size(); ++i )
				{
					std::array<bool, 2> const t = sloped( *pieces.species[ i ].temperature );
					if ( t[ 0 ] || t[ 1 ] )
						extended[ i ].temperature = std::make_shared<LabelExtensionProfile const>(
							pieces.species[ i ].temperature, LabelExtensionKind::Temperature, options, t );
					if ( i == negative )
						continue;
					std::array<bool, 2> const n = nonzero( *pieces.species[ i ].density );
					if ( !n[ 0 ] && !n[ 1 ] )
						continue;
					auto const density = std::make_shared<LabelExtensionProfile const>(
						pieces.species[ i ].density, LabelExtensionKind::Density, options, n );
					lower = std::min( lower, -density->reach( false ) );
					upper = std::max( upper, 1.0 + density->reach( true ) );
					ionExtended[ 0 ] = ionExtended[ 0 ] || n[ 0 ];
					ionExtended[ 1 ] = ionExtended[ 1 ] || n[ 1 ];
					extended[ i ].density = density;
				}
				if ( negative < extended.size() && ( ionExtended[ 0 ] || ionExtended[ 1 ] ) )
					extended[ negative ].density = std::make_shared<LabelPiecewiseProfile const>(
						pieces.species[ negative ].density, neutralisingDensity( extended, negative ), ionExtended );
				if ( pieces.omega )
				{
					std::array<bool, 2> const w = sloped( *pieces.omega );
					if ( w[ 0 ] || w[ 1 ] )
						pieces.omega = std::make_shared<LabelExtensionProfile const>( pieces.omega,
							LabelExtensionKind::Free, options, w );
				}
			}
			catch ( std::invalid_argument const & error )
			{
				throw ConfigError( configFileName, "source.extension", error.what() );
			}
			pieces.species = std::move( extended );
			return { lower, upper };
		}

		/// Tables go only into a rotating source: species are the one array
		/// route (PYTHON-PLAN.md, PY-2).
		void refuseTablesFor( TableLookup const &lookup, SourceConfig const &config,
		                      std::string const &configFileName )
		{
			if ( !lookup.empty() && config.type != SourceType::Rotating )
				throw ConfigError( configFileName, "source.Type",
					"profile tables were handed in, and they go only into a "
					"\"rotating\" source, whose profiles are species -- Density, "
					"Temperature, Omega and GGPrime. This source reads its profiles "
					"from its own keys" );
		}

		/// `[source] Gauge`, mapped in ONE switch with no default -- see
		/// meq::RotatingGaugeType -- so a third value fails to compile here
		/// rather than falling through to the fixed radius.
		RotatingSource::Gauge rotatingGauge( RotatingParameters const &parameters )
		{
			switch ( parameters.gauge )
			{
				case RotatingGaugeType::FixedRadius:
					return RotatingSource::Gauge::FixedRadius;
				case RotatingGaugeType::Midplane:
					return RotatingSource::Gauge::Midplane;
				// The library's gauge is any fixed curve; the vacuum's crossing
				// is the one the solver gives a source that has none.
				case RotatingGaugeType::VacuumMidplane:
					return RotatingSource::Gauge::FixedCurve;
			}
			throw std::logic_error( "meq::makeSource: no mapping for this [source] Gauge" );
		}

		/// meq::RotatingSource and friends validate their own arguments and throw
		/// std::invalid_argument. That is right for a library call and wrong for
		/// a configuration file, whose author wants to know which key to edit --
		/// so every construction below goes through this.
		template<typename Build>
		auto guarded( Build build, std::string const &configFileName, char const *key )
		{
			try
			{
				return build();
			}
			catch ( ConfigError const & )
			{
				throw;
			}
			catch ( std::exception const &error )
			{
				throw ConfigError( configFileName, key, error.what() );
			}
		}

	}

	std::array<bool, 2> labelExtensionJumps( NormalisedRotatingSource const &plain, LabelExtensionConfig const &config )
	{
		return labelJumps( plain, config );
	}

	std::array<bool, 2> labelExtensionSides( Profile const &profile, LabelExtensionKind kind,
	                                         std::array<bool, 2> const &jumps, double threshold )
	{
		return extensionSides( profile, kind, jumps, threshold );
	}

	LabelExtensionOptions labelExtensionOptions( LabelExtensionConfig const &config )
	{
		LabelExtensionOptions options;
		options.zeroOrder = config.zeroOrder;
		options.labelOrder = config.labelOrder;
		options.blend = config.blend;
		options.width = config.width;
		options.innerWidth = config.innerWidth;
		options.minimumWidth = config.minimumWidth;
		options.temperatureFloor = config.temperatureFloor;
		return options;
	}

	std::shared_ptr<Source const> makeSource( SourceConfig const &config,
	                                          std::string const &configFileName,
	                                          ProfileTables const &tables,
	                                          std::shared_ptr<Profile const> crossing )
	{
		TableLookup lookup( tables, config.isNormalised(), config.supportIsBox(),
		                    std::move( crossing ), configFileName );
		refuseTablesFor( lookup, config, configFileName );

		// A NORMALISED SOURCE MUST NOT COME OUT OF HERE, and the reason is that
		// it would work. meq::NormalisedRotatingSource is-a meq::Source, so
		// returning one would compile and solve -- with psi_ax frozen at the
		// guess for ever, because nothing would call setNormalisation() on it.
		// The answer would be a converged solution to a problem the file did not
		// describe. Hence a throw rather than a static_cast.
		if ( config.isNormalised() )
			throw ConfigError( configFileName, "source.Normalised",
			                   "this source is specified in normalised flux, so psi_ax is an "
			                   "unknown of the system; it must be built with "
			                   "meq::makeNormalisedSource and handed to the solver through "
			                   "setSource( NormalisedSource &, double )" );

		switch ( config.type )
		{
			case SourceType::Soloviev:
			{
				return std::make_shared<SolovievSource const>( config.getSoloviev().a );
			}

			case SourceType::MHD:
			{
				MHDParameters const &parameters = config.getMHD();

				// Loaded into named locals, in order, rather than as arguments
				// to make_shared. C++17 does not fix the evaluation order of
				// function arguments, so with both files missing the compiler
				// chose which one the error message blamed -- gcc reported the
				// second. A diagnostic that names an arbitrary one of two bad
				// keys is worse than useless, because it sends the reader to
				// fix a file that may be perfectly fine.
				auto pPrime = loadEitherProfile( 0.0, parameters.pPrimeFile, parameters.pPrimeScale,
				                                 true, "PPrime", configFileName );
				auto ggPrime = loadEitherProfile( 0.0, parameters.ggPrimeFile, parameters.ggPrimeScale,
				                                  true, "GGPrime", configFileName );

				return std::make_shared<MHDSource const>( std::move( pPrime ),
				                                          std::move( ggPrime ),
				                                          parameters.mu0 );
			}

			case SourceType::Manufactured:
			{
				ManufacturedParameters const &parameters = config.getManufactured();
				return std::make_shared<ManufacturedSource const>(
					parameters.radius0, parameters.kr, parameters.kz );
			}

			case SourceType::Rotating:
			{
				RotatingParameters const &parameters = config.getRotating();
				RotatingPieces pieces = loadRotating( parameters, configFileName, lookup );

				return guarded( [ & ]() -> std::shared_ptr<Source const>
				{
					return std::make_shared<RotatingSource const>( std::move( pieces.species ),
						std::move( pieces.omega ), std::move( pieces.ggPrime ),
						parameters.referenceRadius, parameters.mu0,
						RotatingSource::Closure::Automatic, rotatingGauge( parameters ) );
				}, configFileName, "source.species" );
			}
		}

		// Unreachable for a Configuration, which validates the discriminator
		// before it is stored. Present so that adding a SourceType without
		// adding a case here fails loudly rather than returning null.
		throw ConfigError( configFileName, "source.Type",
		                   "no factory case for this source type" );
	}

	std::shared_ptr<ClosureTable const> loadClosureTable( SourceConfig const &config, std::string const &path,
	                                                      std::string const &key, std::string const &configFileName )
	{
		std::string const name = "source.anisotropy." + key;
		std::shared_ptr<ClosureTable const> table;
		try
		{
			table = std::make_shared<ClosureTable const>( ClosureTable::fromFile( path ) );
		}
		catch ( std::exception const &error )
		{
			throw ConfigError( configFileName, name, error.what() );
		}
		if ( table->psiRange().first > 0.0 || table->psiRange().second < 1.0 )
			throw ConfigError( configFileName, name, "'" + path + "' is on Psi in [ " + std::to_string( table->psiRange().first )
			                   + ", " + std::to_string( table->psiRange().second ) + " ] and must reach both labels, Psi = 0 and "
			                   "1: short of one it would be held at its end value" );
		if ( table->axialEdge() > config.axialEdge )
			throw ConfigError( configFileName, name, "'" + path + "' reaches |z| = " + std::to_string( table->axialEdge() )
			                   + ", past the box's ends at AxialEdge = " + std::to_string( config.axialEdge )
			                   + ", where there is no plasma" );
		return table;
	}

	std::shared_ptr<NormalisedSource> makeNormalisedSource( SourceConfig const &config,
	                                                        std::string const &configFileName,
	                                                        ProfileTables const &tables,
	                                                        std::shared_ptr<Profile const> crossing,
	                                                        SlotTables *slotTables )
	{
		TableLookup lookup( tables, config.isNormalised(), config.supportIsBox(),
		                    std::move( crossing ), configFileName, slotTables );
		refuseTablesFor( lookup, config, configFileName );

		if ( !config.isNormalised() )
			throw ConfigError( configFileName, "source.Normalised",
			                   "this source is not specified in normalised flux, so psi_ax is "
			                   "data rather than an unknown; build it with meq::makeSource" );

		double const psiAxis = config.psiAxisGuess();

		switch ( config.type )
		{
			case SourceType::MHD:
			{
				MHDParameters const &parameters = config.getMHD();

				auto pPrime = loadEitherProfile( 0.0, parameters.pPrimeFile, parameters.pPrimeScale,
				                                 true, "PPrime", configFileName );
				/*
				 * A q-DRIVEN RUN OPENS AT gg' = 0 AND THE LOOP SUPPLIES THE
				 * REST. ROADMAP.md item 10 makes the toroidal field an OUTPUT,
				 * so there is no table to read and the driver replaces this
				 * profile through NormalisedMHDSource::setGGPrime() once per
				 * map evaluation. A CONSTANT ZERO rather than a null: an
				 * unconfigured source must still be evaluable, and gg' = 0 is
				 * both a real physical state -- the vacuum g = const -- and the
				 * honest statement of what is known before the first solve.
				 */
				auto ggPrime = parameters.safetyFactorFile.empty()
					? loadEitherProfile( 0.0, parameters.ggPrimeFile,
					                     parameters.ggPrimeScale, true,
					                     "GGPrime", configFileName )
					: std::static_pointer_cast<Profile const>(
						std::make_shared<ConstantProfile const>( 0.0 ) );

				return guarded( [ & ]() -> std::shared_ptr<NormalisedSource>
				{
					return std::make_shared<NormalisedMHDSource>( std::move( pPrime ),
						std::move( ggPrime ), psiAxis, parameters.mu0 );
				}, configFileName, "source.PsiAxis" );
			}

			case SourceType::Rotating:
			{
				RotatingParameters const &parameters = config.getRotating();
				RotatingPieces pieces = loadRotating( parameters, configFileName, lookup );
				if ( lookup.anyInFlux() )
					lookup.requireNothingInPsi( parameters );
				std::shared_ptr<ClosureTable const> closureBracket;
				if ( config.anisotropy.isClosure() )
					closureBracket = loadClosureTable( config, config.anisotropy.bracketFile, "BracketFile", configFileName );
				auto build = [ & ]( RotatingPieces made ) -> std::shared_ptr<NormalisedRotatingSource>
				{
					auto built = std::make_shared<NormalisedRotatingSource>( std::move( made.species ),
						std::move( made.omega ), std::move( made.ggPrime ),
						parameters.referenceRadius, psiAxis, parameters.mu0,
						RotatingSource::Closure::Automatic, rotatingGauge( parameters ) );
					if ( lookup.anyInFlux() )
						built->setProfilesInFlux( lookup.fluxLabels() );
					if ( closureBracket )
						built->setSpeciesClosure( SpeciesClosure{ config.anisotropy.species,
							config.anisotropy.pinnedSpecies, config.anisotropy.fraction, closureBracket } );
					return built;
				};

				std::pair<double, double> range{ 0.0, 1.0 };
				if ( config.labelExtension.smooth )
				{
					auto const constant = std::dynamic_pointer_cast<ConstantProfile const>( pieces.ggPrime );
					if ( pieces.ggPrime && !( constant && constant->value() == 0.0 ) )
						throw ConfigError( configFileName, "source.GGPrime", "must be zero beside [source.extension] "
						                   "Type = \"smooth\": a box mirror's g g' is, and its extension past the "
						                   "labels is not designed (SMOOTH-LABEL-EXTENSION-PLAN.md section 3)" );
					std::array<bool, 2> const jumps = labelJumps( *guarded( [ & ]() { return build( pieces ); },
						configFileName, "source.species" ), config.labelExtension );
					range = extendPastLabels( pieces, config.labelExtension, jumps, configFileName );
				}

				return guarded( [ & ]() -> std::shared_ptr<NormalisedSource>
				{
					auto built = build( std::move( pieces ) );
					if ( range.first != 0.0 || range.second != 1.0 )
						built->setPlasmaSupportRange( range.first, range.second );
					return built;
				}, configFileName, "source.species" );
			}

			case SourceType::Soloviev:
			case SourceType::Manufactured:
				break;
		}

		// Unreachable: isNormalised() is false for both of the types above, so
		// the guard at the top has already thrown. Present for the same reason
		// the one in makeSource is.
		throw ConfigError( configFileName, "source.Type",
		                   "this source type has no normalised form" );
	}

	std::shared_ptr<CoilSet> makeCoilSet( CoilConfig const &config,
	                                      double mu0,
	                                      std::string const &configFileName )
	{
		if ( config.coils.empty() )
			return nullptr;

		auto set = std::make_shared<CoilSet>( mu0 );

		for ( std::size_t i = 0; i < config.coils.size(); ++i )
		{
			CoilParameters const &parameters = config.coils[ i ];

			// The block's own name if it has one, so a refusal points at the
			// line the author wrote rather than at an ordinal they have to
			// count out. Config gives every unnamed block "coil<i>" already,
			// so the fallback here is belt and braces.
			std::string key = "coils[" + std::to_string( i ) + "]";
			if ( !parameters.name.empty() )
				key += " (" + parameters.name + ")";

			guarded( [ & ]() -> int
			{
				set->add( Coil( parameters.centreR, parameters.centreZ,
				                parameters.halfWidth, parameters.halfHeight,
				                parameters.current ) );
				return 0;
			}, configFileName, key.c_str() );
		}

		return set;
	}

	std::vector< FreeCircuit > makeFreeCircuits( CoilConfig const &config )
	{
		std::vector< FreeCircuit > out;
		for ( std::size_t i = 0; i < config.coils.size(); ++i )
		{
			CoilParameters const &coil = config.coils[ i ];
			if ( coil.free && coil.circuit.empty() )
				out.push_back( FreeCircuit{ coil.name, { i }, { 1.0 } } );
		}
		for ( CircuitParameters const &circuit : config.circuits )
		{
			if ( !circuit.free )
				continue;
			FreeCircuit one;
			one.name = circuit.name;
			for ( CircuitMember const &member : circuit.members )
			{
				one.coils.push_back( member.index );
				one.multipliers.push_back( member.multiplier );
			}
			out.push_back( one );
		}
		return out;
	}

	std::shared_ptr<ConductorField const>
		makeConductorField( CoilConfig const &coils,
		                    ConductorConfig const &conductors,
		                    double mu0,
		                    std::string const &configFileName )
	{
		// Two ways to mean "nothing to subtract", and both return null rather
		// than an empty field: a caller distinguishes them only by which it
		// gets, and an empty ConductorField would still be a non-null pointer
		// the solver would take and then shift everything by exactly zero --
		// paying the whole cache for a field that is identically nought.
		if ( !conductors.subtracts() || coils.coils.empty() )
			return nullptr;

		auto field = std::make_shared<ConductorField>( mu0 );

		if ( conductors.quadratureOrder != 0 )
			field->setQuadratureOrder( conductors.quadratureOrder );

		for ( std::size_t i = 0; i < coils.coils.size(); ++i )
		{
			CoilParameters const &parameters = coils.coils[ i ];

			// The block's own name, as makeCoilSet() does it and for the same
			// reason: a refusal points at the line the author wrote.
			std::string key = "coils[" + std::to_string( i ) + "]";
			if ( !parameters.name.empty() )
				key += " (" + parameters.name + ")";

			guarded( [ & ]() -> int
			{
				if ( conductors.model != ConductorModel::Filament )
				{
					field->add( Coil( parameters.centreR, parameters.centreZ,
					                  parameters.halfWidth,
					                  parameters.halfHeight,
					                  parameters.current ) );
					return 0;
				}

				Coil const rectangle( parameters.centreR, parameters.centreZ,
				                      parameters.halfWidth,
				                      parameters.halfHeight,
				                      parameters.current );

				/*
				 * THE STACK, IN THE ORDER THE SCHEMA PROMISES: the block's own
				 * FilamentsR / FilamentsZ first, then [conductors]
				 * FilamentSize, then the single filament at the centre.
				 *
				 * THE LAST OF THOSE IS THE DEFAULT AND MUST STAY THE DEFAULT.
				 * A rectangle collapsed to one point at its centre carrying the
				 * total current is the only collapse that conserves what the
				 * far field depends on, and MEASUREMENTS.md M-154 reproduces
				 * `freegs4e`'s F_diiid_conventional to 2.8e-05 *because* that
				 * code carries POINT filaments at exactly these centres.
				 * Subdividing moves MEQ towards the real winding and AWAY from
				 * that reference, so it is a key rather than an improvement.
				 */
				int nR = 1;
				int nZ = 1;
				if ( parameters.stackGiven() )
				{
					nR = parameters.filamentsR;
					nZ = parameters.filamentsZ;
				}
				else if ( conductors.filamentSize > 0.0 )
					filamentStackSize( rectangle, conductors.filamentSize,
					                   nR, nZ );

				for ( CurrentFilament const &one
				      : filamentStack( rectangle, nR, nZ ) )
					field->add( one );
				return 0;
			}, configFileName, key.c_str() );
		}

		return field;
	}

	std::unique_ptr< Anisotropy const > makeAnisotropy( SourceConfig const &config, std::string const &configFileName )
	{
		AnisotropyConfig const &posed = config.anisotropy;
		if ( !posed.given )
			return nullptr;
		if ( posed.isClosure() )
			return std::make_unique< TabulatedFieldAnisotropy const >(
				loadClosureTable( config, posed.pressureFile, "PressureFile", configFileName ), posed.fraction );

		auto const table = [ &configFileName ]( std::string const &file, std::string const &key )
		{
			try
			{
				return SplineProfile::fromFile( file );
			}
			catch ( std::exception const &error )
			{
				throw ConfigError( configFileName, "source.anisotropy." + key,
				                   "could not read the profile file '" + file + "': " + error.what() );
			}
		};
		SplineProfile flux = table( posed.fluxShapeFile, "FluxShapeFile" );
		SplineProfile axial = table( posed.axialShapeFile, "AxialShapeFile" );
		double const edge = config.axialEdge;
		std::pair< double, double > const zSupport = axial.domain();
		if ( !( zSupport.first >= -edge && zSupport.second <= edge ) )
			throw ConfigError( configFileName, "source.anisotropy.AxialShapeFile",
				"spans z = " + std::to_string( zSupport.first ) + " to " + std::to_string( zSupport.second )
				+ ", and the box ends at |z| = AxialEdge = " + std::to_string( edge ) + ": Delta is "
				"mu0 sum_s ( p_par - p_perp )/B^2, zero where there is no plasma. Tabulate h( z ) "
				"inside the box; it is zero outside its first and last knot" );
		return std::make_unique< SeparableAnisotropy const >( posed.amplitude, std::move( flux ), std::move( axial ) );
	}

	std::shared_ptr< ConductorField const > vacuumField( Configuration const &config )
	{
		double const mu0 = config.getSource().permeability();
		std::shared_ptr< ConductorField const > field
			= makeConductorField( config.getCoils(), config.getConductors(), mu0 );
		if ( !field )
		{
			// Meshed conductors: their rectangles, evaluated.
			auto rectangles = std::make_shared< ConductorField >( mu0 );
			if ( std::shared_ptr< CoilSet > const set = makeCoilSet( config.getCoils(), mu0 ) )
				for ( Coil const &coil : set->coils() )
					rectangles->add( coil );
			field = rectangles;
		}
		return field;
	}

	double innerExtensionRoom( Configuration const &config )
	{
		std::shared_ptr< ConductorField const > const field = vacuumField( config );
		if ( field->empty() )
			throw ConfigError( config.getFileName(), "source.extension", "takes the inner label's width from the "
			                   "room the [[coils]]' vacuum field leaves between it and the axis, and the "
			                   "configuration has no [[coils]]" );
		LabelExtensionConfig const &e = config.getSource().labelExtension;
		double const inner = field->psi( e.innerRadius, config.getSource().axisPoint.z );
		double const outer = field->psi( e.outerRadius, config.getBoundary().limiter.z );
		return inner/( outer - inner );
	}

	bool boxEndsMeshed( Configuration const &config )
	{
		MeshGeneratorConfig const &g = config.getMesh().generate;
		return config.getSource().supportIsBox() && g.given && g.alignPlasma && g.plasmaGiven;
	}

	std::vector< ThroatPolygon > throatPolygonsOf( Configuration const &config )
	{
		if ( !boxEndsMeshed( config ) )
			throw std::invalid_argument( "meq::throatPolygonsOf: the configuration's box ends are not meshed "
			                             "([source] SupportShape = \"box\" beside [mesh.generate] AlignPlasma "
			                             "and the plasma box)" );
		MeshGeneratorConfig const &g = config.getMesh().generate;
		double const edge = config.getSource().axialEdge;
		return { throatPlane( -edge, g.plasmaRMax, g.radius ), throatPlane( edge, g.plasmaRMax, g.radius ) };
	}
}
