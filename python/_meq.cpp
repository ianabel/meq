/*
 * _meq -- the `meq` Python package's extension: meq::Run, from Python.
 *
 * A THIRD FRONT END ON THE ONE RUN, beside `meq` and `meq-convert`, and not a
 * second driver (PYTHON-PLAN.md). Equilibrium( path ) is `meq path`, a phase
 * at a time: construction is meq::Run::prepare(), solve() and write() its
 * namesakes, and a run made through it writes what `meq` writes, coefficient
 * for coefficient -- PythonDriverParity holds that. python/meq/__init__.py is
 * what a user imports; this module is private to it.
 *
 * THE GIL IS HELD FOR THE WHOLE RUN, and the module does not declare
 * py::mod_gil_not_used(). That is MaNTA's reasoning
 * (../../manta/src/Python.cpp, above PYBIND11_MODULE) and it applies here:
 * meq_core has statics nobody has audited for a free-threaded caller, and
 * OpenMP's threads are not Python's, so holding the GIL costs a sequential
 * caller nothing.
 *
 * THE REPORT GOES TO THE PROCESS'S STDOUT AND STDERR, file descriptors 1 and
 * 2, as `meq`'s does: printed in a terminal, not captured by a notebook.
 * Python's own buffered stdout is flushed before each phase so the two
 * interleave in the order they were written.
 */

#include <pybind11/pybind11.h>
#include <pybind11/eval.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <toml.hpp>

#include "meq_version.hpp"

#include "meq/Accuracy.hpp"
#include "meq/BandTable.hpp"
#include "meq/BuildInfo.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/ContentSource.hpp"
#include "meq/DistributionMoments.hpp"
#include "meq/HeldInput.hpp"
#include "meq/Run.hpp"
#include "meq/SessionInput.hpp"
#include "meq/TransportCells.hpp"

#include <algorithm>
#include <iterator>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <system_error>
#include <type_traits>
#include <variant>

#include <unistd.h>
#include <string>
#include <utility>
#include <vector>

namespace py = pybind11;

namespace
{
	/// meq.Error and its three kinds, one per failing exit code. The run has
	/// already said why on stderr; the exception says which kind.
	struct Failure : std::runtime_error
	{
		using std::runtime_error::runtime_error;
	};
	struct ConfigFailure : Failure
	{
		using Failure::Failure;
	};
	struct SolveFailure : Failure
	{
		using Failure::Failure;
	};
	struct OutputFailure : Failure
	{
		using Failure::Failure;
	};

	/// A phase's exit code as Python sees it: nothing for success and for an
	/// inverse best fit, which is a status and not a failure, and an exception
	/// for the rest.
	void raiseFor( int code, char const *phase )
	{
		std::fflush( stdout );
		std::fflush( stderr );
		std::string const where = std::string( "meq: " ) + phase + "() ";
		switch ( code )
		{
			case meq::Solved:
			case meq::TargetsNotMet:
				return;
			case meq::ConfigurationError:
				throw ConfigFailure( where + "refused the configuration, or could "
				                     "not set the run up from it (exit code 1); "
				                     "the reason is on stderr" );
			case meq::SolveFailed:
				throw SolveFailure( where + "did not converge, or refused the answer "
				                    "it converged to (exit code 2); the reason is on stderr" );
			case meq::OutputFailed:
				throw OutputFailure( where + "could not write the output "
				                     "(exit code 3); the reason is on stderr" );
			default:
				throw Failure( where + "ended with exit code "
				               + std::to_string( code ) );
		}
	}

	/// Python's stdout before the run's, so a caller's print() and the
	/// report come out in the order they were made.
	void flushPython()
	{
		py::module_::import( "sys" ).attr( "stdout" ).attr( "flush" )();
	}

	/*
	 * Python -> toml, recursively: ../../manta/src/PyToml.hpp's tomlFromPy(),
	 * so a dict means here what it means to a MaNTA Runner.
	 *
	 * BOOL BEFORE INT, because Python's bool is an int, and the other order
	 * turns True into 1. AN INTEGRAL FLOAT STAYS A FLOAT, because TOML tells 1
	 * from 1.0 and so does the configuration's reader. A NUMPY SCALAR is
	 * unwrapped through item() and tested again: np.float64 subclasses float
	 * and would pass anyway, which is the trap, since np.float32 and every
	 * np.int* subclass nothing.
	 */
	toml::value tomlFromPy( py::handle obj )
	{
		if ( py::isinstance<py::bool_>( obj ) )
			return toml::value( py::cast<bool>( obj ) );
		if ( py::isinstance<py::int_>( obj ) )
			return toml::value( py::cast<std::int64_t>( obj ) );
		// EVERY DIGIT: from_dict() formats the document as text, and toml11
		// writes a float at the stream's default six significant figures
		// unless the value carries a precision, which would hand the run a
		// coil current or a label radius rounded. max_digits10 round-trips a
		// double exactly.
		if ( py::isinstance<py::float_>( obj ) )
			return toml::value( py::cast<double>( obj ),
			                    toml::floating_format_info{ toml::floating_format::defaultfloat,
			                                                std::numeric_limits<double>::max_digits10, "" } );
		if ( py::isinstance<py::str>( obj ) )
			return toml::value( py::cast<std::string>( obj ) );

		if ( py::isinstance<py::dict>( obj ) )
		{
			toml::table table;
			for ( auto const &item : py::reinterpret_borrow<py::dict>( obj ) )
				table.emplace( py::cast<std::string>( py::str( item.first ) ),
				               tomlFromPy( item.second ) );
			return toml::value( std::move( table ) );
		}

		if ( py::isinstance<py::list>( obj ) || py::isinstance<py::tuple>( obj ) )
		{
			toml::array array;
			for ( auto const &item : py::reinterpret_borrow<py::sequence>( obj ) )
				array.push_back( tomlFromPy( item ) );
			return toml::value( std::move( array ) );
		}

		if ( py::hasattr( obj, "item" ) )
			return tomlFromPy( obj.attr( "item" )() );

		throw std::invalid_argument(
			"meq: cannot express a Python "
			+ py::cast<std::string>( py::str( py::type::of( obj ).attr( "__name__" ) ) )
			+ " as a TOML value. A configuration holds booleans, integers, "
			  "floats, strings, and lists or dicts of those." );
	}

	/// The options a Python caller may set: the process-level ones meq's
	/// command line sets, less the device. mfem::Device is process-wide and
	/// configured once, so it is not an argument of one equilibrium among
	/// several in a process.
	/// A BandTable's array as BandProfile's row-major block: shape ( n, ) is
	/// one component a knot, ( n, m ) m of them -- a per-surface block,
	/// MEQ's request for a distribution function on a fixed ( E, mu ) grid
	/// (the user's decision DM3), which the map takes at any width.
	std::vector<double> block( py::handle values, std::size_t knots, std::size_t &width, char const *name )
	{
		py::array_t<double, py::array::c_style | py::array::forcecast> const a
			= py::array_t<double, py::array::c_style | py::array::forcecast>::ensure( values );
		if ( !a )
			throw py::value_error( std::string( "meq.BandTable: " ) + name + " is not an array of numbers" );
		std::size_t const columns = a.ndim() == 1 ? 1 : ( a.ndim() == 2 ? static_cast<std::size_t>( a.shape( 1 ) ) : 0 );
		if ( columns == 0 || static_cast<std::size_t>( a.shape( 0 ) ) != knots )
			throw py::value_error( std::string( "meq.BandTable: " ) + name + " must be shaped ( "
			                       + std::to_string( knots ) + ", ) or ( " + std::to_string( knots )
			                       + ", m ), one row a knot" );
		if ( width != 0 && columns != width )
			throw py::value_error( "meq.BandTable: value and derivative must have one shape" );
		width = columns;
		return std::vector<double>( a.data(), a.data() + a.size() );
	}

	/// A BandProfile's block back as numpy, ( n, ) at width 1.
	py::array_t<double> blockArray( std::vector<double> const &values, meq::BandProfile const &band )
	{
		std::vector<py::ssize_t> shape = { static_cast<py::ssize_t>( band.size() ) };
		if ( band.width != 1 )
			shape.push_back( static_cast<py::ssize_t>( band.width ) );
		py::array_t<double> out( shape );
		std::copy( values.begin(), values.end(), out.mutable_data() );
		return out;
	}

	/// The constructors' `profiles`: slot to meq.Table, or to meq.BandTable,
	/// which the run extends to the labels (meq::RunOptions::bandProfiles).
	void splitProfiles( py::dict const &profiles, meq::ProfileTables &tables, meq::BandProfiles &bands )
	{
		for ( auto const &item : profiles )
		{
			std::string const slot = py::cast<std::string>( item.first );
			if ( py::isinstance<meq::BandProfile>( item.second ) )
				bands[ slot ] = py::cast<meq::BandProfile>( item.second );
			else if ( py::isinstance<meq::ProfileTable>( item.second ) )
				tables[ slot ] = py::cast<meq::ProfileTable>( item.second );
			else
				throw py::type_error( "meq: profiles[\"" + slot + "\"] must be a meq.Table or a meq.BandTable" );
		}
	}

	meq::RunOptions optionsFrom( bool meshReady, bool gridFunctions, bool vtk,
	                             bool profile, py::dict const &profiles,
	                             std::optional<int> reproducible )
	{
		if ( reproducible && *reproducible < 0 )
			throw ConfigFailure( "meq: trace_solver_reproducible is 0 for off or a count N > 0, not "
			                     + std::to_string( *reproducible ) );
		meq::RunOptions options;
		options.traceSolverReproducible = reproducible;
		options.version = MEQ_VERSION;
		splitProfiles( profiles, options.profiles, options.bandProfiles );
		options.meshReady = meshReady;
		options.wantGridFunctions = gridFunctions;
		options.wantVtk = vtk;
		options.wantProfile = profile;
		return options;
	}

	/**
	 * ONE EQUILIBRIUM, SOLVED AS OFTEN AS ITS PROFILES CHANGE.
	 *
	 * The first solve() is the run construction prepared. EACH LATER ONE IS A
	 * NEW meq::Run, RESTARTED EXACTLY FROM THE LAST: the current run writes
	 * its state to a private .nc (Run::writeRestart()), and the new one is
	 * prepared from the same configuration with that file as its
	 * [initialguess] and the profiles as they now stand -- the whole iterate
	 * ( q, psi, psihat ), labels and exterior coefficients, on the same mesh,
	 * through the restart path `meq` itself takes. The new run replaces the
	 * current one only if it solves, so a solve that fails leaves this object
	 * as it was: its state, its profiles' effect, what write() writes.
	 */
	class Equilibrium
	{
		public:
			explicit Equilibrium( meq::RunOptions const &optionsIn )
				: options( optionsIn ), run( std::make_unique<meq::Run>( optionsIn ) )
			{
				flushPython();
				raiseFor( run->prepare(), "Equilibrium" );
			}

			~Equilibrium()
			{
				if ( !scratch.empty() )
				{
					std::error_code ignored;
					std::filesystem::remove_all( scratch, ignored );
				}
			}

			Equilibrium( Equilibrium const & ) = delete;
			Equilibrium &operator=( Equilibrium const & ) = delete;

			/// Replace one profile from the next solve() on. Checked there,
			/// where the source is built, as at construction.
			void setProfile( std::string const &slot, meq::ProfileTable const &table )
			{
				options.bandProfiles.erase( slot );
				options.profiles[ slot ] = table;
				profilesChanged = true;
			}

			/// A band table, which the run extends to the labels.
			void setBandProfile( std::string const &slot, meq::BandProfile const &band )
			{
				options.profiles.erase( slot );
				options.bandProfiles[ slot ] = band;
				profilesChanged = true;
			}

			void solve()
			{
				flushPython();
				if ( !solved )
				{
					// Profiles set before the first solve: the prepared run
					// built its source without them, so it is prepared again,
					// cold, as construction would have been.
					if ( profilesChanged )
					{
						auto fresh = std::make_unique<meq::Run>( options );
						raiseFor( fresh->prepare(), "solve" );
						run = std::move( fresh );
					}
					raiseFor( run->solve(), "solve" );
					solved = true;
					profilesChanged = false;
					return;
				}

				if ( !stateWritten )
					writeState( "solve" );
				meq::RunOptions again = options;
				again.restartFrom = scratchDirectory() + "/state.nc";
				// AN R_midplane TABLE IS HELD AT THE LAST ANSWER'S CROSSING, so
				// solving again with the tables unchanged moves the map to the
				// new answer's: the held map's outer loop. A support that is not
				// a box has no crossing to hold, and the source factory refuses
				// the table by its key, source.SupportShape.
				for ( auto const &entry : options.profiles )
					if ( entry.second.abscissa == meq::ProfileAbscissa::RMidplane )
					{
						if ( run->supportIsBox() )
							again.heldCrossing = crossingOrRaise();
						break;
					}
				auto next = std::make_unique<meq::Run>( again );
				raiseFor( next->prepare(), "solve" );
				raiseFor( next->solve(), "solve" );
				run = std::move( next );
				profilesChanged = false;
				stateWritten = false;
				written = false;
			}

			/// True unless an inverse solve wrote its best fit with the
			/// targets unmet, which `meq` reports as exit code 4.
			bool write()
			{
				flushPython();
				int const code = run->write();
				raiseFor( code, "write" );
				written = true;
				return code == meq::Solved;
			}

			/**
			 * THE .nc OF THE SOLVED STATE, IN MEMORY (PYTHON-PLAN.md, PY-4):
			 * what write() wrote, or, before any write(), the private state
			 * file a re-solve restarts from, written now and kept for it. The
			 * same write phase either way, so the same numbers.
			 */
			std::shared_ptr<meq::Dataset const> dataset()
			{
				if ( !solved )
					throw Failure( "meq: there is no solved state to read: solve() first" );
				if ( !written && !stateWritten )
					writeState( "results" );
				return run->dataset();
			}

			/// The solved state's _surfaces.nc, written privately if write()
			/// wrote none.
			std::shared_ptr<meq::Dataset const> surfaces()
			{
				if ( !solved )
					throw Failure( "meq: there is no solved state to read: solve() first" );
				return translated( [ & ]() { return run->fluxSurfaces( surfacesFile() ); } );
			}

			std::vector<std::pair<std::string, std::vector<double>>>
			surfacesAt( std::vector<double> const &labels )
			{
				if ( !solved )
					throw Failure( "meq: there is no solved state to read: solve() first" );
				return translated( [ & ]() { return run->fluxSurfacesAt( labels, surfacesFile() ); } );
			}

			/// A box mirror's lines at labels, in the label named.
			meq::Run::MirrorSurfaces mirrorAt( std::vector<double> const &labels,
			                                   std::string const &label )
			{
				if ( !solved )
					throw Failure( "meq: there is no solved state to read: solve() first" );
				return translated( [ & ]() { return run->mirrorSurfacesAt( labels, label, surfacesFile() ); } );
			}

			bool isMirror() const
			{
				return run->supportIsBox();
			}

			/// The solved state's fields at points, as the .nc's grid has them.
			meq::Run::Samples at( std::vector<double> const &radius,
			                      std::vector<double> const &z )
			{
				if ( !solved )
					throw Failure( "meq: there is no solved state to read: solve() first" );
				if ( radius.size() != z.size() )
					throw Failure( "meq: at() takes as many R as Z, and has "
					               + std::to_string( radius.size() ) + " and "
					               + std::to_string( z.size() ) );
				if ( radius.empty() )
					return meq::Run::Samples();
				return run->sampleAt( radius, z );
			}

			/// The solved state's midplane crossing, R_0( Psi ).
			std::vector<meq::Knot> crossing()
			{
				return crossingOrRaise();
			}

		private:
			std::vector<meq::Knot> crossingOrRaise()
			{
				try
				{
					return run->midplaneCrossing();
				}
				catch ( std::logic_error const &error )
				{
					throw ConfigFailure( std::string( "meq: " ) + error.what() );
				}
				catch ( std::runtime_error const &error )
				{
					throw SolveFailure( std::string( "meq: the answer has no single midplane "
					                                 "crossing: " ) + error.what() );
				}
			}

			std::string surfacesFile()
			{
				return scratchDirectory() + "/state_surfaces.nc";
			}

			/// A library refusal as the exception it is in Python: a question
			/// this state cannot answer is meq.ConfigError, a label outside
			/// the cut or an extraction that fails meq.Error.
			template <typename Call>
			static auto translated( Call const &call ) -> decltype( call() )
			{
				try
				{
					return call();
				}
				catch ( std::logic_error const &error )
				{
					if ( dynamic_cast<std::domain_error const *>( &error ) )
						throw Failure( std::string( "meq: " ) + error.what() );
					throw ConfigFailure( std::string( "meq: " ) + error.what() );
				}
				catch ( std::runtime_error const &error )
				{
					throw Failure( std::string( "meq: no flux surfaces: " ) + error.what() );
				}
			}

			/// The state, to the private file a re-solve restarts from.
			void writeState( char const *phase )
			{
				raiseFor( run->writeRestart( scratchDirectory() + "/state" ), phase );
				stateWritten = true;
			}

			meq::RunOptions options;
			std::unique_ptr<meq::Run> run;
			bool solved = false;
			bool profilesChanged = false;
			/// Whether this run's state file, and whether its write(), are written.
			bool stateWritten = false;
			bool written = false;
			std::string scratch;

			/// A directory of this object's own for its restart file, made on
			/// the first re-solve and removed with the object.
			std::string const &scratchDirectory()
			{
				if ( scratch.empty() )
				{
					static int made = 0;
					std::filesystem::path const path = std::filesystem::temp_directory_path()
						/ ( "meq-" + std::to_string( ::getpid() ) + "-" + std::to_string( made++ ) );
					std::filesystem::create_directories( path );
					scratch = path.string();
				}
				return scratch;
			}
	};
}

namespace
{
	/// A snapshot as Python holds it: the value meq::Run::snapshot() returned,
	/// shared, so no later resolve() changes it.
	struct Snapshot
	{
		std::shared_ptr<meq::EquilibriumSnapshot const> held;
	};

	/**
	 * A SESSION: ONE LIVE meq::Run, RE-SOLVED IN MEMORY (MANTA-EQUILIBRIUM-
	 * PLAN.md section 4.1 and section 8.4, MC-4). Constructed, it prepares and
	 * solves; resolve() replaces tables and solves again warm, on the run's own
	 * mesh, forms and solver, transactionally -- a resolve that fails leaves the
	 * session as it was. A snapshot() is a value: its state, labels and, beside
	 * a box, its open field lines at the session's frozen decisions.
	 */
	class Session
	{
		public:
			explicit Session( meq::RunOptions const &options )
				: run( std::make_unique<meq::Run>( options ) )
			{
				flushPython();
				raiseFor( run->prepare(), "Session" );
				raiseFor( run->solve(), "Session" );
			}

			void resolve( meq::SessionInput const &input, std::shared_ptr<meq::EquilibriumSnapshot const> const &warm )
			{
				flushPython();
				int code = meq::Solved;
				try
				{
					code = run->resolve( input, warm );
				}
				catch ( std::invalid_argument const &error )
				{
					throw ConfigFailure( std::string( "meq: " ) + error.what() );
				}
				raiseFor( code, "resolve" );
			}

			void releaseSpareSolver()
			{
				run->releaseSpareSolver();
			}

			void setContentChord( double theta, int uses )
			{
				run->setContentChord( theta, uses );
			}

			bool selectContentMomentOrders()
			{
				return run->selectContentMomentOrders();
			}

			/// Run::adapt(), a refusal as meq.ConfigError: a failed adapt is
			/// not raised, since the session continues on the mesh it held.
			meq::Run::AdaptReport adapt()
			{
				flushPython();
				meq::Run::AdaptReport const report = run->adapt();
				if ( report.outcome == meq::Run::AdaptReport::Outcome::Refused )
					throw ConfigFailure( "meq: this session cannot adapt: " + report.reason );
				return report;
			}

			std::uint64_t generation() const
			{
				return run->generation();
			}

			meq::Run::StateTimings stateTimings() const
			{
				return run->stateTimings();
			}

			std::shared_ptr<meq::EquilibriumSnapshot const> snapshot()
			{
				try
				{
					return run->snapshot();
				}
				catch ( std::runtime_error const &error )
				{
					throw Failure( std::string( "meq: no geometry for this state: " ) + error.what() );
				}
			}

			bool write()
			{
				flushPython();
				int const code = run->write();
				raiseFor( code, "write" );
				return code == meq::Solved;
			}

			/// Run::writeRestart(): `<stem>.nc` for the held state.
			bool writeRestart( std::string const &stem )
			{
				flushPython();
				int const code = run->writeRestart( stem );
				raiseFor( code, "write_restart" );
				return code == meq::Solved;
			}

			/// MaNTA's tier-1 response, G' dp, for each direction: the run's
			/// own call, its refusals as meq.ConfigError.
			std::vector<meq::Run::Response> applyResponse( std::vector<meq::Run::InputDirection> const &directions )
			{
				flushPython();
				try
				{
					return run->applyResponse( directions );
				}
				catch ( std::invalid_argument const &error )
				{
					throw ConfigFailure( std::string( "meq: " ) + error.what() );
				}
				catch ( std::logic_error const &error )
				{
					throw ConfigFailure( std::string( "meq: " ) + error.what() );
				}
			}

			meq::Run::ResponseInputs responseInputs() const
			{
				return run->responseInputs();
			}

		private:
			std::unique_ptr<meq::Run> run;
	};

	/*
	 * apply_response()'s directions: a dict, or a list of them, each with
	 * any of "contents" {ion: meq.BandTable of moments}, "angular_momentum"
	 * (a meq.BandTable of moments), "ion_temperature" and
	 * "electron_temperature" (meq.BandTable), "bands" {slot: meq.BandTable}
	 * and "tables" {slot: entries}, as meq::Run::InputDirection.
	 */
	meq::Run::InputDirection inputDirection( py::dict const &from )
	{
		static char const *const known[] = { "contents", "angular_momentum", "ion_temperature",
		                                     "electron_temperature", "bands", "tables" };
		for ( auto const &item : from )
		{
			std::string const key = py::cast<std::string>( item.first );
			if ( std::find_if( std::begin( known ), std::end( known ),
			                   [ &key ]( char const *k ) { return key == k; } ) == std::end( known ) )
				throw ConfigFailure( "meq: a response direction has no part \"" + key
				                     + "\"; its parts are contents, angular_momentum, ion_temperature, "
				                     "electron_temperature, bands and tables" );
		}
		meq::Run::InputDirection out;
		auto band = [ & ]( char const *key, meq::BandProfile &to )
		{
			if ( from.contains( key ) && !from[ key ].is_none() )
				to = py::cast<meq::BandProfile>( from[ key ] );
		};
		if ( from.contains( "contents" ) && !from[ "contents" ].is_none() )
			for ( auto const &item : py::cast<py::dict>( from[ "contents" ] ) )
				out.contents[ py::cast<std::string>( item.first ) ] = py::cast<meq::BandProfile>( item.second );
		band( "angular_momentum", out.angularMomentum );
		band( "ion_temperature", out.ionTemperature );
		band( "electron_temperature", out.electronTemperature );
		if ( from.contains( "bands" ) && !from[ "bands" ].is_none() )
			for ( auto const &item : py::cast<py::dict>( from[ "bands" ] ) )
				out.bands[ py::cast<std::string>( item.first ) ] = py::cast<meq::BandProfile>( item.second );
		if ( from.contains( "tables" ) && !from[ "tables" ].is_none() )
			for ( auto const &item : py::cast<py::dict>( from[ "tables" ] ) )
				out.tables.push_back( { py::cast<std::string>( item.first ),
				                        py::cast<std::vector<double>>( item.second ) } );
		return out;
	}

	/// A meq.BandTable from a dict entry, or none.
	meq::BandProfile bandOrEmpty( py::dict const &from, char const *key )
	{
		if ( !from.contains( key ) || from[ key ].is_none() )
			return {};
		return py::cast<meq::BandProfile>( from[ key ] );
	}

	/// @a from as a dict that has every one of @a needed and nothing that is
	/// neither there nor in @a allowed, or a refusal naming the entry.
	py::dict partsOf( py::handle from, std::string const &whose, std::vector<std::string> const &needed,
	                  std::vector<std::string> const &allowed )
	{
		py::dict const out = py::cast<py::dict>( from );
		for ( std::string const &key : needed )
			if ( !out.contains( key.c_str() ) )
				throw ConfigFailure( "meq: " + whose + " states no \"" + key + "\"" );
		for ( auto const &item : out )
		{
			std::string const key = py::cast<std::string>( item.first );
			if ( std::find( needed.begin(), needed.end(), key ) == needed.end()
			     && std::find( allowed.begin(), allowed.end(), key ) == allowed.end() )
				throw ConfigFailure( "meq: " + whose + " has no part \"" + key + "\"" );
		}
		return out;
	}

	/// @a make()'s answer, an argument it cannot take refused as a
	/// configuration's.
	template <typename Make>
	auto refusing( Make const &make )
	{
		try
		{
			return make();
		}
		catch ( std::invalid_argument const &error )
		{
			throw ConfigFailure( std::string( "meq: " ) + error.what() );
		}
	}

	/// An array of any shape as its numbers, the last index fastest.
	std::vector<double> flat( py::handle from )
	{
		auto const array = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure( from );
		if ( !array )
			throw py::error_already_set();
		return std::vector<double>( array.data(), array.data() + array.size() );
	}

	/*
	 * resolve()'s arguments as a meq::SessionInput: `profiles` as the
	 * constructors take them, `species` as {name: {"maxwellians": [{"content",
	 * "density", "temperature", "rotation"}, ...], "numerical": {"degree",
	 * "open_below", "cells", "values", "slopes", "temperature"}}} with every
	 * profile a meq.BandTable on the band -- a content as its moments --
	 * and `angular_momentum` the angular momentum's moments, a meq.BandTable:
	 * the content of DM3 under route A; and `held` a held plasma's fields
	 * (SessionInput::held), {"faces", "degree", "heights", "potential",
	 * "rotation", "midplane_radius", "field_nodes", "potential_nodes",
	 * "margin"}, the last three with defaults, every profile then on the
	 * transport cells' nodes.
	 */
	meq::SessionInput sessionInput( py::dict const &profiles, py::object const &species,
	                                py::object const &angularMomentum, py::object const &heldFields )
	{
		meq::SessionInput input;
		splitProfiles( profiles, input.profiles, input.bandProfiles );
		if ( !species.is_none() )
			for ( auto const &item : py::cast<py::dict>( species ) )
			{
				std::string const name = py::cast<std::string>( item.first );
				py::dict const content = py::cast<py::dict>( item.second );
				meq::SpeciesContent &out = input.species[ name ];
				if ( content.contains( "maxwellians" ) )
					for ( py::handle one : py::cast<py::list>( content[ "maxwellians" ] ) )
					{
						py::dict const m = py::cast<py::dict>( one );
						meq::AnalyticMaxwellian maxwellian;
						maxwellian.content = bandOrEmpty( m, "content" );
						maxwellian.density = bandOrEmpty( m, "density" );
						maxwellian.temperature = bandOrEmpty( m, "temperature" );
						maxwellian.rotation = bandOrEmpty( m, "rotation" );
						out.maxwellians.push_back( maxwellian );
					}
				if ( content.contains( "numerical" ) && !content[ "numerical" ].is_none() )
				{
					std::string const whose = "species \"" + name + "\"'s numerical part";
					py::dict const f = partsOf( content[ "numerical" ], whose,
						{ "degree", "open_below", "cells", "values", "slopes" }, { "temperature" } );
					out.numerical.degree = py::cast<int>( f[ "degree" ] );
					for ( py::handle one : f[ "open_below" ] )
						out.numerical.openBelow.push_back( py::cast<bool>( one ) ? 1 : 0 );
					out.numerical.cells = flat( f[ "cells" ] );
					out.numerical.values = flat( f[ "values" ] );
					out.numerical.slopes = flat( f[ "slopes" ] );
					if ( f.contains( "temperature" ) && !f[ "temperature" ].is_none() )
						out.numerical.temperature = flat( f[ "temperature" ] );
				}
			}
		if ( !angularMomentum.is_none() )
			input.angularMomentum = py::cast<meq::BandProfile>( angularMomentum );
		if ( !heldFields.is_none() )
		{
			py::dict const h = partsOf( heldFields, "a held plasma",
				{ "faces", "degree", "heights", "potential", "rotation", "midplane_radius" },
				{ "field_nodes", "potential_nodes", "margin" } );
			meq::HeldFields &held = input.held;
			held.faces = flat( h[ "faces" ] );
			held.degree = py::cast<int>( h[ "degree" ] );
			std::vector<double> const heights = flat( h[ "heights" ] );
			if ( heights.size() != 2 )
				throw ConfigFailure( "meq: a held plasma's heights are the two its potential's block runs between, m" );
			held.low = heights[ 0 ];
			held.high = heights[ 1 ];
			held.potential = py::cast<meq::BandProfile>( h[ "potential" ] );
			held.rotation = py::cast<meq::BandProfile>( h[ "rotation" ] );
			held.midplaneRadius = py::cast<meq::BandProfile>( h[ "midplane_radius" ] );
			if ( h.contains( "field_nodes" ) )
				held.fieldNodes = py::cast<std::size_t>( h[ "field_nodes" ] );
			if ( h.contains( "potential_nodes" ) )
				held.potentialNodes = py::cast<std::size_t>( h[ "potential_nodes" ] );
			if ( h.contains( "margin" ) )
				held.margin = py::cast<double>( h[ "margin" ] );
			// Empty faces are the mode not stated, which a caller who wrote
			// `held` did not mean.
			if ( held.empty() )
				throw ConfigFailure( "meq: a held plasma's faces are empty" );
		}
		return input;
	}
}

namespace
{
	/// Numbers as a numpy array of @a shape; text as a str, or a list of them.
	template <typename T>
	py::object numbers( std::vector<T> const &values, std::vector<py::ssize_t> const &shape )
	{
		py::array_t<T> out( shape );
		std::copy( values.begin(), values.end(), out.mutable_data() );
		return std::move( out );
	}

	/// Route A's outputs on a family's lines, as Snapshot.content_lines
	/// gives them: None where there are none.
	py::object contentLinesOf( std::vector<meq::EquilibriumSnapshot::ContentLine> const &lines )
	{
		if ( lines.empty() )
			return py::none();
		py::ssize_t const n = static_cast<py::ssize_t>( lines.size() );
		py::ssize_t const nodes = static_cast<py::ssize_t>( lines.front().phi.size() );
		std::vector<double> omega, omegaX, phi, phiX, crossing;
		for ( auto const &line : lines )
		{
			crossing.push_back( line.crossing );
			omega.push_back( line.omega );
			omegaX.push_back( line.omegaX );
			phi.insert( phi.end(), line.phi.begin(), line.phi.end() );
			phiX.insert( phiX.end(), line.phiX.begin(), line.phiX.end() );
		}
		py::dict out, nHat, nHatX, nj, njX;
		for ( auto const &entry : lines.front().prefactor )
		{
			std::string const &name = entry.first;
			std::vector<double> v, vx, d, dx;
			for ( auto const &line : lines )
			{
				v.push_back( line.prefactor.at( name ) );
				vx.push_back( line.prefactorX.at( name ) );
				d.insert( d.end(), line.density.at( name ).begin(), line.density.at( name ).end() );
				dx.insert( dx.end(), line.densityX.at( name ).begin(), line.densityX.at( name ).end() );
			}
			nHat[ py::str( name ) ] = numbers( v, { n } );
			nHatX[ py::str( name ) ] = numbers( vx, { n } );
			nj[ py::str( name ) ] = numbers( d, { n, nodes } );
			njX[ py::str( name ) ] = numbers( dx, { n, nodes } );
		}
		out[ "crossing" ] = numbers( crossing, { n } );
		out[ "omega" ] = numbers( omega, { n } );
		out[ "domega_dx" ] = numbers( omegaX, { n } );
		out[ "phi_j" ] = numbers( phi, { n, nodes } );
		out[ "dphi_j_dx" ] = numbers( phiX, { n, nodes } );
		out[ "n_hat" ] = nHat;
		out[ "dn_hat_dx" ] = nHatX;
		out[ "n_j" ] = nj;
		out[ "dn_j_dx" ] = njX;
		if ( !lines.front().content.empty() )
		{
			auto const column = [ & ]( auto const &of )
			{
				std::vector<double> values;
				for ( auto const &line : lines )
					values.push_back( of( line ) );
				return numbers( values, { n } );
			};
			using Line = meq::EquilibriumSnapshot::ContentLine;
			py::dict content;
			for ( auto const &entry : lines.front().content )
				content[ py::str( entry.first ) ] = column( [ & ]( Line const &l ) { return l.content.at( entry.first ); } );
			out[ "content" ] = content;
			out[ "angular_momentum" ] = column( []( Line const &l ) { return l.angularMomentum; } );
			out[ "residual_charge" ] = column( []( Line const &l ) { return l.residualCharge; } );
		}
		return std::move( out );
	}

	/// A held plasma's lines, as Snapshot.held_lines gives them.
	py::object heldLinesOf( std::vector<meq::EquilibriumSnapshot::HeldLine> const &lines )
	{
		if ( lines.empty() )
			return py::none();
		using Line = meq::EquilibriumSnapshot::HeldLine;
		auto const column = [ & ]( auto const &of )
		{
			std::vector<double> values;
			for ( Line const &line : lines )
				values.push_back( of( line ) );
			return numbers( values, { static_cast<py::ssize_t>( lines.size() ) } );
		};
		py::dict out, content, continuation;
		for ( auto const &entry : lines.front().content )
			content[ py::str( entry.first ) ] = column( [ & ]( Line const &l ) { return l.content.at( entry.first ); } );
		for ( auto const &entry : lines.front().continuation )
			continuation[ py::str( entry.first ) ]
				= column( [ & ]( Line const &l ) { return l.continuation.at( entry.first ); } );
		for ( auto const &[ name, member ] : { std::pair{ "psi_n", &Line::psiN }, { "angular_momentum", &Line::angularMomentum },
		                                       { "residual_charge", &Line::residualCharge },
		                                       { "residual_charge_z", &Line::residualChargeZ },
		                                       { "delta_low", &Line::deltaLow }, { "delta_high", &Line::deltaHigh },
		                                       { "delta_high_z", &Line::deltaHighZ }, { "mirror_margin", &Line::mirrorMargin },
		                                       { "mirror_margin_z", &Line::mirrorMarginZ } } )
			out[ name ] = column( [ member ]( Line const &l ) { return l.*member; } );
		out[ "content" ] = content;
		out[ "continuation" ] = continuation;
		return std::move( out );
	}

	py::object valuesToPython( meq::DatasetValues const &values,
	                           std::vector<py::ssize_t> const &shape )
	{
		return std::visit( [ & ]( auto const &held ) -> py::object
		{
			using Element = typename std::decay_t<decltype( held )>::value_type;
			if constexpr ( std::is_same_v<Element, std::string> )
			{
				if ( shape.empty() )
					return py::str( held.empty() ? std::string() : held.front() );
				py::list out;
				for ( std::string const &one : held )
					out.append( py::str( one ) );
				return std::move( out );
			}
			else if ( shape.empty() )
				return py::cast( held.empty() ? Element() : held.front() );
			else
				return numbers( held, shape );
		}, values );
	}

	/// A scalar attribute as a Python scalar, an array of several as numpy.
	py::object attributeToPython( meq::DatasetAttribute const &attribute )
	{
		return std::visit( [ & ]( auto const &held ) -> py::object
		{
			using Held = std::decay_t<decltype( held )>;
			if constexpr ( std::is_same_v<Held, std::string> )
				return py::str( held );
			else if ( held.size() == 1 )
				return py::cast( held.front() );
			else
				return numbers( held, { static_cast<py::ssize_t>( held.size() ) } );
		}, attribute.value );
	}

	py::dict attributesToPython( std::vector<meq::DatasetAttribute> const &attributes )
	{
		py::dict out;
		for ( meq::DatasetAttribute const &one : attributes )
			out[ py::str( one.name ) ] = attributeToPython( one );
		return out;
	}

	std::vector<py::ssize_t> shapeOf( meq::Dataset const &data,
	                                  meq::DatasetVariable const &variable )
	{
		std::vector<py::ssize_t> shape;
		for ( std::string const &one : variable.dimensions )
			shape.push_back( static_cast<py::ssize_t>( data.dimension( one ) ) );
		return shape;
	}

	/// The whole root group: {"dimensions", "variables", "attributes"}, each
	/// variable {"dimensions", "values", "attributes"}.
	py::dict datasetToPython( meq::Dataset const &data )
	{
		py::dict dimensions;
		for ( auto const &one : data.dimensions() )
			dimensions[ py::str( one.first ) ] = one.second;
		py::dict variables;
		for ( meq::DatasetVariable const &one : data.variables() )
		{
			py::dict variable;
			variable[ "dimensions" ] = py::tuple( py::cast( one.dimensions ) );
			variable[ "values" ] = valuesToPython( one.values, shapeOf( data, one ) );
			variable[ "attributes" ] = attributesToPython( one.attributes );
			variables[ py::str( one.name ) ] = variable;
		}
		py::dict out;
		out[ "dimensions" ] = dimensions;
		out[ "variables" ] = variables;
		out[ "attributes" ] = attributesToPython( data.attributes() );
		// The groups, each the same shape of dict: a box mirror's
		// _surfaces.nc carries its lines in `mirror`.
		py::dict groups;
		for ( meq::Dataset const &one : data.groups() )
			groups[ py::str( one.name() ) ] = datasetToPython( one );
		out[ "groups" ] = groups;
		return out;
	}

	/// The variables on the ( Z, R ) lattice and its two coordinates.
	py::dict gridToPython( meq::Dataset const &data )
	{
		py::dict out;
		for ( meq::DatasetVariable const &one : data.variables() )
		{
			std::vector<std::string> const &on = one.dimensions;
			bool const lattice = on == std::vector<std::string>{ "Z", "R" }
			                     || on == std::vector<std::string>{ "R" }
			                     || on == std::vector<std::string>{ "Z" };
			if ( lattice )
				out[ py::str( one.name ) ] = valuesToPython( one.values, shapeOf( data, one ) );
		}
		return out;
	}
}

PYBIND11_MODULE( _meq, m )
{
	m.doc() = "meq::Run from Python. Import meq, not this.";

	auto const &error = py::register_exception<Failure>( m, "Error" );
	py::register_exception<ConfigFailure>( m, "ConfigError", error.ptr() );
	py::register_exception<SolveFailure>( m, "SolveError", error.ptr() );
	py::register_exception<OutputFailure>( m, "OutputError", error.ptr() );

	m.attr( "__version__" ) = MEQ_VERSION;
	// Snapshot.lines()' dict: a key renamed is refused by name, saying what
	// it is now, where a plain dict would say only that it is absent.
	{
		py::dict scope;
		scope[ "__builtins__" ] = py::module_::import( "builtins" );
		py::exec( R"(
class Lines(dict):
    """Snapshot.lines()' columns by name: a dict that refuses a renamed key
    by name."""
    __module__ = "meq._meq"
    RENAMED = {"R_midplane": "is now 'R_mid', the flux surface's midplane radius (the band map's s = 0 node, "
                             "the _surfaces.nc's R_mid column); MaNTA's R_midplane, the gauge's crossing, where "
                             "phi = 0 and n_hat are taken, is 'R_crossing'",
               "dR_midplane_dpsi": "is now 'dR_mid_dpsi', R_mid's psi-derivative (the band map's s = 0 node, "
                                   "the _surfaces.nc's R_mid column); the gauge's crossing, where phi = 0 and "
                                   "n_hat are taken, is 'R_crossing' with 'dR_crossing_dpsi'"}

    def __missing__(self, key):
        if key in Lines.RENAMED:
            raise KeyError(f"meq: Snapshot.lines()' {key!r} {Lines.RENAMED[key]}")
        raise KeyError(key)
)", scope );
		m.attr( "Lines" ) = scope[ "Lines" ];
	}
	// [accuracy] Target's default, MEQ's accuracy (src/meq/Accuracy.hpp): what
	// a front end's own checks are bounded by.
	m.attr( "DEFAULT_ACCURACY_TARGET" ) = meq::defaultAccuracyTarget;
	m.def( "content_moments", []( meq::BandProfile const &profile )
	      {
	          return meq::ContentBasis( profile.x ).momentsOf( profile );
	      },
	      py::arg( "profile" ),
	      "The moments of a content per unit psi_n against MEQ's face-knot basis "
	      "(route A, MANTA-EQUILIBRIUM-PLAN.md section 8.5.9): int_band l_j f dpsi_n "
	      "for every basis function, f the Hermite cubic through `profile`'s values "
	      "and psi_n-slopes, its knots MaNTA's faces from 0 to 1, the band being the "
	      "whole plasma, exact; a meq.BandTable in the same layout, value[ i ] against "
	      "knot i's value function and derivative[ i ] against its slope function. "
	      "What resolve() takes as a content and as the angular momentum." );
	m.def( "transport_nodes", []( std::vector<double> const &faces, int degree )
	      {
	          std::vector<double> const nodes = refusing( [ & ] { return meq::TransportCells( faces, degree ).nodes(); } );
	          return numbers( nodes, { static_cast<py::ssize_t>( nodes.size() ) } );
	      },
	      py::arg( "faces" ), py::arg( "degree" ),
	      "The nodes of a discontinuous transport grid of `degree` on the cells between "
	      "`faces`, psi_n: degree + 1 Chebyshev nodes of the first kind in each, MaNTA's. "
	      "Where a held plasma's profiles are given (Session.resolve())." );
	m.def( "distribution_nodes", []( int degree )
	      {
	          std::vector<double> const nodes = refusing( [ & ] { return meq::distributionNodes( degree ); } );
	          return numbers( nodes, { static_cast<py::ssize_t>( nodes.size() ) } );
	      },
	      py::arg( "degree" ),
	      "The degree + 1 Gauss-Legendre nodes on [0, 1] that f_s's coefficients on a cell "
	      "are values at, across mu and from the cell's lower edge in E to its upper." );
	m.def( "potential_on_heights", []( py::array_t<double, py::array::c_style | py::array::forcecast> const &z,
	                                   py::object const &zSlope, py::object const &value, py::object const &slope,
	                                   double low, double high, std::size_t count )
	      {
	          if ( z.ndim() != 2 )
	              throw ConfigFailure( "meq.potential_on_heights: z is shaped (lines, nodes)" );
	          meq::LinePotentials lines;
	          lines.nodes = static_cast<std::size_t>( z.shape( 1 ) );
	          lines.z = flat( z );
	          lines.zSlope = flat( zSlope );
	          lines.value = flat( value );
	          lines.slope = flat( slope );
	          meq::PotentialOnHeights const out
	              = refusing( [ & ] { return meq::potentialOnHeights( lines, low, high, count ); } );
	          std::vector<py::ssize_t> const shape = { z.shape( 0 ), static_cast<py::ssize_t>( count ) };
	          return py::make_tuple( numbers( out.value, shape ), numbers( out.slope, shape ) );
	      },
	      py::arg( "z" ), py::arg( "dz_dx" ), py::arg( "value" ), py::arg( "slope" ), py::arg( "low" ),
	      py::arg( "high" ), py::arg( "count" ),
	      "phi on field lines, `value` with its psi_n-slope at the lines' own nodes at fixed "
	      "s, each shaped (lines, nodes) as `z` and its slope are, at `count` uniform "
	      "heights from `low` to `high`: (value, slope), the slope at fixed z, what a held "
	      "plasma's 'potential' is a meq.BandTable of." );
	m.def( "build_info", []()
	{
		py::dict info;
		info[ "version" ] = MEQ_VERSION;
		info[ "precision" ] = meq::realPrecision();
		info[ "device_backends" ] = meq::deviceBackends();
		info[ "description" ] = meq::buildDescription();
		return info;
	}, "The build: version and commit, precision, and device backends, as "
	   "`meq --version` and the .nc report them." );

	/*
	 * A PROFILE AS ARRAYS: knots in `abscissa`, the derivative in that variable
	 * too. THE ABSCISSA IS A REQUIRED KEYWORD AND HAS NO DEFAULT, because
	 * reading psi_n as Psi converges, at full order, to the wrong equilibrium
	 * (meq::ProfileAbscissa). Checked where the source is built, slot by slot.
	 */
	py::class_<meq::ProfileTable>( m, "Table",
		"A profile as arrays: x, the value and its derivative in x, in the "
		"abscissa named -- \"Psi\" (MEQ's normalised flux, 1 at the axis or a "
		"mirror's inner label, what a profile file is in), \"psi_n\" (1 - Psi), "
		"\"sqrt_psi_n\", \"psi\" (the poloidal flux itself, Wb/rad, which a "
		"normalised source takes only with every profile in psi), or "
		"\"R_midplane\" (m, a mirror's, held at the last answer's crossing). "
		"Units are the configuration key's." )
		.def( py::init( []( std::vector<double> const &x,
		                    std::vector<double> const &value,
		                    std::vector<double> const &derivative,
		                    std::string const &abscissa )
		      {
		          if ( value.size() != x.size() || derivative.size() != x.size() )
		              throw py::value_error(
		                  "meq.Table: x, value and derivative have lengths "
		                  + std::to_string( x.size() ) + ", "
		                  + std::to_string( value.size() ) + " and "
		                  + std::to_string( derivative.size() ) );
		          meq::ProfileTable table;
		          try
		          {
		              table.abscissa = meq::profileAbscissaNamed( abscissa );
		          }
		          catch ( std::invalid_argument const &error )
		          {
		              throw py::value_error( error.what() );
		          }
		          for ( std::size_t i = 0; i < x.size(); ++i )
		              table.knots.push_back( meq::Knot{ x[ i ], value[ i ], derivative[ i ] } );
		          return table;
		      } ),
		      py::arg( "x" ), py::arg( "value" ), py::arg( "derivative" ),
		      py::kw_only(), py::arg( "abscissa" ) )
		.def_property_readonly( "abscissa", []( meq::ProfileTable const &t )
		      { return std::string( meq::profileAbscissaName( t.abscissa ) ); } )
		.def_property_readonly( "x", []( meq::ProfileTable const &t )
		      {
		          std::vector<double> out;
		          for ( meq::Knot const &k : t.knots )
		              out.push_back( k.psi );
		          return out;
		      } )
		.def_property_readonly( "value", []( meq::ProfileTable const &t )
		      {
		          std::vector<double> out;
		          for ( meq::Knot const &k : t.knots )
		              out.push_back( k.value );
		          return out;
		      } )
		.def_property_readonly( "derivative", []( meq::ProfileTable const &t )
		      {
		          std::vector<double> out;
		          for ( meq::Knot const &k : t.knots )
		              out.push_back( k.derivative );
		          return out;
		      } )
		.def( "__repr__", []( meq::ProfileTable const &t )
		      {
		          return "meq.Table(" + std::to_string( t.knots.size() ) + " knots, abscissa=\""
		                 + meq::profileAbscissaName( t.abscissa ) + "\")";
		      } );

	/*
	 * A PROFILE ON THE BAND, the whole plasma psi_N in [ 0, 1 ], as MaNTA
	 * hands one over (PYTHON-PLAN.md PY-6; MIRROR-BAND-PLAN.md MB-0): in place
	 * of a meq.Table in `profiles` or set_profile(), read as it is
	 * (meq::bandTable()), a density or a temperature refused where it is not
	 * positive. Always in psi_N, MaNTA's own x.
	 */
	py::class_<meq::BandProfile>( m, "BandTable",
		"A profile on the band, the whole plasma psi_N in [0, 1] from the inner "
		"label to the outer: knots psi_n, and the value and its derivative in "
		"psi_n there, each shaped (n,) or, a block of m components a knot (a "
		"distribution on a fixed grid), (n, m). Its first knot must be 0 and its "
		"last 1; a density or a temperature must be positive on all of it." )
		.def( py::init( []( std::vector<double> const &x, py::handle value, py::handle derivative )
		      {
		          meq::BandProfile band;
		          band.x = x;
		          band.width = 0;
		          band.value = block( value, x.size(), band.width, "value" );
		          band.derivative = block( derivative, x.size(), band.width, "derivative" );
		          try
		          {
		              band.check( "meq.BandTable" );
		          }
		          catch ( std::invalid_argument const &error )
		          {
		              throw py::value_error( error.what() );
		          }
		          return band;
		      } ),
		      py::arg( "psi_n" ), py::arg( "value" ), py::arg( "derivative" ) )
		.def_property_readonly( "x", []( meq::BandProfile const &b ) { return b.x; } )
		.def_property_readonly( "width", []( meq::BandProfile const &b ) { return b.width; } )
		.def_property_readonly( "value", []( meq::BandProfile const &b ) { return blockArray( b.value, b ); } )
		.def_property_readonly( "derivative",
		      []( meq::BandProfile const &b ) { return blockArray( b.derivative, b ); } )
		.def( "__repr__", []( meq::BandProfile const &b )
		      {
		          return "meq.BandTable(" + std::to_string( b.size() ) + " knots of "
		                 + std::to_string( b.width ) + ", psi_n " + std::to_string( b.x.front() ) + " to "
		                 + std::to_string( b.x.back() ) + ")";
		      } );

	py::class_<Equilibrium>( m, "Equilibrium" )
		.def( py::init( []( std::string const &path, bool meshReady,
		                    bool gridFunctions, bool vtk, bool profile,
		                    py::dict const &profiles, std::optional<int> reproducible )
		      {
		          meq::RunOptions options
		              = optionsFrom( meshReady, gridFunctions, vtk, profile, profiles, reproducible );
		          options.stopFollowsTarget = true;
		          options.configPath = path;
		          return std::make_unique<Equilibrium>( options );
		      } ),
		      py::arg( "path" ), py::kw_only(),
		      py::arg( "mesh_ready" ) = false, py::arg( "grid_functions" ) = false,
		      py::arg( "vtk" ) = false, py::arg( "profile" ) = false,
		      py::arg( "profiles" ) = py::dict(), py::arg( "trace_solver_reproducible" ) = py::none(),
		      "Read a configuration file and set the run up, as `meq path` "
		      "does before it solves. `trace_solver_reproducible` is meq's "
		      "--trace-solver-reproducible: [solver] TraceSolverReproducible for "
		      "this run in place of the file's. `profiles` maps a slot -- \"Omega\", "
		      "\"GGPrime\", \"species.<Name>.Density\" or "
		      "\"species.<Name>.Temperature\", a rotating source's -- to a "
		      "meq.Table that replaces the profile the configuration gives it, or "
		      "to a meq.BandTable on the whole plasma, psi_N in [0, 1]. Raises "
		      "meq.ConfigError where meq exits 1." )
		.def_static( "from_dict",
		      []( py::dict const &config, std::string const &baseDir,
		          std::string const &name, bool meshReady, bool gridFunctions,
		          bool vtk, bool profile, py::dict const &profiles,
		          std::optional<int> reproducible )
		      {
		          meq::RunOptions options
		              = optionsFrom( meshReady, gridFunctions, vtk, profile, profiles, reproducible );
		          options.stopFollowsTarget = true;
		          options.configPath = name;
		          options.configText = toml::format( tomlFromPy( config ) );
		          options.baseDirectory = baseDir;
		          return std::make_unique<Equilibrium>( options );
		      },
		      py::arg( "config" ), py::kw_only(), py::arg( "base_dir" ) = "",
		      py::arg( "name" ) = "<dict>",
		      py::arg( "mesh_ready" ) = false, py::arg( "grid_functions" ) = false,
		      py::arg( "vtk" ) = false, py::arg( "profile" ) = false,
		      py::arg( "profiles" ) = py::dict(), py::arg( "trace_solver_reproducible" ) = py::none(),
		      "The same from a dict of the TOML's tables. Relative input paths "
		      "resolve against base_dir, as a file's do against its own "
		      "directory; empty leaves them relative to the working directory. "
		      "`name` stands for the file in messages and in the output." )
		.def( "midplane_crossing", []( Equilibrium &self )
		      {
		          std::vector<double> psi, radius, slope;
		          for ( meq::Knot const &k : self.crossing() )
		          {
		              psi.push_back( k.psi );
		              radius.push_back( k.value );
		              slope.push_back( k.derivative );
		          }
		          py::dict out;
		          out[ "Psi" ] = psi;
		          out[ "R" ] = radius;
		          out[ "dR_dPsi" ] = slope;
		          return out;
		      },
		      "The solved state's midplane crossing: R where each surface crosses "
		      "z = 0, against Psi, with its slope, as a dict of lists. A mirror's; "
		      "an R_midplane table of the next solve is held at it." )
		.def( "attributes", []( Equilibrium &self )
		      { return attributesToPython( self.dataset()->attributes() ); },
		      "The .nc's global attributes for the solved state, under its names: "
		      "psi_axis, psi_boundary, newton_iterations, the gauge and the rest. "
		      "Raises meq.Error before a solve." )
		.def( "grid", []( Equilibrium &self ) { return gridToPython( *self.dataset() ); },
		      "The .nc's ( R, Z ) lattice: R and Z, inside and extrapolated, and "
		      "every field on it -- psi, B_R, B_Z and the rest -- as numpy arrays "
		      "shaped ( Z, R ), under the .nc's names and with its NaN outside." )
		.def( "dataset", []( Equilibrium &self ) { return datasetToPython( *self.dataset() ); },
		      "The whole .nc root group in memory: {'dimensions', 'variables', "
		      "'attributes'}, each variable {'dimensions', 'values', "
		      "'attributes'}. The numbers the file holds, from the calls that "
		      "write it." )
		.def( "surfaces", []( Equilibrium &self, py::object rho, py::object label ) -> py::object
		      {
		          if ( rho.is_none() )
		              return datasetToPython( *self.surfaces() );
		          py::array_t<double, py::array::c_style | py::array::forcecast> labels( rho );
		          std::vector<py::ssize_t> const shape( labels.shape(), labels.shape() + labels.ndim() );
		          std::vector<double> const at( labels.data(), labels.data() + labels.size() );
		          std::string const named = label.is_none() ? "sqrt_psi_n" : label.cast<std::string>();
		          py::dict out;
		          if ( self.isMirror() )
		          {
		              meq::Run::MirrorSurfaces const found = self.mirrorAt( at, named );
		              std::vector<py::ssize_t> rows( shape );
		              rows.push_back( static_cast<py::ssize_t>( found.s.size() ) );
		              out[ "s" ] = numbers( found.s, { static_cast<py::ssize_t>( found.s.size() ) } );
		              for ( auto const &quantity : found.lines )
		                  out[ py::str( quantity.first ) ] = numbers( quantity.second, shape );
		              for ( auto const &quantity : found.nodes )
		                  out[ py::str( quantity.first ) ] = numbers( quantity.second, rows );
		              return std::move( out );
		          }
		          if ( named != "sqrt_psi_n" )
		              throw Failure( "meq: a closed family is served on rho = sqrt_psi_n, not on \""
		                             + named + "\"" );
		          for ( auto const &quantity : self.surfacesAt( at ) )
		              out[ py::str( quantity.first ) ] = numbers( quantity.second, shape );
		          return std::move( out );
		      },
		      py::arg( "rho" ) = py::none(), py::arg( "label" ) = py::none(),
		      "The flux surfaces of the solved state. With no argument, the "
		      "_surfaces.nc in memory, as dataset() is the .nc's: the family at "
		      "[output]'s FluxSurfaceCount, angles and cuts -- or, beside a box "
		      "support, its group 'mirror', a mirror's open field lines between "
		      "the throats at its Mirror* keys. With rho, an array of labels, the "
		      "family there under the file's names, by its monotone cubic: for a "
		      "closed family rho is sqrt(Psi_N) and the 1-D quantities come back; "
		      "for a mirror `label` names the abscissa -- 'sqrt_psi_n' (the "
		      "default), 'Psi', 'psi_n', 'psi', 'R_midplane' (or 'R_mid', its column) or 'V' -- and every "
		      "per-line column comes back shaped as rho, and R, Z, B and dR_dV "
		      "shaped rho's shape + (s,), at the nodes 's' -- -1 at the lower "
		      "throat, 0 at the midplane, 1 at the upper, each half normalised by "
		      "its own arc length. A label outside the "
		      "family is refused, not extrapolated." )
		.def( "at", []( Equilibrium &self, py::array_t<double, py::array::c_style | py::array::forcecast> radius,
		                py::array_t<double, py::array::c_style | py::array::forcecast> z )
		      {
		          if ( radius.ndim() != z.ndim() || !std::equal( radius.shape(), radius.shape() + radius.ndim(), z.shape() ) )
		              throw Failure( "meq: at() takes R and Z of one shape" );
		          std::vector<py::ssize_t> const shape( radius.shape(), radius.shape() + radius.ndim() );
		          std::vector<double> const r( radius.data(), radius.data() + radius.size() );
		          std::vector<double> const height( z.data(), z.data() + z.size() );
		          meq::Run::Samples const found = self.at( r, height );
		          py::dict out;
		          out[ "psi" ] = numbers( found.psi, shape );
		          out[ "B_R" ] = numbers( found.bR, shape );
		          out[ "B_Z" ] = numbers( found.bZ, shape );
		          out[ "inside" ] = numbers( found.inside, shape );
		          out[ "extrapolated" ] = numbers( found.extrapolated, shape );
		          return out;
		      },
		      py::arg( "R" ), py::arg( "Z" ),
		      "psi, B_R and B_Z at points (R, Z), arrays of one shape, with the "
		      "inside and extrapolated masks, under the .nc's names: the write "
		      "phase's own sampling, so at a node of grid() the values are its. "
		      "NaN where inside is 0, outside the domain and its band." )
		.def( "set_profile", &Equilibrium::setProfile, py::arg( "slot" ), py::arg( "table" ),
		      "Replace one profile, as the constructors' `profiles` does, from "
		      "the next solve() on." )
		.def( "set_profile", &Equilibrium::setBandProfile, py::arg( "slot" ), py::arg( "table" ),
		      "The same from a meq.BandTable, extended to the labels by the run." )
		.def( "solve", &Equilibrium::solve,
		      "Solve, and refine if the configuration asks. Raises "
		      "meq.SolveError where meq exits 2. AGAIN after set_profile(): a "
		      "warm re-solve, restarted exactly from the last state on the same "
		      "mesh; one that fails leaves the Equilibrium as it was. Under "
		      "[adaptivity] on the curved path the re-solve is on the mesh the "
		      "loop reached, solved once there; on the fitted path it is refused." )
		.def( "write", &Equilibrium::write,
		      "Write what [output] and the options ask for. False where an "
		      "inverse solve met its targets only at a best fit (meq's exit "
		      "code 4); raises meq.OutputError where meq exits 3." );

	py::class_<Snapshot>( m, "Snapshot",
		"One converged state of a meq.Session, by value: what MaNTA's opaque "
		"Equilibrium holds. No later resolve() changes it." )
		.def_property_readonly( "sequence", []( Snapshot const &s ) { return s.held->sequence; },
		      "Which of its session's solves it is, from one." )
		.def_property_readonly( "generation", []( Snapshot const &s ) { return s.held->generation; },
		      "The mesh generation it was solved on (Session.adapt()): its state is "
		      "numbered by that mesh, so a session of a later generation refuses it." )
		.def_property_readonly( "newton_iterations", []( Snapshot const &s ) { return s.held->newtonIterations; } )
		.def_property_readonly( "mesh", []( Snapshot const &s ) -> py::object
		      {
		          return s.held->mesh ? py::cast( *s.held->mesh ) : py::none();
		      },
		      "The mesh its state is numbered by, as MFEM's text: its generation's, "
		      "shared by every snapshot of that generation." )
		.def_property_readonly( "psi_inner", []( Snapshot const &s ) -> py::object
		      {
		          return s.held->hasPsiInner ? py::cast( s.held->psiInner ) : py::none();
		      },
		      "A box mirror's inner label, the flux at the electrode; None off a box." )
		.def_property_readonly( "psi_boundary", []( Snapshot const &s ) { return s.held->psiBoundary; } )
		.def_property_readonly( "psi_axis", []( Snapshot const &s ) { return s.held->psiAxis; },
		      "A tokamak's psi_ax; 0 beside a box, whose inner label is psi_inner." )
		.def_property_readonly( "input_fingerprint", []( Snapshot const &s ) { return s.held->inputFingerprint; },
		      "The digest of the configuration and tables the state answers." )
		.def_property_readonly( "state", []( Snapshot const &s )
		      {
		          return numbers( s.held->state, { static_cast<py::ssize_t>( s.held->state.size() ) } );
		      },
		      "( q, psi, psihat ), the solver's whole iterate, a copy." )
		.def_property_readonly( "blocks", []( Snapshot const &s )
		      {
		          return py::make_tuple( s.held->fluxSize, s.held->potentialSize,
		                                 s.held->state.size() - s.held->fluxSize - s.held->potentialSize );
		      },
		      "The sizes of state's q, psi and psihat blocks." )
		.def( "lines", []( Snapshot const &s, bool output )
		      {
		          if ( !s.held->mirror )
		              throw ConfigFailure( "meq: this snapshot has no open field lines: its support is not a box" );
		          if ( output && !s.held->outputMirror )
		              throw ConfigFailure( "meq: this snapshot's session was given no values-only lines "
		                                   "(Session's output_lines)" );
		          meq::MirrorGeometry const &family = output ? *s.held->outputMirror : *s.held->mirror;
		          py::ssize_t const count = static_cast<py::ssize_t>( family.lines.size() );
		          py::ssize_t const nodes = static_cast<py::ssize_t>( family.s.size() );
		          py::dict out = py::module_::import( "meq._meq" ).attr( "Lines" )();
		          out[ "s" ] = numbers( family.s, { nodes } );
		          for ( meq::MirrorLineColumn const &column : meq::mirrorLineColumns() )
		          {
		              std::vector<double> values;
		              for ( meq::MirrorFieldLine const &line : family.lines )
		                  values.push_back( column.of( line ) );
		              out[ py::str( column.name ) ] = numbers( values, { count } );
		          }
		          for ( meq::MirrorNodeColumn const &column : meq::mirrorNodeColumns() )
		          {
		              std::vector<double> values;
		              for ( meq::MirrorFieldLine const &line : family.lines )
		                  values.insert( values.end(), ( line.*column.member ).begin(), ( line.*column.member ).end() );
		              out[ py::str( column.name ) ] = numbers( values, { count, nodes } );
		          }
		          // dR_mid/dpsi, which DM4's dR_mid/dx is span times, x being psi_N.
		          std::vector<double> slope;
		          for ( meq::MirrorFieldLine const &line : family.lines )
		              slope.push_back( line.rMidplanePrime );
		          out[ "dR_mid_dpsi" ] = numbers( slope, { count } );
		          // The gauge's crossing, where phi = 0 and n-hat are taken:
		          // MaNTA's R_midplane, and not R_mid.
		          std::vector<double> const &crossing = output ? s.held->outputGaugeCrossing : s.held->gaugeCrossing;
		          std::vector<double> const &crossingPrime =
		              output ? s.held->outputGaugeCrossingPrime : s.held->gaugeCrossingPrime;
		          if ( crossing.size() == static_cast<std::size_t>( count ) )
		          {
		              out[ "R_crossing" ] = numbers( crossing, { count } );
		              out[ "dR_crossing_dpsi" ] = numbers( crossingPrime, { count } );
		          }
		          // The lines' derivatives across lines (MirrorFieldLine), each
		          // DM1's x-derivative times dpsi/dx; the band's family fills them.
		          std::vector<double> vPrimePrime, lowerPrime, upperPrime, rPrime, zPrime, bPrime;
		          bool across = true;
		          for ( meq::MirrorFieldLine const &line : family.lines )
		          {
		              vPrimePrime.push_back( line.vPrimePrime );
		              lowerPrime.push_back( line.lengthLowerPrime );
		              upperPrime.push_back( line.lengthUpperPrime );
		              std::size_t const n = static_cast<std::size_t>( nodes );
		              across = across && line.radiusPrime.size() == n && line.zPrime.size() == n
		                       && line.fieldPrime.size() == n;
		              rPrime.insert( rPrime.end(), line.radiusPrime.begin(), line.radiusPrime.end() );
		              zPrime.insert( zPrime.end(), line.zPrime.begin(), line.zPrime.end() );
		              bPrime.insert( bPrime.end(), line.fieldPrime.begin(), line.fieldPrime.end() );
		          }
		          if ( across )
		          {
		              out[ "dV_prime_dpsi" ] = numbers( vPrimePrime, { count } );
		              out[ "dL_parallel_lower_dpsi" ] = numbers( lowerPrime, { count } );
		              out[ "dL_parallel_upper_dpsi" ] = numbers( upperPrime, { count } );
		              out[ "dR_dpsi" ] = numbers( rPrime, { count, nodes } );
		              out[ "dZ_dpsi" ] = numbers( zPrime, { count, nodes } );
		              out[ "dB_dpsi" ] = numbers( bPrime, { count, nodes } );
		          }
		          return out;
		      },
		      "A box mirror's open field lines at the session's own labels, under "
		      "the _surfaces.nc's names: each per-line column shaped (lines,), R, Z, "
		      "B and dR_dV shaped (lines, s), and s; beside them dR_mid_dpsi, the "
		      "R_mid column's psi-derivative (R_mid, the line's own midplane "
		      "radius, the band map's s = 0 node), shaped (lines,); in the midplane gauge "
		      "R_crossing, the gauge's crossing R_0( Psi ) at the line's label, where "
		      "phi = 0 and n_hat are taken (MaNTA's R_midplane), and dR_crossing_dpsi, "
		      "(lines,); and the lines' other "
		      "derivatives across lines: dV_prime_dpsi, dL_parallel_lower_dpsi and "
		      "dL_parallel_upper_dpsi (lines,), and dR_dpsi, dZ_dpsi and dB_dpsi at "
		      "fixed s, (lines, s): the served values' own psi-derivatives, the band's "
		      "map read exactly (dR_dV is q~'s, the file's column). No interpolation: the lines are "
		      "at the psi_n the session was given (mirror_lines), or the ones its "
		      "first state decided. With `output`, the same at the values-only lines "
		      "(output_lines), extracted at the same counts and never differentiated.",
		      py::arg( "output" ) = false )
		.def( "decisions", []( Snapshot const &s )
		      {
		          py::dict out;
		          out[ "psi_n" ] = s.held->mirrorDecisions.lines;
		          out[ "output_psi_n" ] = s.held->mirrorDecisions.outputLines;
		          out[ "nodes" ] = s.held->mirrorDecisions.nodes;
		          out[ "band_psi_nodes" ] = s.held->mirrorDecisions.bandPsiNodes;
		          out[ "band_psi_edges" ] = s.held->mirrorDecisions.bandPsiEdges;
		          out[ "band_sigma_nodes" ] = s.held->mirrorDecisions.bandSigmaNodes;
		          out[ "band_sigma_domains" ] = s.held->mirrorDecisions.bandSigmaDomains;
		          out[ "field_degree" ] = s.held->mirrorDecisions.fieldDegree;
		          return out;
		      },
		      "The decisions the lines were read at, frozen for the session: the "
		      "lines' psi_n and the values-only lines' (output_psi_n), the node "
		      "count along them, the band's three counts (psi nodes, sigma nodes a "
		      "domain, sigma domains), and the degree of B's fit along each line." )
		.def_property_readonly( "midplane_gauge_knots", []( Snapshot const &s )
		      {
		          return numbers( s.held->midplaneGaugeKnots,
		                          { static_cast<py::ssize_t>( s.held->midplaneGaugeKnots.size() ) } );
		      },
		      "The midplane gauge's knots, Psi, where the run is in that gauge "
		      "([source] Gauge = 'midplane'); empty in every other." )
		.def_property_readonly( "midplane_gauge_crossings", []( Snapshot const &s )
		      {
		          return numbers( s.held->midplaneGaugeCrossings,
		                          { static_cast<py::ssize_t>( s.held->midplaneGaugeCrossings.size() ) } );
		      },
		      "R_0 at each of midplane_gauge_knots, the border unknowns of the "
		      "solve's Newton. A warm resolve starts its knots here." )
		.def_property_readonly( "content_prefactors", []( Snapshot const &s )
		      {
		          py::dict out;
		          for ( auto const &entry : s.held->contentPrefactors )
		          {
		              std::vector<double> psi, value, slope;
		              for ( meq::Knot const &knot : entry.second )
		              {
		                  psi.push_back( knot.psi );
		                  value.push_back( knot.value );
		                  slope.push_back( knot.derivative );
		              }
		              py::ssize_t const n = static_cast<py::ssize_t>( psi.size() );
		              out[ py::str( entry.first ) ] = py::make_tuple( numbers( psi, { n } ), numbers( value, { n } ),
		                                                               numbers( slope, { n } ) );
		          }
		          return out;
		      },
		      "A content-driven session's ion midplane densities N_s by species: ( Psi, "
		      "N_s, dN_s/dPsi ) at the Hermite knots the content rows solved for, "
		      "in m^-3. Empty off a content-driven session." )
		.def_property_readonly( "delivered_temperatures", []( Snapshot const &s )
		      {
		          py::dict out;
		          for ( auto const &entry : s.held->deliveredTemperatures )
		              out[ py::str( entry.first ) ] =
		                  numbers( entry.second, { static_cast<py::ssize_t>( entry.second.size() ) } );
		          return out;
		      },
		      "Each species' temperature by name on lines()'s lines, J: the "
		      "source's own profile at each line's label, what the state was "
		      "solved at. Any rotating box's; empty elsewhere." )
		.def_property_readonly( "longest_crawl", []( Snapshot const &s ) { return s.held->longestCrawl; },
		      "The longest run of Newton steps damped below 1/64 among the solves "
		      "that produced this state: zero where the Newton never crawled." )
		.def_property_readonly( "linear_tail", []( Snapshot const &s ) { return s.held->linearTail; },
		      "The full Newton steps at the end of the solve that produced this "
		      "state that converged no faster than linearly, order 1.5 or less "
		      "(meq::linearTail()): zero for a quadratic tail. The crawl longest_crawl "
		      "cannot see, since no step is damped. Reported, never refused." )
		.def_property_readonly( "delivered_contents", []( Snapshot const &s )
		      {
		          py::dict out;
		          for ( auto const &entry : s.held->deliveredContents )
		              out[ py::str( entry.first ) ] =
		                  numbers( entry.second, { static_cast<py::ssize_t>( entry.second.size() ) } );
		          return out;
		      },
		      "The contents this state delivers by species, on each of lines()'s "
		      "lines: V' < n_s > per unit psi_n from the state's own density "
		      "along the line, 1/m^3 times m^3 per unit psi_n. Any rotating "
		      "box's, a table state's included, so a transport code can read "
		      "the contents a state holds; empty elsewhere. On a content-driven "
		      "state the content rows hold the content in the volume's Galerkin "
		      "sense, so each line's differs from the content asked for by the "
		      "projection's error." )
		.def_property_readonly( "delivered_angular_momentum", []( Snapshot const &s )
		      {
		          std::vector<double> const &l = s.held->deliveredAngularMomentum;
		          return numbers( l, { static_cast<py::ssize_t>( l.size() ) } );
		      },
		      "The angular momentum this state delivers on each of lines()'s "
		      "lines: omega V' < Sum_s m_s n_s R^2 > per unit psi_n, kg m^2/s -- "
		      "Ltilde, as delivered_contents is Ntilde. Any rotating box's; "
		      "empty elsewhere." )
		.def_property_readonly( "content_unknowns", []( Snapshot const &s )
		      {
		          return numbers( s.held->contentUnknowns, { static_cast<py::ssize_t>( s.held->contentUnknowns.size() ) } );
		      },
		      "A content-driven session's unknowns, each ion's N_s then omega on the "
		      "face-knot basis (value and psi_n-slope a knot). Empty off one." )
		.def_property_readonly( "electron_moments", []( Snapshot const &s )
		      {
		          return numbers( s.held->contentElectronMoments,
		                          { static_cast<py::ssize_t>( s.held->contentElectronMoments.size() ) } );
		      },
		      "The electrons' content found, as its moments against the face-knot "
		      "basis, in the contents' layout: an output, MaNTA's check against "
		      "Sum_s Z_s of the ions'." )
		.def_property_readonly( "content_beyond_labels", []( Snapshot const &s )
		      {
		          py::dict d;
		          for ( auto const &entry : s.held->contentBeyondLabels )
		              d[ py::str( entry.first ) ] = entry.second;
		          return d;
		      },
		      "Beside [source.extension] on a content-driven session, per species "
		      "by name: the particles the extension puts past the labels over those "
		      "on the band, psi_n in [ 0, 1 ], which the contents hold. A modelling "
		      "artefact of the extension, not a conserved quantity. Empty otherwise." )
		.def_property_readonly( "content_lines", []( Snapshot const &s ) -> py::object
		      {
		          return contentLinesOf( s.held->contentLines );
		      },
		      "Route A's outputs on lines()' lines, a content-driven session's or a "
		      "held plasma's (None elsewhere): 'crossing', the gauge's R_0 at the line's label, where phi is "
		      "zero (m); 'omega' (rad/s), 'phi_j' at the s nodes (V; the throats the "
		      "first and the last), by species 'n_hat' (m^-3, the electrons' "
		      "included) and 'n_j' at the nodes, each with its x-derivative at "
		      "fixed s ('domega_dx', 'dphi_j_dx', 'dn_hat_dx', 'dn_j_dx'). Of a held "
		      "plasma they are what was handed, read on the answer's lines, 'n_hat' "
		      "where phi = 0 at R_0 and B is the line's midplane B, with 'content' "
		      "by species, 'angular_momentum' and 'residual_charge', as held_lines." )
		.def_property_readonly( "held_lines", []( Snapshot const &s ) -> py::object
		      {
		          return heldLinesOf( s.held->heldLines );
		      },
		      "What a held plasma's answer says of it, line by line at the transport "
		      "grid's nodes (None off one): 'psi_n'; 'content' by species, V' <n_s> per "
		      "unit psi_n, and 'angular_momentum' (kg m^2/s per unit psi_n), as "
		      "delivered_contents; 'residual_charge', the largest |Sum_s Z_s n_s| over "
		      "half of Sum_s |Z_s| n_s, and 'residual_charge_z' where; 'delta_low' and "
		      "'delta_high', Delta = mu0 (p_par - p_perp)/B^2's range, the firehose limit "
		      "1, and 'delta_high_z'; 'mirror_margin', the least of 1 + (mu0/B) "
		      "dp_perp/dB, the mirror limit 0, and 'mirror_margin_z'; and 'continuation' "
		      "by species with an f_s, how far it was read below an open edge, over its "
		      "cells' height." )
		.def_property_readonly( "output_content_lines", []( Snapshot const &s ) -> py::object
		      {
		          return contentLinesOf( s.held->outputContentLines );
		      },
		      "The same on lines( output = True )'s lines, the values-only ones (None "
		      "without them, or off a content-driven session and a held plasma)." );

	py::class_<Session>( m, "Session",
		"One live run, re-solved in memory as its tables change (MaNTA's tier 0)." )
		.def( py::init( []( std::string const &path, bool meshReady, py::dict const &profiles,
		                    py::object const &mirrorLines, std::size_t bandPsiNodes,
		                    std::size_t bandSigmaNodes, std::size_t bandSigmaDomains, std::size_t fieldDegree,
		                    bool profile, py::object const &outputLines, std::optional<int> reproducible,
		                    std::string const &restartFrom, py::object const &species,
		                    py::object const &angularMomentum, std::vector<double> const &bandPsiEdges )
		      {
		          meq::RunOptions options = optionsFrom( meshReady, false, false, profile, profiles, reproducible );
		          options.mirrorDecisions.bandPsiEdges = bandPsiEdges;
		          options.configPath = path;
		          options.restartFrom = restartFrom;
		          options.opening = sessionInput( py::dict(), species, angularMomentum, py::none() );
		          if ( !mirrorLines.is_none() )
		              options.mirrorDecisions.lines = py::cast<std::vector<double>>( mirrorLines );
		          if ( !outputLines.is_none() )
		              options.mirrorDecisions.outputLines = py::cast<std::vector<double>>( outputLines );
		          options.mirrorDecisions.bandPsiNodes = bandPsiNodes;
		          options.mirrorDecisions.bandSigmaNodes = bandSigmaNodes;
		          options.mirrorDecisions.bandSigmaDomains = bandSigmaDomains;
		          options.mirrorDecisions.fieldDegree = fieldDegree;
		          return std::make_unique<Session>( options );
		      } ),
		      py::arg( "path" ), py::kw_only(), py::arg( "mesh_ready" ) = false,
		      py::arg( "profiles" ) = py::dict(), py::arg( "mirror_lines" ) = py::none(),
		      py::arg( "band_psi_nodes" ) = 0, py::arg( "band_sigma_nodes" ) = 0,
		      py::arg( "band_sigma_domains" ) = 0, py::arg( "field_degree" ) = 0, py::arg( "profile" ) = false,
		      py::arg( "output_lines" ) = py::none(), py::arg( "trace_solver_reproducible" ) = py::none(),
		      py::arg( "restart_from" ) = "", py::arg( "species" ) = py::none(),
		      py::arg( "angular_momentum" ) = py::none(), py::arg( "band_psi_edges" ) = std::vector<double>(),
		      "Read a configuration, set the run up and solve it, as "
		      "meq.Equilibrium(path).solve() does. `profiles` and `profile` as "
		      "Equilibrium's: `profile` prints the bordered Newton's step table "
		      "after each solve and resolve, a failed one's included. "
		      "`mirror_lines`, beside a box: the psi_n of the lines a transport "
		      "code reads, in the band [0, 1], the whole plasma, frozen for the session with the "
		      "rest of the extraction's decisions; `band_psi_nodes`, "
		      "`band_sigma_nodes` and `band_sigma_domains` fix the counts of the "
		      "band the lines are read off and `field_degree` the degree of B's fit "
		      "along each, 0 deriving each; `band_psi_edges`, the psi_n of the "
		      "interior edges of elements in psi, `band_psi_nodes` then each "
		      "element's (a transport code's cell faces, where its profiles "
		      "break); `output_lines`, the psi_n "
		      "of lines read for their values only (a transport code's output "
		      "points), at every state beside mirror_lines and never among a "
		      "response's (Snapshot.lines( output = True )). `trace_solver_reproducible` as "
		      "Equilibrium's. `restart_from`: a .nc this configuration's run or "
		      "session wrote (write_restart()), to open from -- on its mesh, the "
		      "adapted one an adaptive file carries, the exact restart; and "
		      "`species` and `angular_momentum`, beside it only, the inputs to open "
		      "at, as resolve() takes them, so that at the file's own inputs the "
		      "session opens in no Newton step. Raises meq.ConfigError where "
		      "meq exits 1 and meq.SolveError where it exits 2." )
		.def_static( "from_dict",
		      []( py::dict const &config, std::string const &baseDir, std::string const &name,
		          bool meshReady, py::dict const &profiles, py::object const &mirrorLines,
		          std::size_t bandPsiNodes, std::size_t bandSigmaNodes, std::size_t bandSigmaDomains,
		          std::size_t fieldDegree, bool profile, py::object const &outputLines, std::optional<int> reproducible,
		          std::string const &restartFrom, py::object const &species, py::object const &angularMomentum,
		          std::vector<double> const &bandPsiEdges )
		      {
		          meq::RunOptions options = optionsFrom( meshReady, false, false, profile, profiles, reproducible );
		          options.mirrorDecisions.bandPsiEdges = bandPsiEdges;
		          options.configPath = name;
		          options.restartFrom = restartFrom;
		          options.opening = sessionInput( py::dict(), species, angularMomentum, py::none() );
		          options.mirrorDecisions.bandPsiNodes = bandPsiNodes;
		          options.mirrorDecisions.bandSigmaNodes = bandSigmaNodes;
		          options.mirrorDecisions.bandSigmaDomains = bandSigmaDomains;
		          options.mirrorDecisions.fieldDegree = fieldDegree;
		          options.configText = toml::format( tomlFromPy( config ) );
		          options.baseDirectory = baseDir;
		          if ( !mirrorLines.is_none() )
		              options.mirrorDecisions.lines = py::cast<std::vector<double>>( mirrorLines );
		          if ( !outputLines.is_none() )
		              options.mirrorDecisions.outputLines = py::cast<std::vector<double>>( outputLines );
		          return std::make_unique<Session>( options );
		      },
		      py::arg( "config" ), py::kw_only(), py::arg( "base_dir" ) = "", py::arg( "name" ) = "<dict>",
		      py::arg( "mesh_ready" ) = false, py::arg( "profiles" ) = py::dict(),
		      py::arg( "mirror_lines" ) = py::none(), py::arg( "band_psi_nodes" ) = 0,
		      py::arg( "band_sigma_nodes" ) = 0, py::arg( "band_sigma_domains" ) = 0,
		      py::arg( "field_degree" ) = 0, py::arg( "profile" ) = false, py::arg( "output_lines" ) = py::none(),
		      py::arg( "trace_solver_reproducible" ) = py::none(),
		      py::arg( "restart_from" ) = "", py::arg( "species" ) = py::none(),
		      py::arg( "angular_momentum" ) = py::none(), py::arg( "band_psi_edges" ) = std::vector<double>(),
		      "The same from a dict of the TOML's tables, as Equilibrium.from_dict; "
		      "`trace_solver_reproducible`, `restart_from`, `species` and "
		      "`angular_momentum` as Session's." )
		.def( "resolve", []( Session &self, py::dict const &profiles, py::object const &species,
		                     py::object const &angularMomentum, py::object const &warm, int stallLimit,
		                     py::object const &held )
		      {
		          std::shared_ptr<meq::EquilibriumSnapshot const> start;
		          if ( !warm.is_none() )
		              start = py::cast<Snapshot const &>( warm ).held;
		          meq::SessionInput input = sessionInput( profiles, species, angularMomentum, held );
		          input.stallLimit = stallLimit;
		          self.resolve( input, start );
		      },
		      py::kw_only(), py::arg( "profiles" ) = py::dict(), py::arg( "species" ) = py::none(),
		      py::arg( "angular_momentum" ) = py::none(), py::arg( "warm" ) = py::none(),
		      py::arg( "stall_limit" ) = 0, py::arg( "held" ) = py::none(),
		      "Solve again with these tables, warm from `warm` (a Snapshot of this "
		      "session) or the state the session holds. `profiles` maps slots to "
		      "meq.Table or meq.BandTable, the rest standing as they were; "
		      "`species` is the content -- {name: {'maxwellians': [{'content' or 'density', "
		      "'temperature', 'rotation'}], 'numerical': {...}}}, each profile a "
		      "meq.BandTable, a content as its moments against MEQ's face-knot basis -- "
		      "and `angular_momentum` the angular momentum's moments, stated with the "
		      "contents (route A: omega, the midplane densities and phi are MEQ's); "
		      "what MEQ's source cannot read yet is refused. `held` is the other way "
		      "round, a held plasma: phi, omega and every species' distribution given "
		      "and not found, on the nodes of a discontinuous transport grid "
		      "(transport_nodes()), nothing made neutral and no content asked for. "
		      "It is {'faces' (psi_n, 0 to 1), 'degree', 'heights' (low, high), "
		      "'potential' (V, a block at uniform z between the heights a node; "
		      "potential_on_heights()), 'rotation', 'midplane_radius' (R_0, which the "
		      "potential energy is measured from)}, each profile a meq.BandTable on "
		      "those nodes, with 'field_nodes', 'potential_nodes' and 'margin' the "
		      "pressure table's; every species then states 'maxwellians', each by its "
		      "density where phi = 0 at R_0 and its temperature, a 'numerical' f_s, "
		      "or both. f_s is {'degree', 'open_below' (a cell), 'cells' (nodes, "
		      "cells, 6), 'values' and 'slopes' (nodes, cells, degree + 1, degree + "
		      "1), 'temperature' (nodes,)}: on each surface a polynomial on each "
		      "( E, mu ) cell at distribution_nodes( degree ), mu's index before E's, "
		      "the cell's six its mu at the low and the high side (J/T) and E on the "
		      "lower edge at each and on the upper (J), 'slopes' df_s/dpsi_n at fixed "
		      "( E, mu ), and both times exp( -E/T ) where 'temperature' is given. "
		      "`stall_limit`, beside a box: "
		      "give up after that many consecutive Newton steps damped below 1/64 "
		      "(a crawl), 0 to run a crawl on. A resolve that fails "
		      "leaves the session as it was." )
		.def( "hold", []( Session &self, Snapshot const &snapshot, py::dict const &profiles,
		                  py::object const &species, py::object const &angularMomentum, py::object const &held )
		      {
		          meq::SessionInput input = sessionInput( profiles, species, angularMomentum, held );
		          input.hold = true;
		          self.resolve( input, snapshot.held );
		      },
		      py::arg( "snapshot" ), py::kw_only(), py::arg( "profiles" ) = py::dict(),
		      py::arg( "species" ) = py::none(), py::arg( "angular_momentum" ) = py::none(),
		      py::arg( "held" ) = py::none(),
		      "Hold `snapshot` (a Snapshot of this session) as the session's state, "
		      "with no Newton step: its state, labels and gauge knots to the bit, and "
		      "snapshot() that very Snapshot. The inputs are the ones it was solved at, "
		      "as resolve() takes them; others are refused (meq.ConfigError). What "
		      "apply_response() linearises at, after a resolve elsewhere." )
		.def( "adapt", []( Session &self )
		      {
		          meq::Run::AdaptReport const report = self.adapt();
		          char const *outcome = "unchanged";
		          if ( report.outcome == meq::Run::AdaptReport::Outcome::Adapted )
		              outcome = "adapted";
		          else if ( report.outcome == meq::Run::AdaptReport::Outcome::Failed )
		              outcome = "failed";
		          py::dict out;
		          out[ "outcome" ] = outcome;
		          out[ "reason" ] = report.reason;
		          out[ "estimate_before" ] = report.estimateBefore;
		          out[ "estimate_after" ] = report.estimateAfter;
		          out[ "target" ] = report.target;
		          out[ "aim" ] = report.aim;
		          out[ "cycles" ] = report.cycles;
		          out[ "elements_before" ] = report.elementsBefore;
		          out[ "elements_after" ] = report.elementsAfter;
		          out[ "generation" ] = report.generation;
		          return out;
		      },
		      "Adapt the mesh at a safe point (ADAPTIVE-SESSION-PLAN.md section 2): "
		      "the held state's estimate against the target first, and at or below it "
		      "nothing moves ('unchanged'); above it the [adaptivity] loop runs again "
		      "from the opening mesh, warm from the held answer, to the aim, at the "
		      "same inputs ('adapted', the next mesh generation). With [accuracy] "
		      "Target and no [adaptivity] TargetError the estimate is the served "
		      "slots', the target Target and the aim SessionMargin x Target; with "
		      "TargetError, eta, and both TargetError. An adapt that fails "
		      "leaves the session as it was ('failed', with its reason). A dict: "
		      "outcome, reason, estimate_before, estimate_after, target, aim, cycles, "
		      "elements_before, elements_after, generation. Raises meq.ConfigError "
		      "where the session cannot adapt (no [adaptivity], the fitted path). "
		      "A Snapshot of an older generation is refused by resolve() and hold()." )
		.def_property_readonly( "generation", &Session::generation,
		      "The mesh generation the session holds: 0 for its first mesh, one more "
		      "for each adapt that changed it." )
		.def( "timings", []( Session const &self )
		      {
		          meq::Run::StateTimings const t = self.stateTimings();
		          py::dict out;
		          auto const leg = [ &out ]( char const *name, meq::Run::StateTimings::Clock const &c )
		          {
		              out[ name ] = py::make_tuple( c.wall, c.cpu );
		          };
		          out[ "newton_iterations" ] = t.newtonIterations;
		          leg( "solve", t.solve );
		          leg( "build", t.build );
		          leg( "check", t.check );
		          leg( "post", t.post );
		          leg( "estimate", t.estimate );
		          leg( "band_solve", t.bandSolve );
		          leg( "band_read", t.bandRead );
		          leg( "band_tangent", t.bandTangent );
		          leg( "snapshot", t.snapshot );
		          leg( "newton_total", t.newtonTotal );
		          leg( "residual", t.residual );
		          leg( "gradient", t.gradient );
		          leg( "trace_factor", t.traceFactor );
		          leg( "trace_solve", t.traceSolve );
		          leg( "npc_traversal", t.npcTraversal );
		          leg( "constraint", t.constraint );
		          leg( "border_assembly", t.borderAssembly );
		          leg( "border_solve", t.borderSolve );
		          leg( "prepare", t.prepare );
		          leg( "component", t.component );
		          leg( "content_step", t.contentStep );
		          leg( "content_refresh", t.contentRefresh );
		          leg( "content_elimination", t.contentElimination );
		          out[ "content_elimination_entries" ] = t.contentEliminationEntries;
		          out[ "content_elimination_dense_entries" ] = t.contentEliminationDenseEntries;
		          leg( "content_columns", t.contentStepParts[ 0 ] );
		          leg( "content_face_columns", t.contentStepParts[ 1 ] );
		          leg( "content_moment_rows", t.contentStepParts[ 2 ] );
		          leg( "content_point_sums", t.contentStepParts[ 3 ] );
		          leg( "content_rows_lu", t.contentStepParts[ 4 ] );
		          out[ "content_steps_prepared" ] = t.contentStepsPrepared;
		          out[ "content_refreshes" ] = t.contentRefreshes;
		          out[ "content_steps_held" ] = t.contentStepsHeld;
		          leg( "content_point_build", t.contentPointBuild );
		          leg( "content_motion_build", t.contentMotionBuild );
		          out[ "content_point_builds" ] = t.contentPointBuilds;
		          out[ "content_point_serves" ] = t.contentPointServes;
		          out[ "content_motion_builds" ] = t.contentMotionBuilds;
		          out[ "content_conductor_gradient_thread_seconds" ] = t.contentConductorGradientThreadSeconds;
		          out[ "content_conductor_gradient_calls" ] = t.contentConductorGradientCalls;
		          out[ "content_point_build_points" ] = t.contentPointBuildPoints;
		          out[ "content_motion_build_points" ] = t.contentMotionBuildPoints;
		          out[ "content_point_build_raised_points" ] = t.contentPointBuildRaisedPoints;
		          out[ "content_motion_build_raised_points" ] = t.contentMotionBuildRaisedPoints;
		          out[ "content_moment_order" ] = t.contentMomentOrder;
		          out[ "content_moment_raised_order" ] = t.contentMomentRaisedOrder;
		          if ( t.contentMomentSelection )
		          {
			          auto const &m = *t.contentMomentSelection;
			          py::dict selection;
			          selection[ "floor" ] = m.floor;
			          selection[ "top" ] = m.top;
			          selection[ "reference" ] = m.reference;
			          selection[ "orders" ] = m.orders;
			          selection[ "budget" ] = m.budget;
			          selection[ "estimate_at_floor" ] = m.estimateAtFloor;
			          selection[ "estimate_selected" ] = m.estimateSelected;
			          selection[ "seconds" ] = m.seconds;
			          selection[ "at_floor" ] = m.atFloor;
			          selection[ "at_top" ] = m.atTop;
			          selection[ "whole_at_floor" ] = m.wholeAtFloor;
			          selection[ "cut_at_floor" ] = m.cutAtFloor;
			          out[ "content_moment_selection" ] = selection;
		          }
		          return out;
		      },
		      "Where the held state's time went (meq::Run::stateTimings()): "
		      "{leg: (wall, cpu)} in seconds, cpu the process's CPU seconds, so "
		      "cpu/wall is the leg's busy cores, and newton_iterations. 'snapshot' "
		      "contains 'post', 'band_solve' and 'band_read'; 'solve' contains "
		      "'newton_total', which contains the Newton's legs, disjoint: residual, "
		      "gradient, trace_factor, trace_solve, npc_traversal, constraint, "
		      "border_assembly, border_solve, prepare, component (the plasma fill) and "
		      "Route A's content_step, content_refresh and content_elimination, whose "
		      "content_step cpu is its parts'. content_step's parts, inside it and "
		      "tiling it but for its set-up: content_columns, content_face_columns, "
		      "content_moment_rows, content_point_sums and content_rows_lu; with "
		      "content_steps_prepared and content_refreshes, counts. Locating the "
		      "moments' points: content_point_build, the builds without the motion "
		      "(refreshes the cache did not serve), content_point_serves the refreshes "
		      "whose points were the held set's instead, and content_motion_build, with it "
		      "(inside content_moment_rows, whose rest is the rows' scatter), counted "
		      "by content_point_builds and content_motion_builds; inside the latter, "
		      "the coil field's gradient as content_conductor_gradient_thread_seconds "
		      "(summed over threads: compare content_motion_build's cpu) and "
		      "content_conductor_gradient_calls; the points the builds laid, summed, as "
		      "content_point_build_points and content_motion_build_points, and of them the "
		      "points laid above the base order as content_point_build_raised_points "
		      "and content_motion_build_raised_points; the last build's base order and its highest "
		      "order on a knot interval as content_moment_order and content_moment_raised_order (equal "
		      "where nothing is raised). Where the moments' order is chosen per knot interval "
		      "(ContentMomentOrder below the target's), content_moment_selection: floor, top, "
		      "reference, orders (one an interval, 0 the inner label's), budget, estimate_at_floor, "
		      "estimate_selected, seconds, and each interval's estimate at_floor, at_top, "
		      "whole_at_floor and cut_at_floor, relative to each block's largest knot value. The content rows' entries the elimination multiplied, "
		      "content_elimination_entries, against what the full rows would have had, "
		      "content_elimination_dense_entries. A resolve starts the counts at zero. Timings, not "
		      "answers." )
		.def( "select_content_moment_orders", &Session::selectContentMomentOrders,
		      "Choose the content moments' order per knot interval at the held answer, "
		      "for this session's solves from the next on, on this mesh "
		      "(meq::Run::selectContentMomentOrders()): each interval at the floor, 3, or "
		      "at the order the run asks, whichever keeps what its quadrature moves the "
		      "delivered profiles by within a tenth of [accuracy] Target, and the order "
		      "asked everywhere where no choice does. False where the "
		      "order asked is the floor or there is no content source. "
		      "timings()['content_moment_selection'] reports it." )
		.def( "set_content_chord", &Session::setContentChord, py::arg( "theta" ), py::arg( "uses" ),
		      "Hold the content step across Newton steps from the next solve on "
		      "(CONTENT-CHORD-PLAN.md): taken while the last step contracted the "
		      "residual by theta or better, for at most uses steps, and carried "
		      "from one resolve to the next; J, the residual and the stopping test "
		      "are exact, so the answer is the test's either way. theta <= 0 or "
		      "uses < 2 turns it off, the default." )
		.def( "release_spare_solver", &Session::releaseSpareSolver,
		      "Drop the spare solver the next resolve would reuse, so it builds a "
		      "fresh one; the answer is the same either way." )
		.def( "snapshot", []( Session &self ) { return Snapshot{ self.snapshot() }; },
		      "The solved state as a meq.Snapshot, the same until the next resolve()." )
		.def_property_readonly( "midplane_gauge_knots", []( Session &self )
		      {
		          auto const held = self.snapshot();
		          return numbers( held->midplaneGaugeKnots,
		                          { static_cast<py::ssize_t>( held->midplaneGaugeKnots.size() ) } );
		      },
		      "The held state's midplane gauge knots, Psi (Snapshot.midplane_gauge_knots)." )
		.def_property_readonly( "midplane_gauge_crossings", []( Session &self )
		      {
		          auto const held = self.snapshot();
		          return numbers( held->midplaneGaugeCrossings,
		                          { static_cast<py::ssize_t>( held->midplaneGaugeCrossings.size() ) } );
		      },
		      "The held state's R_0 at each knot (Snapshot.midplane_gauge_crossings)." )
		.def( "write", &Session::write,
		      "Write what [output] asks for, for the state the session holds." )
		.def( "write_restart", &Session::writeRestart, py::arg( "stem" ),
		      "Write `<stem>.nc` for the state the session holds, whatever [output] "
		      "says: the restart Session( restart_from = ... ) opens from, on the "
		      "session's mesh, with every unknown of its iterate." )
		.def( "apply_response", []( Session &self, py::object const &directions, bool transpose ) -> py::object
		      {
		          if ( transpose )
		          {
		              PyErr_SetString( PyExc_NotImplementedError,
		                               "meq: G'^T, the response's transpose, is deferred "
		                               "(MANTA-EQUILIBRIUM-PLAN.md section 4.4); MaNTA assembles G' column "
		                               "by column through apply_response" );
		              throw py::error_already_set();
		          }
		          bool const one = py::isinstance<py::dict>( directions );
		          std::vector<meq::Run::InputDirection> given;
		          if ( one )
		              given.push_back( inputDirection( py::cast<py::dict>( directions ) ) );
		          else
		              for ( py::handle d : directions )
		                  given.push_back( inputDirection( py::cast<py::dict>( d ) ) );
		          std::vector<meq::Run::Response> const responses = self.applyResponse( given );
		          py::list out;
		          for ( meq::Run::Response const &r : responses )
		          {
		              py::ssize_t const lines = static_cast<py::ssize_t>( r.lines.size() );
		              py::ssize_t const nodes = lines > 0 ? static_cast<py::ssize_t>( r.lines.front().radius.size() ) : 0;
		              auto column = [ & ]( double meq::Run::ResponseLine::*member )
		              {
		                  std::vector<double> values;
		                  for ( meq::Run::ResponseLine const &line : r.lines )
		                      values.push_back( line.*member );
		                  return numbers( values, { lines } );
		              };
		              auto block = [ & ]( std::vector<double> meq::Run::ResponseLine::*member )
		              {
		                  std::vector<double> values;
		                  for ( meq::Run::ResponseLine const &line : r.lines )
		                      values.insert( values.end(), ( line.*member ).begin(), ( line.*member ).end() );
		                  return numbers( values, { lines, nodes } );
		              };
		              py::dict d;
		              d[ "psi" ] = column( &meq::Run::ResponseLine::psi );
		              d[ "dpsi_dx" ] = column( &meq::Run::ResponseLine::psiX );
		              d[ "R_mid" ] = column( &meq::Run::ResponseLine::rMidplane );
		              d[ "B_mid" ] = column( &meq::Run::ResponseLine::bMidplane );
		              d[ "dR_mid_dx" ] = column( &meq::Run::ResponseLine::rMidplaneX );
		              if ( !r.gaugeCrossings.empty() )
		              {
		                  d[ "R_midplane" ] = column( &meq::Run::ResponseLine::crossing );
		                  d[ "dR_midplane_dx" ] = column( &meq::Run::ResponseLine::crossingX );
		              }
		              d[ "Vprime" ] = column( &meq::Run::ResponseLine::vPrime );
		              d[ "L_par_lower" ] = column( &meq::Run::ResponseLine::lengthLower );
		              d[ "L_par_upper" ] = column( &meq::Run::ResponseLine::lengthUpper );
		              d[ "dVprime_dx" ] = column( &meq::Run::ResponseLine::vPrimeX );
		              d[ "dL_par_lower_dx" ] = column( &meq::Run::ResponseLine::lengthLowerX );
		              d[ "dL_par_upper_dx" ] = column( &meq::Run::ResponseLine::lengthUpperX );
		              d[ "R_throat_lower" ] = column( &meq::Run::ResponseLine::rThroatLower );
		              d[ "R_throat_upper" ] = column( &meq::Run::ResponseLine::rThroatUpper );
		              d[ "B_throat_lower" ] = column( &meq::Run::ResponseLine::bThroatLower );
		              d[ "B_throat_upper" ] = column( &meq::Run::ResponseLine::bThroatUpper );
		              d[ "R_j" ] = block( &meq::Run::ResponseLine::radius );
		              d[ "Z_j" ] = block( &meq::Run::ResponseLine::z );
		              d[ "B_j" ] = block( &meq::Run::ResponseLine::field );
		              if ( lines > 0 && !r.lines.front().radiusX.empty() )
		                  d[ "dR_j_dx" ] = block( &meq::Run::ResponseLine::radiusX );
		              if ( lines > 0 && !r.lines.front().zX.empty() )
		                  d[ "dZ_j_dx" ] = block( &meq::Run::ResponseLine::zX );
		              if ( lines > 0 && !r.lines.front().fieldX.empty() )
		                  d[ "dB_j_dx" ] = block( &meq::Run::ResponseLine::fieldX );
		              if ( lines > 0 && !r.lines.front().phi.empty() )
		              {
		                  d[ "omega" ] = column( &meq::Run::ResponseLine::omega );
		                  d[ "domega_dx" ] = column( &meq::Run::ResponseLine::omegaX );
		                  d[ "phi_j" ] = block( &meq::Run::ResponseLine::phi );
		                  py::dict prefactor, prefactorX, density;
		                  for ( auto const &entry : r.lines.front().prefactor )
		                  {
		                      std::string const &name = entry.first;
		                      std::vector<double> v, vx, n;
		                      for ( meq::Run::ResponseLine const &line : r.lines )
		                      {
		                          v.push_back( line.prefactor.at( name ) );
		                          vx.push_back( line.prefactorX.at( name ) );
		                          std::vector<double> const &nj = line.density.at( name );
		                          n.insert( n.end(), nj.begin(), nj.end() );
		                      }
		                      prefactor[ py::str( name ) ] = numbers( v, { lines } );
		                      prefactorX[ py::str( name ) ] = numbers( vx, { lines } );
		                      density[ py::str( name ) ] = numbers( n, { lines, nodes } );
		                  }
		                  d[ "n_hat" ] = prefactor;
		                  d[ "dn_hat_dx" ] = prefactorX;
		                  d[ "n_j" ] = density;
		                  if ( !r.lines.front().phiX.empty() )
		                  {
		                      d[ "dphi_j_dx" ] = block( &meq::Run::ResponseLine::phiX );
		                      py::dict densityX;
		                      for ( auto const &entry : r.lines.front().densityX )
		                      {
		                          std::vector<double> n;
		                          for ( meq::Run::ResponseLine const &line : r.lines )
		                          {
		                              std::vector<double> const &nj = line.densityX.at( entry.first );
		                              n.insert( n.end(), nj.begin(), nj.end() );
		                          }
		                          densityX[ py::str( entry.first ) ] = numbers( n, { lines, nodes } );
		                      }
		                      d[ "dn_j_dx" ] = densityX;
		                  }
		                  d[ "electron_moments" ] = numbers( r.electronMoments,
		                                                     { static_cast<py::ssize_t>( r.electronMoments.size() ) } );
		              }
		              d[ "psi_inner" ] = r.psiInner;
		              d[ "psi_boundary" ] = r.psiBoundary;
		              d[ "midplane_gauge_crossings" ] =
		                  numbers( r.gaugeCrossings, { static_cast<py::ssize_t>( r.gaugeCrossings.size() ) } );
		              d[ "state" ] = numbers( r.state.state, { static_cast<py::ssize_t>( r.state.state.size() ) } );
		              out.append( d );
		          }
		          if ( one )
		              return out[ 0 ];
		          return std::move( out );
		      },
		      py::arg( "directions" ), py::kw_only(), py::arg( "transpose" ) = false,
		      "MaNTA's tier-1 response, G' dp: the slots of DM4 at the session's own "
		      "lines moved along a direction of MaNTA's inputs, linearised at the "
		      "state the session holds, every direction through one factorisation. "
		      "A direction is a dict of any of 'contents' {ion: meq.BandTable} -- the "
		      "content's moments, on the contents' knots; 'angular_momentum' -- its "
		      "moments likewise; 'ion_temperature' and 'electron_temperature' "
		      "(meq.BandTable on the band's knots), T_i onto every ion's slot; 'bands' "
		      "{slot: meq.BandTable} on the band's knots, as resolve() takes them; and "
		      "'tables' {slot: entries} -- a table by slot in its own entries. One "
		      "dict gives one answer, a list a list. Each answer is a dict: per line "
		      "'psi', 'dpsi_dx', 'R_mid', 'B_mid', 'dR_mid_dx', in the midplane gauge "
		      "'R_midplane' and 'dR_midplane_dx' (the gauge's crossing, Snapshot.lines()' "
		      "R_crossing, the knots' motion through its spline), 'Vprime' (dV/dpsi), "
		      "'L_par_lower', 'L_par_upper', their x-derivatives 'dVprime_dx', "
		      "'dL_par_lower_dx' and 'dL_par_upper_dx', the throats' 'R_throat_*' and "
		      "'B_throat_*', and at the s nodes 'R_j', 'Z_j' and 'B_j' and their "
		      "x-derivatives 'dR_j_dx', 'dZ_j_dx' and 'dB_j_dx'; on a "
		      "content-driven session also 'omega', 'domega_dx', 'phi_j' (V, the "
		      "throats the first and last node), and by species 'n_hat', 'dn_hat_dx' "
		      "and the densities at the nodes 'n_j', with 'dphi_j_dx' and 'dn_j_dx', "
		      "and the electrons' content found, "
		      "'electron_moments' (Snapshot.electron_moments' layout); the labels 'psi_inner' and "
		      "'psi_boundary', the 'midplane_gauge_crossings', and the solver's "
		      "'state'. Forward only: transpose=True is refused, G'^T being deferred." )
		.def_property_readonly( "response_inputs", []( Session &self )
		      {
		          meq::Run::ResponseInputs const in = self.responseInputs();
		          py::dict contents, bands, tables;
		          for ( auto const &entry : in.contents )
		              contents[ py::str( entry.first ) ] =
		                  numbers( entry.second, { static_cast<py::ssize_t>( entry.second.size() ) } );
		          for ( auto const &entry : in.bands )
		              bands[ py::str( entry.first ) ] =
		                  numbers( entry.second, { static_cast<py::ssize_t>( entry.second.size() ) } );
		          for ( auto const &entry : in.tables )
		              tables[ py::str( entry.first ) ] = entry.second;
		          py::dict out;
		          out[ "contents" ] = contents;
		          out[ "bands" ] = bands;
		          out[ "tables" ] = tables;
		          out[ "angular_momentum" ] =
		              numbers( in.angularMomentum, { static_cast<py::ssize_t>( in.angularMomentum.size() ) } );
		          return out;
		      },
		      "What an apply_response() direction may name, and on which knots: "
		      "'contents' {ion: psi_n knots}, 'angular_momentum' (its psi_n knots, the "
		      "contents'), 'bands' {slot: psi_n knots} and 'tables' {slot: entry count}." );
}
