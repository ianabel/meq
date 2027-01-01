#ifndef MEQ_SOURCEFACTORY_HPP
#define MEQ_SOURCEFACTORY_HPP

/*
 * Builds a meq::Source from a parsed meq::SourceConfig.
 *
 * This is deliberately not a method on Configuration. Config.hpp reports what
 * the TOML said and nothing else -- it does not know what a Source is, does not
 * include Source.hpp, and does not read the profile files that an "mhd" source
 * names. Keeping the two apart is what lets the configuration layer be tested
 * without the numerics and the numerics without a config file.
 */

#include <array>
#include <map>
#include <memory>
#include <string>

#include "Anisotropy.hpp"
#include "ClosureTable.hpp"
#include "Coils.hpp"
#include "ConductorField.hpp"
#include "Config.hpp"
#include "LabelExtension.hpp"
#include "Profiles.hpp"
#include "RotatingSource.hpp"
#include "Source.hpp"
#include "ThroatPolygon.hpp"

namespace meq
{
	/// Construct the source the configuration describes.
	///
	/// For SourceType::MHD this reads the two profile files named in the
	/// configuration, so it touches the filesystem and can fail for reasons the
	/// configuration parse could not have caught -- a missing file, or one whose
	/// contents are not a spline table.
	///
	/// @throws ConfigError if a profile file cannot be read or parsed. The
	///         message names the file and the key it came from, so a failure
	///         here reads like the configuration error it usually is rather
	///         than like an I/O error from somewhere in the numerics.
	/// @param configFileName  where the configuration came from, used only to
	///                        make a thrown ConfigError name its own source.
	///
	/// @param tables  profiles handed in as tables in place of files, by slot
	///                (meq::ProfileTables). Only a rotating source takes them;
	///                a slot replaces its key only where the configuration
	///                gave the key and does not scale it, and a table no slot
	///                takes is refused, each as a ConfigError naming the slot.
	///
	/// @param crossing  R_0( Psi ), the midplane crossing an `RMidplane` table
	///                  is mapped through, held for the solve; null refuses
	///                  such a table. A mirror's only, beside a box support.
	/**
	 * [source.extension]'s DECISIONS, the factory's and route A's alike
	 * (SMOOTH-LABEL-EXTENSION-PLAN.md section 3, Where it acts): whether F
	 * jumps at each label, [ 0 ] the outer and [ 1 ] the inner, read off the
	 * unextended @a plain on the line between the label points against
	 * JumpThreshold, and printed; and the labels, of those, a profile is
	 * extended past -- a density (LabelExtensionKind::Density) unless zero
	 * there, a temperature or omega (any other kind) unless flat there, each
	 * against @a threshold times the profile's largest |value| on the band.
	 */
	std::array<bool, 2> labelExtensionJumps( NormalisedRotatingSource const &plain,
	                                         LabelExtensionConfig const &config );
	std::array<bool, 2> labelExtensionSides( Profile const &profile, LabelExtensionKind kind,
	                                         std::array<bool, 2> const &jumps, double threshold );
	/**
	 * THE ROOM PAST THE INNER LABEL, Psi_ax,vac - 1 = psi_inner/( psi_bnd -
	 * psi_inner ), psi the [[coils]]' vacuum field at the two label points
	 * ([boundary.electrode] and [boundary.limiter]) and zero on R = 0: the
	 * filaments under "filament", the rectangles otherwise. Read before the solve, so the inner width
	 * (Configuration::setInnerExtensionRoom()) is the same for every start.
	 * @throws ConfigError for a configuration without [[coils]].
	 */
	double innerExtensionRoom( Configuration const &config );

	/// The [[coils]]' own field, the vacuum's flux: the filaments under
	/// "filament", the rectangles otherwise. Never null, and empty where the
	/// configuration has no coils.
	std::shared_ptr<ConductorField const> vacuumField( Configuration const &config );

	/// `[source.anisotropy]`'s Delta, its tables read, or null without one.
	/// @throws ConfigError where a table cannot be read or reaches past the box.
	std::unique_ptr<Anisotropy const> makeAnisotropy( SourceConfig const &config, std::string const &configFileName );

	/// The configuration's options, as the extension takes them.
	LabelExtensionOptions labelExtensionOptions( LabelExtensionConfig const &config );

	std::shared_ptr<Source const> makeSource( SourceConfig const &config,
	                                          std::string const &configFileName = std::string(),
	                                          ProfileTables const &tables = ProfileTables(),
	                                          std::shared_ptr<Profile const> crossing = nullptr );

	/// Each handed-in table by its slot, as the source holds it: the
	/// meq::SplineProfile its table derivatives name (Source::
	/// tableDerivatives()), so a caller moves a slot's entries by name.
	using SlotTables = std::map<std::string, std::shared_ptr<SplineProfile const>>;

	/// One of `[source.anisotropy] Type = "closure"`'s tables, @a path under
	/// the key @a key.
	/// @throws ConfigError where it cannot be read, does not reach both labels
	///         or reaches past the box's ends.
	std::shared_ptr<ClosureTable const> loadClosureTable( SourceConfig const &config, std::string const &path,
	                                                      std::string const &key, std::string const &configFileName );

	/// Construct a source whose profiles are functions of NORMALISED flux, so
	/// that psi_ax is an unknown of the non-linear system rather than data.
	///
	/// NON-CONST, AND THAT IS THE POINT. The solver calls setNormalisation() on
	/// such a source before every residual evaluation, so it cannot be held by
	/// const reference and cannot come back from makeSource(). Hand the result
	/// to GradShafranovSolver::setSource( NormalisedSource &, double ) together
	/// with SourceConfig::psiAxisGuess(); the object must outlive the solve.
	///
	/// @throws ConfigError if the configuration is not a normalised one, if a
	///         profile file cannot be read, or if the source itself refuses its
	///         arguments -- the last translated so that a failure reads as the
	///         configuration error it is rather than as a library exception.
	///
	/// @param tables, crossing  as makeSource()'s.
	/// @param slotTables  where given, filled with each taken table's spline
	///                    by slot (SlotTables): the session's stable names
	///                    for the source's tables.
	std::shared_ptr<NormalisedSource> makeNormalisedSource( SourceConfig const &config,
	                                                        std::string const &configFileName = std::string(),
	                                                        ProfileTables const &tables = ProfileTables(),
	                                                        std::shared_ptr<Profile const> crossing = nullptr,
	                                                        SlotTables *slotTables = nullptr );

	/// Construct the coil set the `[[coils]]` blocks describe, or a null
	/// pointer if there are none.
	///
	/// **A NULL RETURN IS THE ORDINARY CASE AND IS NOT AN ERROR.** Every
	/// fixed-boundary configuration in `examples/` has no coils at all, and a
	/// caller distinguishes "no coils" from "an empty CoilSet" only by which
	/// of the two it gets -- so the caller can skip the augmentation entirely
	/// rather than wrapping its source around a set that adds zero.
	///
	/// The parse has already resolved `Current` / `CurrentDensity` to a total
	/// current and refused a coil that names both or neither. What is left for
	/// meq::Coil to refuse is the geometry: a non-positive half-extent, and a
	/// coil reaching the axis. Those refusals are translated here so that they
	/// read as the configuration errors they are and NAME THE COIL, which the
	/// library exception cannot do -- `meq::Coil` does not know it came from a
	/// file or which block it was.
	///
	/// @throws ConfigError naming the offending `[[coils]]` block by the name
	///         it was given, or by `coils[i]` if it was not named.
	///
	/// **NON-CONST, BECAUSE AN INVERSE SOLVE MOVES THE CURRENTS.** A forward
	/// caller holds it as `std::shared_ptr<CoilSet const>` and loses nothing;
	/// GradShafranovSolver::setFreeCurrents() needs the same object writable,
	/// so the source it wraps and the currents it solves for are one set.
	std::shared_ptr<CoilSet> makeCoilSet( CoilConfig const &config,
	                                      double mu0 = vacuumPermeability,
	                                      std::string const &configFileName = std::string() );

	/**
	 * The `Free` currents of a `[[coils]]` / `[[circuits]]` description, as the
	 * circuits GradShafranovSolver::setFreeCurrents() takes, with coil indices
	 * into the set makeCoilSet() builds from the same configuration.
	 *
	 * A free coil outside every circuit is its own one-member circuit with
	 * multiplier 1, and comes first, in file order; then every free
	 * `[[circuits]]` block, in file order. **ONE READER**: the driver and every
	 * test that poses a file's inverse problem through the library call this,
	 * so the two cannot wire a circuit differently and both converge.
	 *
	 * Empty when nothing is free.
	 */
	std::vector< FreeCircuit > makeFreeCircuits( CoilConfig const &config );

	/// Construct the ANALYTIC conductor field `[conductors]` asks for, or a
	/// null pointer when it asks for nothing -- `ConductorModel::Meshed`, or a
	/// file with no `[[coils]]` at all.
	///
	/// **A NULL RETURN IS THE ORDINARY CASE, AS makeCoilSet()'s IS, AND IT IS
	/// WHAT KEEPS THE MESHED ROUTE FREE.** Every shift inside the solver is
	/// guarded on a null meq::ConductorField, so a configuration that does not
	/// ask for the split runs the code it always ran and answers bit for bit.
	/// That is a standing requirement (CLAUDE_FB.md, *The meshed route is the
	/// split's instrument, and it stays first class*), and
	/// ConductorSubtraction.cpp's control case is what asserts it.
	///
	/// **THE TWO NON-NULL RETURNS ARE DIFFERENT MACHINES AND NOT TWO WAYS OF
	/// WRITING ONE.** `ConductorModel::Subtracted` gives the same rectangles
	/// meq::CoilSet carries, evaluated rather than meshed, and must reproduce
	/// the meshed answer to the discretisation.
	/// `ConductorModel::Filament` collapses each rectangle to a point at its
	/// centre carrying the same total current, which is a per-cent-level
	/// different field near the conductors -- see ConductorModel::Filament.
	///
	/// The caller owns the result and must keep it alive for the whole solve:
	/// GradShafranovSolver::setConductorField() BORROWS.
	///
	/// @throws ConfigError naming the offending `[[coils]]` block, exactly as
	///         makeCoilSet() does and for the same reason -- meq::Coil and
	///         meq::CurrentFilament do not know they came from a file.
	std::shared_ptr<ConductorField const>
		makeConductorField( CoilConfig const &coils,
		                    ConductorConfig const &conductors,
		                    double mu0 = vacuumPermeability,
		                    std::string const &configFileName = std::string() );

	/**
	 * WHETHER A CONFIGURATION'S BOX ENDS ARE MESHED: a box support
	 * (`[source] SupportShape = "box"`) meshed by `[mesh.generate]` with
	 * `AlignPlasma` and the plasma box given. Then the generator meshes each
	 * end as throatPolygonsOf()'s polygon and tags the vacuum beyond it
	 * meq::beyondThroatAttribute, and the driver keeps the source off those
	 * elements (EDGE-NEWTON-PLAN.md section 1.9, assumption 2).
	 */
	bool boxEndsMeshed( Configuration const &config );

	/**
	 * THE BOX'S TWO END POLYGONS, lower then upper: meq::throatPlane() at
	 * z = -AxialEdge and AxialEdge, through `[mesh.generate] PlasmaRMax` to
	 * the arc of `Radius`.
	 * @throws std::invalid_argument where boxEndsMeshed() is false, or as
	 *         throatPlane() does.
	 */
	std::vector< ThroatPolygon > throatPolygonsOf( Configuration const &config );
}

#endif // MEQ_SOURCEFACTORY_HPP
