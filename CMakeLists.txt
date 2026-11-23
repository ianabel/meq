# meq -- the Maryland Equilibrium Solver.
#
# A hybridizable discontinuous Galerkin solver for the fixed-boundary
# Grad-Shafranov equation, built on MFEM's DarcyForm.
#
# This is the stage-2 build of the port onto MFEM 4.9.1. Stages 1 and 2 cover
# configuration, profiles, the source term and the linear HDG Grad-Shafranov
# operator, and build them into meq_core with unit tests and a convergence test.
# The residual estimator (src/meq/Estimator.hpp) and the driver (apps/meq.cpp)
# still speak the old Waterloo HDG API, which no longer exists in 4.9.1, so they
# are not compiled by anything here yet; see MEQ_BUILD_APP below and
# git commit 635aa3d for what happened to the rest, in the removed attic/.

cmake_minimum_required(VERSION 3.20)

project(meq
	VERSION 0.1.0
	DESCRIPTION "Hybridizable DG solver for the Grad-Shafranov equation"
	LANGUAGES CXX)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# C++23, host and device, to match MaNTA, which loads MEQ as a plugin into its
# own process (MANTA-PLUGIN-ABI-PLAN.md on manta/plugin-abi measured the move:
# nothing in the tree changes behaviour).
set(CMAKE_CXX_STANDARD 23)

# ---------------------------------------------------------------------------
# The ABI options: building MEQ to share a process with MaNTA
# ---------------------------------------------------------------------------
#
# Every one of these is OFF by default, and the default build is the one the
# rest of this file and every MEASUREMENTS.md table describes. They exist so
# that a build whose objects end up in the same process as MaNTA's -- a
# physics plugin MaNTA dlopens (MaNTA's MEQ-INTERFACE-BRIEF, section 7.2) --
# can be compiled the way MaNTA's own objects are. MANTA-PLUGIN-ABI-PLAN.md is
# the record of what each one does to MEQ's answers, measured, and of the
# alternative that makes most of them unnecessary. The standard is not one of
# them: MEQ is C++23 on every build, as MaNTA is.
#
#   MEQ_MARCH          a concrete -march= for the host compiler; empty is
#                      baseline x86-64, which is the default.
#   MEQ_FP_CONTRACT_OFF  -ffp-contract=off beside MEQ_MARCH, ON by default when
#                      MEQ_MARCH is set. -march=znver2 brings FMA, and both g++
#                      and clang then contract a*b+c at -O3, which breaks the
#                      host's bit-identity with meq::DeviceRows (compiled
#                      -fmad=false against a no-FMA host, see below) and moves
#                      every printed digit that rounds twice today.
#   MEQ_EIGEN_USE_BLAS defines EIGEN_USE_BLAS on every translation unit of this
#                      build, so the four that include Eigen send their dense
#                      products to the BLAS MFEM already links (MKL, lp64).
#   MEQ_MANTA_PC       a manta.pc. When given, its Cflags decide the two
#                      above: -march=, -DEIGEN_USE_BLAS. A -std= other than
#                      MEQ's is warned about, not adopted.
set(MEQ_MANTA_PC "" CACHE FILEPATH
	"A MaNTA manta.pc whose ABI flags (-march, -DEIGEN_USE_BLAS) this build adopts")
set(_meq_abi_march_default "")
set(_meq_abi_blas_default OFF)
if(MEQ_MANTA_PC)
	if(NOT EXISTS "${MEQ_MANTA_PC}")
		message(FATAL_ERROR "meq: MEQ_MANTA_PC=${MEQ_MANTA_PC} does not exist")
	endif()
	file(STRINGS "${MEQ_MANTA_PC}" _meq_manta_cflags REGEX "^Cflags:")
	if(_meq_manta_cflags MATCHES "-std=c\\+\\+([0-9][0-9])")
		if(NOT CMAKE_MATCH_1 STREQUAL CMAKE_CXX_STANDARD)
			message(WARNING "meq: ${MEQ_MANTA_PC} asks for -std=c++${CMAKE_MATCH_1} "
				"and MEQ is C++${CMAKE_CXX_STANDARD} on every build")
		endif()
	endif()
	if(_meq_manta_cflags MATCHES "-march=([^ \t]+)")
		set(_meq_abi_march_default "${CMAKE_MATCH_1}")
	else()
		# MaNTA's build records an EMPTY architecture when MANTA_NATIVE_ARCH is
		# off or -march=native is not accepted (its clang19 tree here). That
		# is then baseline, and baseline is what MEQ does anyway.
		message(STATUS "meq: ${MEQ_MANTA_PC} carries no -march=; MEQ stays baseline")
	endif()
	if(_meq_manta_cflags MATCHES "-DEIGEN_USE_BLAS")
		set(_meq_abi_blas_default ON)
	endif()
	if(NOT _meq_manta_cflags MATCHES "-DEIGEN_DONT_PARALLELIZE")
		message(WARNING "meq: ${MEQ_MANTA_PC} does not define EIGEN_DONT_PARALLELIZE "
			"and meq_core does; the two Eigen configurations then differ in "
			"parallelize_gemm, which is one ODR violation this option cannot remove")
	endif()
	# The pc file decides, every configure: a value cached by an earlier run
	# of this block must not outvote the file it was read from.
	set(MEQ_MARCH "${_meq_abi_march_default}" CACHE STRING "" FORCE)
	set(MEQ_EIGEN_USE_BLAS "${_meq_abi_blas_default}" CACHE BOOL "" FORCE)
	if(_meq_abi_march_default)
		set(MEQ_FP_CONTRACT_OFF ON CACHE BOOL "" FORCE)
	else()
		set(MEQ_FP_CONTRACT_OFF OFF CACHE BOOL "" FORCE)
	endif()
	unset(_meq_manta_cflags)
endif()
set(MEQ_MARCH "${_meq_abi_march_default}" CACHE STRING
	"A concrete -march for the host compiler, e.g. znver2; empty is baseline x86-64")
option(MEQ_EIGEN_USE_BLAS "Define EIGEN_USE_BLAS on every MEQ translation unit"
	${_meq_abi_blas_default})
unset(_meq_abi_march_default)
unset(_meq_abi_blas_default)
if(MEQ_MARCH STREQUAL "native")
	# The point of a concrete name is that a mismatch is a compile error on
	# the wrong machine rather than an illegal instruction at run time.
	message(FATAL_ERROR "meq: MEQ_MARCH must name an architecture (g++ -march=native "
		"-Q --help=target | grep -- -march= prints this machine's), not native")
endif()
if(MEQ_MARCH)
	set(_meq_fp_contract_default ON)
else()
	set(_meq_fp_contract_default OFF)
endif()
option(MEQ_FP_CONTRACT_OFF
	"-ffp-contract=off, so a -march with FMA rounds as the baseline build does"
	${_meq_fp_contract_default})
unset(_meq_fp_contract_default)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(MEQ_MARCH)
	add_compile_options(
		"$<$<COMPILE_LANGUAGE:CXX>:-march=${MEQ_MARCH}>"
		"$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-march=${MEQ_MARCH}>")
endif()
if(MEQ_FP_CONTRACT_OFF)
	add_compile_options(
		"$<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>"
		"$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
endif()
if(MEQ_EIGEN_USE_BLAS)
	# Directory-wide rather than on meq_core: a test or an app that includes
	# Eigen beside meq_core must instantiate the same products, or the linker
	# keeps one of two different bodies under one name.
	add_compile_definitions(EIGEN_USE_BLAS)
endif()
if(MEQ_MARCH OR MEQ_EIGEN_USE_BLAS)
	message(STATUS "meq: ABI options: -march=${MEQ_MARCH}, "
		"fp-contract-off=${MEQ_FP_CONTRACT_OFF}, EIGEN_USE_BLAS=${MEQ_EIGEN_USE_BLAS}")
endif()

# For clangd and everything else that wants to know how a file is compiled.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ---------------------------------------------------------------------------
# Where things go
# ---------------------------------------------------------------------------
#
# THE SOURCE TREE IS THE CHECKOUT AND NOTHING ELSE. It is one of four
# directories in a project directory, and the other three are untracked and
# can be deleted whenever their contents are no longer wanted:
#
#     <project>/source/            this repository
#     <project>/builds/<name>/     one build tree per configuration
#     <project>/install/<name>/    what `cmake --install` of builds/<name> puts there
#     <project>/runs/              everything a run of meq or of tools/ writes
#
# Nothing builds, tests or runs in source/. A build tree inside it is refused
# rather than gitignored, because an ignore pattern is how a tree fills with
# output nobody notices. The tests run in their own build tree (tests/
# CMakeLists.txt), and the tools write under runs/ (tools/meqpaths.py).
get_filename_component(MEQ_PROJECT_DIR "${PROJECT_SOURCE_DIR}/.." ABSOLUTE)
file(RELATIVE_PATH _meq_binary_from_source "${PROJECT_SOURCE_DIR}" "${PROJECT_BINARY_DIR}")
if(NOT _meq_binary_from_source MATCHES "^\\.\\.(/|$)")
	message(FATAL_ERROR
		"meq: the build tree ${PROJECT_BINARY_DIR} is inside the source tree. "
		"Build out of it, in ${MEQ_PROJECT_DIR}/builds/<name>:\n"
		"    cmake -S ${PROJECT_SOURCE_DIR} -B ${MEQ_PROJECT_DIR}/builds/double\n"
		"and delete the CMakeCache.txt and CMakeFiles/ this attempt left in "
		"${PROJECT_BINARY_DIR}.")
endif()
unset(_meq_binary_from_source)

# install/<name> for builds/<name>, so a double and a single build install side
# by side and either build tree can then be deleted.
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
	get_filename_component(_meq_build_name "${PROJECT_BINARY_DIR}" NAME)
	set(CMAKE_INSTALL_PREFIX "${MEQ_PROJECT_DIR}/install/${_meq_build_name}"
		CACHE PATH "Install prefix" FORCE)
	unset(_meq_build_name)
endif()

# The installed binary must find the shared libraries it was linked against
# (cuDSS, the hand-built SuiteSparse) after the build tree has gone.
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

set(MEQ_RUNS_DIR "${MEQ_PROJECT_DIR}/runs" CACHE PATH
	"Where tools/ write their run products; tests that read a tool's answer look here")

option(MEQ_BUILD_TESTS "Build the unit tests" ON)

# ON since stage 7e: meq is the driver now -- apps/meq.cpp, its command
# line, over src/meq/Run.cpp, the run -- not the legacy vacuum-field
# program built on MFEM 4.5.1's HDGBilinearForm. It needs MFEM, so a build
# without it turns this off after find_package(MFEM) below, and gets the
# MFEM-free half and no executable, which is what CI does.
option(MEQ_BUILD_APP "Build the meq executable" ON)

# The Python module, `import meq`: a third front end on meq::Run beside meq and
# meq-convert (PYTHON-PLAN.md). Built when the executable is -- it needs the
# same MFEM -- and when extern/pybind11 is populated; python/CMakeLists.txt has
# the rest.
option(MEQ_PYTHON "Build the meq Python module" ON)

# gcov instrumentation, off by default. When on it is attached to meq_core
# PUBLIC, so the flags reach the test executables as well -- gcov needs both
# the compile and the link side on every object it reports, and a test binary
# that merely links an instrumented library produces no .gcda of its own.
#
# Deliberately an option rather than a build type: a coverage build wants -O0
# and a release build wants -O3, and that difference should be chosen rather
# than inherited from whatever CMAKE_BUILD_TYPE happens to be set to.
#
# THE REASON THAT USED TO BE GIVEN HERE WAS WRONG, and it is worth recording
# because it sent people to build meq in Debug for nothing. It said forcing -O0
# through CMAKE_BUILD_TYPE would drop NDEBUG and change which MFEM_ASSERTs are
# live. It would not. MFEM_ASSERT is gated on MFEM_DEBUG, never on NDEBUG
# (general/error.hpp), and this install has MFEM_DEBUG = NO -- so every
# MFEM_ASSERT is already dead in every meq build, and no consumer-side flag can
# revive one. meq's own sources contain no assert() at all, so -DNDEBUG
# disables nothing of meq's either: it is inert here.
#
# Recovering those assertions needs a SECOND MFEM install configured
# MFEM_DEBUG=YES, which is a different and much larger undertaking than a
# CMAKE_BUILD_TYPE. Audited 2026-09-02.
option(MEQ_ENABLE_COVERAGE "Build with gcov instrumentation" OFF)

if(MEQ_ENABLE_COVERAGE)
	if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
		message(FATAL_ERROR "MEQ_ENABLE_COVERAGE needs gcc or clang")
	endif()
	add_library(meq_coverage INTERFACE)
	target_compile_options(meq_coverage INTERFACE --coverage -O0 -g)
	target_link_options(meq_coverage INTERFACE --coverage)
	message(STATUS "meq: coverage instrumentation ON (-O0, --coverage)")
endif()

# A single-configuration generator with no build type gets no optimisation at
# all, which for a finite element code is the difference between a test suite
# that runs and one that is waited on.
get_property(_meq_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT _meq_multi_config AND NOT CMAKE_BUILD_TYPE)
	set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
	set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
		Debug Release RelWithDebInfo MinSizeRel)
endif()

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------

# MODULE mode explicitly: cmake/FindMFEM.cmake reads the flags out of the make
# build's config/config.mk, which is the only description an in-source MFEM
# build leaves behind. See that file for why there is no config package to use.
# NOT REQUIRED, deliberately.
#
# meq's solver needs MFEM, but half the library does not: Config, Profiles,
# Source and SourceFactory are free of it by design, which is what lets the
# configuration and profile layers be unit tested without the numerics.
#
# That split is what makes continuous integration possible at all here. The
# MFEM meq builds against is a local branch (gf-hdg-subdomains-dev in
# ../mfem-hdg-dev) that is not published on any remote, so a hosted CI runner
# cannot obtain it. Without this, CMake could not configure there and nothing
# could be tested. With it, CI builds and tests the MFEM-free half and runs
# the naming check over it.
#
# A developer build finds MFEM and gets everything; nothing about the full
# build changes. If MFEM is missing the configure output says exactly what is
# being skipped rather than quietly building less than you asked for.
find_package(MFEM MODULE)

if(NOT MFEM_FOUND)
	message(STATUS "meq: MFEM not found -- building the MFEM-free subset only.")
	message(STATUS "meq:   excluded: the solver, the estimator, every convergence test")
	message(STATUS "meq:   set MFEM_DIR to a built MFEM to get the whole library")
	# AND NO EXECUTABLE, WHATEVER MEQ_BUILD_APP SAYS. apps/meq.cpp and
	# apps/meq-convert.cpp include mfem.hpp and drive meq::Run, which is in the
	# MFEM half, so with the option left at its default the MFEM-free build
	# would fail on them. Shadowing the option here is what makes "no MFEM"
	# mean the subset, for the Python module (inside the same block) as well.
	if(MEQ_BUILD_APP)
		message(STATUS "meq:   and no meq, meq-convert or Python module, which need it")
		set(MEQ_BUILD_APP OFF)
	endif()
elseif(NOT MFEM_USE_SUITESPARSE AND NOT MFEM_USE_MKL_PARDISO)
	# A DIRECT TRACE SOLVER ON THE HOST IS A REQUIREMENT, NOT AN OPTION. There
	# is no iterative fallback: GMRES on MEQ's trace system was measured
	# unviable (M-179), and cuDSS alone needs a Device for every run.
	message(FATAL_ERROR
		"meq: the MFEM at ${MFEM_DIR} has neither SuiteSparse (UMFPack) nor "
		"oneMKL PARDISO. MEQ needs one of them to solve on the host. Build MFEM "
		"with MFEM_USE_SUITESPARSE=YES (install SuiteSparse, e.g. "
		"libsuitesparse-dev) or MFEM_USE_MKL_PARDISO=YES (install oneMKL), "
		"then reconfigure. cuDSS alone is not enough: it needs a device.")
endif()

# ONE MKL THREADING LAYER, OR NONE. MFEM's link line names MKL twice -- once
# from BLAS_LIBRARIES and once from MKL_PARDISO_LIBRARIES -- and both are cached
# RESULTS of MFEM's configure, so an MFEM configured fresh rather than from the
# reference cache resolves PARDISO to its default component, `mkl_sequential`,
# beside BLAS's `mkl_gnu_thread`. Such a line links and runs: `meq` binds
# whichever layer the loader meets first, the Python module's static MKL binds
# the other, and the two front ends write different answers. The
# layers are alternatives, so two on one line is a configuration error in the
# MFEM install, and CLAUDE_MFEM.md, *Rebuilding MFEM*, says how to repair it.
if(MFEM_FOUND)
	set(_meq_mkl_layers "")
	foreach(_item IN LISTS MFEM_LIBRARIES)
		if(_item MATCHES "mkl_(sequential|gnu_thread|intel_thread|tbb_thread)")
			list(APPEND _meq_mkl_layers "${CMAKE_MATCH_1}")
		endif()
	endforeach()
	list(REMOVE_DUPLICATES _meq_mkl_layers)
	list(LENGTH _meq_mkl_layers _meq_mkl_layer_count)
	if(_meq_mkl_layer_count GREATER 1)
		message(FATAL_ERROR
			"meq: the MFEM at ${MFEM_DIR} links ${_meq_mkl_layer_count} MKL "
			"threading layers (${_meq_mkl_layers}), read out of "
			"${MFEM_CONFIG_MK}. They are alternatives: the loader binds one, "
			"and a static link of the other (the Python module's) gives "
			"different answers. Reconfigure that MFEM with the reference "
			"build's MKL_PARDISO_* cache entries (mkl_gnu_thread), reinstall it, "
			"and configure this tree afresh.")
	endif()
	unset(_meq_mkl_layers)
	unset(_meq_mkl_layer_count)
endif()

# NetCDF, for the driver's output grid. Optional in the same spirit as MFEM: a
# tree without it still builds and tests everything else, and the writer is the
# only thing that goes missing. Found through pkg-config because that is how
# netcdf-cxx4 ships -- it has no CMake config -- and the C++4 API is the one
# MaNTA writes with, which matters because the two codes are meant to exchange
# these files.
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
	pkg_check_modules(NETCDFCXX QUIET IMPORTED_TARGET netcdf-cxx4)
endif()

if(NETCDFCXX_FOUND)
	message(STATUS "meq: netcdf-cxx4 ${NETCDFCXX_VERSION}")
else()
	message(STATUS "meq: netcdf-cxx4 not found -- the NetCDF writer is excluded.")
	message(STATUS "meq:   install libnetcdf-c++4-dev to get it")
endif()

# toml11, header only, used by Config. The checkout carries two layouts:
#
#   include/toml.hpp        + include/toml11/*.hpp   -- the normal one
#   single_include/toml.hpp                          -- one amalgamated header
#
# include/ is the one to put on the search path. It resolves both #include
# "toml.hpp" (which is what src/meq/Config.hpp uses) and the individual
# #include "toml11/value.hpp" style, whereas single_include/ resolves only the
# first. Putting both on the path would give two different toml.hpp for the
# preprocessor to choose between, so only one is added.
# toml11 is a submodule at extern/toml11, pinned to a commit, as MaNTA does it.
# MFEM deliberately is not: its history is enormous and it needs an out-of-tree
# build anyway, so it stays a hand-built library found through MFEM_DIR.
if(NOT DEFINED TOML11_DIR AND DEFINED ENV{TOML11_DIR})
	set(_toml11_dir_default "$ENV{TOML11_DIR}")
else()
	set(_toml11_dir_default "${CMAKE_CURRENT_SOURCE_DIR}/extern/toml11")
endif()

set(TOML11_DIR "${_toml11_dir_default}" CACHE PATH
	"Root of the toml11 checkout (header only)")
unset(_toml11_dir_default)

find_path(TOML11_INCLUDE_DIR
	NAMES toml.hpp
	HINTS "${TOML11_DIR}"
	PATH_SUFFIXES include single_include
	NO_DEFAULT_PATH
	DOC "Directory containing toml11's toml.hpp")

if(NOT TOML11_INCLUDE_DIR)
	if(TOML11_DIR STREQUAL "${CMAKE_CURRENT_SOURCE_DIR}/extern/toml11")
		# Much the most likely cause: a fresh clone without --recursive.
		message(FATAL_ERROR
			"toml11 not found at ${TOML11_DIR}.\n"
			"It is a git submodule and has not been checked out. Run:\n"
			"    git submodule update --init --recursive\n"
			"Or point -DTOML11_DIR=... at a toml11 checkout elsewhere.")
	else()
		message(FATAL_ERROR
			"toml11 not found under TOML11_DIR=${TOML11_DIR}.\n"
			"Point -DTOML11_DIR=... at a toml11 checkout containing "
			"include/toml.hpp or single_include/toml.hpp.")
	endif()
endif()

mark_as_advanced(TOML11_INCLUDE_DIR)

# An IMPORTED INTERFACE target so the include directory is treated as a system
# one: toml11 is a deep template library and its warnings are not ours to fix.
add_library(toml11::toml11 INTERFACE IMPORTED)
set_target_properties(toml11::toml11 PROPERTIES
	INTERFACE_INCLUDE_DIRECTORIES "${TOML11_INCLUDE_DIR}")

# ---------------------------------------------------------------------------
# meq_core
# ---------------------------------------------------------------------------

# Listed explicitly rather than globbed: a glob is not re-run when a file
# appears, so a new source silently fails to build until someone re-runs cmake
# by hand, and a stale file left in the tree silently starts building again.
#
# src/meq/GradShafranov.cpp joined this list in stage 2, ported from
# HDGBilinearForm to DarcyForm. src/meq/Estimator.{hpp,cpp} joined it in stage 6:
# the residual estimator of refs/HDG-GradShafranov-Adaptive.pdf eq (20), rewritten
# rather than ported. The old header called GridFunction::GetValueFacet, which was
# a patch carried by the old MFEM branch and is not in 4.9.1, and it also used the
# raw psi_h where the published estimator uses the post-processed psi*.
#
# src/meq/Solution.hpp is gone rather than ported: it wrapped hand-rolled block
# offsets and a second set of finite element spaces around what DarcyForm now
# owns itself. What was left of its job lives on GradShafranovSolver.
set(MEQ_CORE_SOURCES
	src/meq/BandEdge.cpp
	src/meq/BoundaryShape.cpp
	src/meq/BuildInfo.cpp
	src/meq/Coils.cpp
	src/meq/ConductorField.cpp
	src/meq/ConductorStore.cpp
	src/meq/Config.cpp
	src/meq/ContinuousField.cpp
	src/meq/ContinuousFieldDevice.cpp
	src/meq/CriticalPoints.cpp
	src/meq/CutRoute.cpp
	src/meq/CutRouteDevice.cpp
	src/meq/CutRule.cpp
	src/meq/Estimator.cpp
	src/meq/Crossings.cpp
	src/meq/Dataset.cpp
	src/meq/DeviceNPCDevice.cpp
	src/meq/Dual.cpp
	src/meq/AxisSearch.cpp
	src/meq/AxisSearchDevice.cpp
	src/meq/DeviceBasis.cpp
	src/meq/DeviceQuadrature.cpp
	src/meq/DeviceQuadratureDevice.cpp
	src/meq/DeviceRows.cpp
	src/meq/DeviceRowsDevice.cpp
	src/meq/Digest.cpp
	src/meq/ExteriorDtN.cpp
	src/meq/Field.cpp
	src/meq/FluxExtraction.cpp
	src/meq/FluxFamily.cpp
	src/meq/FluxSurfaces.cpp
	src/meq/GradShafranov.cpp
	src/meq/Inverse.cpp
	src/meq/Materials.cpp
	src/meq/MirrorExtraction.cpp
	src/meq/MirrorGeometry.cpp
	src/meq/Output.cpp
	src/meq/PlasmaComponent.cpp
	src/meq/PointLocator.cpp
	src/meq/PointLocatorDevice.cpp
	src/meq/Profiles.cpp
	src/meq/RegularisedLeastSquares.cpp
	src/meq/ResidentIterate.cpp
	src/meq/ResidentIterateDevice.cpp
	src/meq/RotatingSource.cpp
	src/meq/Run.cpp
	src/meq/SafetyFactor.cpp
	src/meq/SafetyFactorShape.cpp
	src/meq/SafetyFactorShapeDevice.cpp
	src/meq/SafetyFactorSolve.cpp
	src/meq/SafetyFactorTangent.cpp
	src/meq/Sampler.cpp
	src/meq/Source.cpp
	src/meq/SourceFactory.cpp
	src/meq/SourceView.cpp
	src/meq/SourceViewDevice.cpp
	src/meq/StageChecksum.cpp
	src/meq/StageChecksumMfem.cpp
	src/meq/StoredEquilibrium.cpp
	src/meq/SurfaceAverage.cpp
	src/meq/SurfaceFit.cpp
	src/meq/ThroatPolygon.cpp
	src/meq/WarmStart.cpp
	src/meq/Zernike.cpp)

# Sources that will not compile without MFEM. Filtered out when it is absent;
# see the find_package note above for why that case exists at all.
set(MEQ_CORE_SOURCES_NEEDING_MFEM
	src/meq/BuildInfo.cpp
	src/meq/ContinuousField.cpp
	src/meq/ContinuousFieldDevice.cpp
	src/meq/CriticalPoints.cpp
	src/meq/Crossings.cpp
	src/meq/CutRoute.cpp
	src/meq/CutRouteDevice.cpp
	src/meq/DeviceNPCDevice.cpp
	src/meq/Dual.cpp
	src/meq/AxisSearch.cpp
	src/meq/AxisSearchDevice.cpp
	src/meq/DeviceBasis.cpp
	src/meq/DeviceQuadrature.cpp
	src/meq/DeviceQuadratureDevice.cpp
	src/meq/DeviceRows.cpp
	src/meq/DeviceRowsDevice.cpp
	src/meq/Estimator.cpp
	src/meq/Field.cpp
	src/meq/FluxExtraction.cpp
	src/meq/FluxSurfaces.cpp
	src/meq/GradShafranov.cpp
	src/meq/Inverse.cpp
	src/meq/MirrorExtraction.cpp
	src/meq/Output.cpp
	src/meq/PointLocator.cpp
	src/meq/PointLocatorDevice.cpp
	src/meq/ResidentIterate.cpp
	src/meq/ResidentIterateDevice.cpp
	# The run: meq's and every front end's, so the solver and the output.
	src/meq/Run.cpp
	# The q-driven system and its least squares are MFEM-free and CI gates
	# them (SafetyFactor.cpp, SafetyFactorSolve.cpp); what needs a mesh is the
	# equilibrium solved at a spline and its tangent, here.
	src/meq/SafetyFactorShape.cpp
	src/meq/SafetyFactorShapeDevice.cpp
	src/meq/SafetyFactorTangent.cpp
	src/meq/Sampler.cpp
	src/meq/SourceView.cpp
	src/meq/SourceViewDevice.cpp
	# The instrument's probes over mfem::Vector and mfem::Array<int>. The
	# instrument itself, src/meq/StageChecksum.cpp, is MFEM-free, because
	# src/meq/SafetyFactor.cpp probes the seam back into plain doubles.
	src/meq/StageChecksumMfem.cpp
	src/meq/StoredEquilibrium.cpp
	src/meq/SurfaceAverage.cpp
	src/meq/WarmStart.cpp)

# src/meq/FluxFamily.cpp is DELIBERATELY ABSENT from that list, and it is the
# newest member of the MFEM-free half. IN-6 splits in two: turning a solved
# psi_h and q_h into a family of flux surfaces needs a mesh and is
# src/meq/FluxExtraction.cpp, which is on the list above; holding that family,
# interpolating it in the flux label, and CACHING it per psi is plain doubles in
# and out.
#
# The split is not tidiness. The cache's invalidation rule IS
# MANTA-COUPLING.md section 8 -- a served answer must equal a cold one BIT FOR
# BIT and a stale cache must be impossible rather than unlikely -- and that is
# the part of IN-6 with a stated obligation attached. Continuous integration
# cannot obtain the MFEM branch meq needs, so the contract is gated there and
# only the extraction waits for a developer build.

# src/meq/PlasmaComponent.cpp is ABSENT from it too, and for a third reason
# rather than the first two: XP-1's flood fill is a connected-component
# labelling of a CSR graph -- plain integers in, a mask out -- and the
# disconnected configurations worth testing (two lobes touching at a vertex, two
# lobes bridged by a single element, a seed in the wrong lobe) are far easier to
# write down as graphs than as meshes. The mesh half is three lines in
# GradShafranovSolver and is where MFEM enters.

# src/meq/Coils.cpp is ABSENT from it too, and for the same reasons: a coil is
# a rectangle, a current and an elliptic-integral kernel -- geometry and special
# functions, plain doubles in and out. FB-2 needs it and CI can test it.

# src/meq/ConductorField.cpp is ABSENT for the same reasons and one more that is
# a DESIGN CONSTRAINT rather than a convenience. It is psi_c, the conductors'
# own field, for the conductor split psi = psi_c + psi_p -- a sum of
# elliptic-integral kernels, plain doubles in and out. Its mesh check therefore
# CANNOT take an mfem::Mesh: it is a per-POINT predicate, coincides(), that the
# caller loops over the mesh's vertices and nodes. That is not a limitation
# worked around, it is what keeps the physics unit-testable and puts the mesh
# walking where meshes already live.

# src/meq/Materials.cpp is ABSENT from it too: the element record's
# material table, the region rule and the bookkeeping that turns per-element
# weights into fractions are plain doubles in and out. Which material a
# quadrature point belongs to is asked by the solver, which is where MFEM enters.

# src/meq/ExteriorDtN.cpp is ABSENT from that list for the same reasons, and it
# is the newest member of the MFEM-free half: it is the exterior
# Dirichlet-to-Neumann map of a semicircle, which is special functions and
# geometry -- Legendre polynomials and a Gauss-Legendre rule from Boost, plain
# doubles in and out. That is deliberate, so that FB-0's acceptance is a UNIT
# test CI can run rather than a convergence study it cannot build.

# src/meq/CutRule.cpp is ABSENT from it too: Fries & Omerovic's cut rule on a
# reference triangle takes a polynomial's Bernstein coefficients and returns
# reference points and weights -- plain scalars in and out, a template on the
# scalar so that one suite runs in double and in single. The element's own
# polynomial is read off mfem::FiniteElement by SourceIntegrator, which is
# where MFEM enters. EDGE-NEWTON-PLAN.md section 4.5.

# src/meq/RegularisedLeastSquares.cpp is ABSENT from it too: the inverse solve's
# dense corner, INVERSE-AND-RECONSTRUCTION-PLAN.md IV-2, is a least squares of
# order tens -- plain doubles in, a step out, Eigen inside the .cpp as
# SurfaceFit's is. It was measured against mfem::DenseMatrixSVD and taken
# MFEM-free so that CI gates it; see its header for the rest of the reason.

# src/meq/SurfaceFit.cpp is DELIBERATELY ABSENT from that list. IN-3's fit is a
# linear least-squares problem against a point cloud -- plain doubles in,
# coefficients out -- so it is MFEM-free in the same way and for the same two
# reasons as Profiles, Source and Zernike: it is testable without the finite
# element library, and CI, which cannot obtain the MFEM branch meq needs, can
# build and test it. The price is that a caller holding a meq::AngleParametrisation
# writes a two-line loop to turn it into meq::SurfaceSample rather than passing
# it straight in; src/meq/SurfaceFit.hpp prints that loop.

# And the one that additionally needs netcdf-cxx4. Kept separate because the two
# dependencies are independent: a tree with MFEM and no NetCDF builds everything
# but the grid writer.
set(MEQ_CORE_SOURCES_NEEDING_NETCDF
	src/meq/ConductorStore.cpp
	src/meq/Output.cpp
	src/meq/Run.cpp
	src/meq/StoredEquilibrium.cpp)

# Boost.Math, header only, for meq_core rather than only for the tests.
#
# src/meq/Zernike.cpp needs Jacobi polynomials: the Zernike radial polynomial is
# a Jacobi polynomial under a coordinate change,
#
#     R_n^m( rho ) = (-1)^((n-m)/2) rho^m P_((n-m)/2)^(m,0)( 1 - 2 rho^2 )
#
# so `boost::math::jacobi` and `jacobi_prime` supply both the value and an EXACT
# derivative, where a hand-rolled recurrence would supply one of them and a
# maintenance burden. Verified against six closed forms and against
# R_n^m( 1 ) = 1 for every admissible mode to n = 30 before being adopted.
#
# HEADER ONLY, so this adds no link dependency and nothing to distribute. It
# does mean Boost is now required to build the LIBRARY and not merely the tests,
# which is a real change to the dependency posture -- INSTALL.md and the install
# chapter of docs/ both say so. CI already installs libboost-test-dev, which
# brings the headers with it.
find_package(Boost CONFIG REQUIRED)

# Eigen, header only, for meq_core -- REQUIRED rather than optional.
#
# src/meq/SurfaceFit.cpp used to carry about a hundred and fifty lines of
# hand-rolled Householder QR and one-sided Jacobi SVD. Both are well-known
# algorithms with well-maintained implementations, and the standing preference
# in CLAUDE.md is to take the library: the chance of having written the perfect
# Householder reduction AND being able to maintain it indefinitely is low. It is
# NOT a performance decision and the measurement says so -- Eigen and the
# hand-written pair are within a factor of two on meq's own workload, and the
# whole least-squares solve is under half a per cent of the extraction chain.
# tests/performance/InversionScaling.cpp is that table.
#
# REQUIRED, and deliberately not optional-with-a-fallback: keeping the
# hand-written pair alive as a second code path would preserve exactly the
# maintenance burden the swap exists to remove, and a numerical path that is
# only compiled on some machines is a path that is only tested on some machines.
#
# HEADER ONLY, so it adds no link dependency and nothing to distribute, and
# src/meq/SurfaceFit.hpp does not mention it -- the include is confined to the
# .cpp, so SurfaceFit stays MFEM-free and Eigen-free to its consumers, which is
# what lets CI build and test it without the MFEM branch it cannot obtain.
# INSTALL.md and the install chapter of docs/ both enumerate dependencies and
# say so, and ci.yml installs libeigen3-dev.
find_package(Eigen3 3.3 REQUIRED NO_MODULE)

# The port is being done file by file, so a source in the list above may not
# have been written yet. Configure with what is there and say what is missing,
# rather than failing and blocking everything else in the tree.
set(MEQ_CORE_SOURCES_PRESENT "")
set(_meq_core_missing "")
foreach(_source IN LISTS MEQ_CORE_SOURCES)
	list(FIND MEQ_CORE_SOURCES_NEEDING_MFEM "${_source}" _needs_mfem)
	list(FIND MEQ_CORE_SOURCES_NEEDING_NETCDF "${_source}" _needs_netcdf)
	if(NOT MFEM_FOUND AND NOT _needs_mfem EQUAL -1)
		# Not "missing" -- deliberately excluded. Kept out of _meq_core_missing
		# so the two reasons a source is absent stay tellable apart.
		list(APPEND _meq_core_no_mfem "${_source}")
	elseif(NOT NETCDFCXX_FOUND AND NOT _needs_netcdf EQUAL -1)
		list(APPEND _meq_core_no_netcdf "${_source}")
	elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${_source}")
		list(APPEND MEQ_CORE_SOURCES_PRESENT "${_source}")
	else()
		list(APPEND _meq_core_missing "${_source}")
	endif()
endforeach()

if(_meq_core_missing)
	string(REPLACE ";" ", " _meq_core_missing_text "${_meq_core_missing}")
	message(STATUS "meq: not yet present, omitted from meq_core: ${_meq_core_missing_text}")
endif()

if(_meq_core_no_netcdf)
	string(REPLACE ";" ", " _meq_core_no_netcdf_text "${_meq_core_no_netcdf}")
	message(STATUS "meq: no netcdf-cxx4, omitted from meq_core: ${_meq_core_no_netcdf_text}")
endif()

if(MEQ_CORE_SOURCES_PRESENT)
	# meq's translation units are compiled ONCE, into an object library, and
	# linked into two libraries: meq_core, static, for meq, meq-convert and the
	# Python module, and meq_core_tests, shared, for the tests (below).
	# Position independent because the second is a shared object, and so is
	# the Python module, which links the first. -fno-semantic-interposition
	# keeps -fPIC from making every non-inline function an interposable one
	# that GCC may not inline: nothing interposes meq's functions. It leaves
	# variables reached through the GOT, so a test's copy-relocated reference
	# to a meq or MFEM global is still the one copy.
	add_library(meq_core_objects OBJECT ${MEQ_CORE_SOURCES_PRESENT})
	set_target_properties(meq_core_objects PROPERTIES POSITION_INDEPENDENT_CODE ON)
	target_compile_options(meq_core_objects PRIVATE
		$<$<AND:$<COMPILE_LANGUAGE:CXX>,$<CXX_COMPILER_ID:GNU,Clang>>:-fno-semantic-interposition>)
	target_link_libraries(meq_core_objects PUBLIC Boost::headers)

	# PRIVATE: only src/meq/SurfaceFit.cpp includes it and no meq header does,
	# so a consumer of meq_core takes on nothing.
	target_link_libraries(meq_core_objects PRIVATE Eigen3::Eigen)

	# EIGEN_DONT_PARALLELIZE, and it is a decision rather than caution.
	#
	# Eigen parallelises exactly one thing when it is compiled with -fopenmp --
	# the general matrix-matrix product -- and MFEM puts -fopenmp on meq's line,
	# so it would be on by default. Two reasons not to have it:
	#
	#   * it would make meq's numerics depend on OMP_NUM_THREADS. A threaded
	#     GEMM blocks differently at different thread counts, so the summation
	#     order and therefore the last bits of a fit would change with an
	#     environment variable. CLAUDE.md's standing position is that a threaded
	#     timing on a machine is a measurement about the machine; a threaded
	#     ANSWER would be worse.
	#   * meq's own parallelism is OpenMP over independent work -- surfaces,
	#     rays, psi DOFs -- and a GEMM inside one of those regions is a second
	#     team. Eigen would in fact decline to nest (Parallelizer.h bails when
	#     omp_get_num_threads() > 1, which was read rather than assumed), so
	#     this is belt and braces there; the first reason is the operative one.
	#
	# It is a compile definition on meq_core alone rather than a call to
	# Eigen::setNbThreads(), which is process-global state a library has no
	# business setting on its caller's behalf.
	target_compile_definitions(meq_core_objects PRIVATE EIGEN_DONT_PARALLELIZE)

	# UPSTREAM'S COMPENSATED RESIDUAL, [solver] CompensatedResidual. LANDED
	# MEANS THE SYMBOL IS IN THE INSTALL'S HEADER (CLAUDE.md), so it is read
	# there and nowhere else: until it is, the key is refused at run time with
	# that said. The request is ../mfem-hdg-dev/doc/HDG-COMPENSATED-RESIDUAL-FROM-MEQ.md.
	set(_meq_darcy_hyb "${MFEM_DIR}/include/mfem/fem/darcy/darcyhybridization.hpp")
	set(MEQ_MFEM_HAS_COMPENSATED_RESIDUAL OFF)
	if(EXISTS "${_meq_darcy_hyb}")
		file(STRINGS "${_meq_darcy_hyb}" _meq_compensated REGEX "SetCompensatedResidual")
		if(_meq_compensated)
			set(MEQ_MFEM_HAS_COMPENSATED_RESIDUAL ON)
			target_compile_definitions(meq_core_objects PUBLIC MEQ_MFEM_HAS_COMPENSATED_RESIDUAL)
		endif()
	endif()
	message(STATUS "meq: MFEM's compensated residual (SetCompensatedResidual): ${MEQ_MFEM_HAS_COMPENSATED_RESIDUAL}")
	# AND ITS SIBLINGS, read the same way: the element loop compensated
	# (CanCompensateElementLoop()) and B and C assembled exactly, rounded once
	# (SetCompensatedAssembly(), [solver] CompensatedAssembly).
	set(MEQ_MFEM_HAS_COMPENSATED_ELEMENT_LOOP OFF)
	set(MEQ_MFEM_HAS_COMPENSATED_ASSEMBLY OFF)
	if(EXISTS "${_meq_darcy_hyb}")
		file(STRINGS "${_meq_darcy_hyb}" _meq_loop REGEX "CanCompensateElementLoop")
		if(_meq_loop)
			set(MEQ_MFEM_HAS_COMPENSATED_ELEMENT_LOOP ON)
			target_compile_definitions(meq_core_objects PUBLIC MEQ_MFEM_HAS_COMPENSATED_ELEMENT_LOOP)
		endif()
		file(STRINGS "${_meq_darcy_hyb}" _meq_assembly REGEX "SetCompensatedAssembly")
		if(_meq_assembly)
			set(MEQ_MFEM_HAS_COMPENSATED_ASSEMBLY ON)
			target_compile_definitions(meq_core_objects PUBLIC MEQ_MFEM_HAS_COMPENSATED_ASSEMBLY)
		endif()
	endif()
	message(STATUS "meq: MFEM's compensated element loop (CanCompensateElementLoop): ${MEQ_MFEM_HAS_COMPENSATED_ELEMENT_LOOP}")
	message(STATUS "meq: MFEM's compensated assembly (SetCompensatedAssembly): ${MEQ_MFEM_HAS_COMPENSATED_ASSEMBLY}")

	# Both src/ and src/meq/ are on the include path, so a header can be
	# reached either as "Config.hpp" (which is how the existing sources
	# include each other) or as "meq/Config.hpp".
	target_include_directories(meq_core_objects PUBLIC
		"${CMAKE_CURRENT_SOURCE_DIR}/src"
		"${CMAKE_CURRENT_SOURCE_DIR}/src/meq")

	if(MEQ_ENABLE_COVERAGE)
		# PUBLIC so the flags reach the test executables as well. gcov needs
		# both the compile and the link side on every object it reports, and a
		# test binary that links an instrumented library but is not itself
		# instrumented produces no .gcda for its own translation unit.
		target_link_libraries(meq_core_objects PUBLIC meq_coverage)
	endif()

	# OpenMP, ASKED FOR RATHER THAN INHERITED.
	#
	# -fopenmp is already on meq_core's compile line today, but it arrives
	# through MFEM_CXXFLAGS -- so meq's own `#pragma omp` regions, in
	# src/meq/PointLocator.cpp and src/meq/WarmStart.cpp, depend on a flag
	# belonging to a dependency. Rebuild MFEM without OpenMP and those
	# pragmas would become unknown-pragma warnings and every loop would
	# silently serialise, which is slow rather than wrong, but is a change of
	# behaviour nothing would report.
	#
	# PUBLIC, because the regions are compiled from meq's own translation units
	# and the runtime has to be on the link line; and NOT REQUIRED, because the
	# regions are guarded on MFEM_USE_OPENMP && MFEM_THREAD_SAFE and a build
	# without either is a correct serial build. That is the same shape as the
	# MFEM guard below: an unfound package leaves no target, so the link would
	# fail at ld time rather than at configure.
	find_package(OpenMP COMPONENTS CXX)
	if(OpenMP_CXX_FOUND)
		target_link_libraries(meq_core_objects PUBLIC OpenMP::OpenMP_CXX)
	endif()

	# PUBLIC, not PRIVATE: meq's own headers include mfem.hpp and toml.hpp,
	# so anything that includes them needs both on its compile line.
	target_link_libraries(meq_core_objects PUBLIC toml11::toml11)

	# Guarded, because an unfound package leaves no target and CMake passes the
	# name through to the linker verbatim -- the failure is
	# "cannot find -lMFEM::MFEM" from ld, at link time, long after configure
	# said everything was fine.
	#
	# MFEM's HEADERS AND ITS DEPENDENCIES, NOT libmfem ITSELF: which copy of
	# libmfem a consumer gets is decided by meq_core and meq_core_tests below,
	# and a library linked here would reach every test beside the shared one.
	if(MFEM_FOUND)
		target_link_libraries(meq_core_objects PUBLIC MFEM::headers MFEM::dependencies)
	endif()

	# THE SIX FILES IN src/meq A DEVICE COMPILER OWNS, AND WHY THEY ARE A
	# SEPARATE SET AT ALL. mfem::forall does not compile under the host compiler:
	# general/backends.hpp:134 turns the absence of MFEM_USE_CUDA_OR_HIP_LANG
	# into a static_assert reading "The calling function needs to be compiled
	# with CUDA/HIP language!". So a device kernel anywhere in MEQ's ordinary
	# sources is a compile error rather than a slow path, and the whole of the
	# rest of src/meq stays on the host compiler it has always used.
	#
	# THE BACKEND IS READ OUT OF MFEM RATHER THAN NAMED. FindMFEM.cmake sets
	# MFEM_USE_<FEATURE> for every option in config.mk, so the language follows
	# whichever device MFEM was actually built with. cuDSS restricts MEQ to
	# CUDA today and the HIP arm is therefore untested -- it is written this way
	# because it costs nothing over hard-coding CUDA and is the difference
	# between a build that follows MFEM and one that has to be edited when MFEM
	# moves.
	#
	# WITHOUT THIS BLOCK THE BUILD IS STILL CORRECT AND IS HOST ONLY: each of
	# the five compiles to a stub -- PointLocatorDevice.cpp returns false and
	# PointLocator::locate() runs its host loop unconditionally, and the others
	# the same way -- so every caller has a host route and nothing is skipped.
	# That is the configuration CI builds, and it is why the stubs exist rather
	# than the files being excluded from the target.
	# WHICH SOURCES A DEVICE COMPILER OWNS, FOR THE ONE CONSUMER THAT CANNOT
	# READ THEM. clang-tidy takes each file's flags out of the compile database,
	# and nvcc's flags are not clang's: `--expt-extended-lambda`,
	# `-forward-unknown-to-host-compiler` and `--generate-code=...` are all
	# `unknown argument` to it, and `__clang_cuda_runtime_wrapper.h` then fails
	# to find `texture_fetch_functions.h`. Sixteen errors, and a file that does
	# not parse has not been checked -- so the `naming` tests must skip these five
	# rather than report a pass it did not earn. EMPTY unless a device language
	# was actually enabled, so the CI build checks them like anything else.
	set(MEQ_CORE_SOURCES_DEVICE_LANGUAGE "")

	if(MFEM_FOUND AND MFEM_USE_CUDA)
		enable_language(CUDA)
		# THE DEVICE SOURCES FOLLOW THE HOST'S STANDARD. Left alone, nvcc takes 17
		# from MFEM's cxx_std_17 feature. nvcc 13.4 accepts -std=c++23, but CMake
		# 4.2's Compiler/NVIDIA.cmake stops at 20 and refuses CUDA_STANDARD 23
		# ("does not support this"), so the flag is supplied here, after
		# enable_language() and so not seen by its ABI probe.
		if(NOT DEFINED CMAKE_CUDA${CMAKE_CXX_STANDARD}_STANDARD_COMPILE_OPTION)
			set(CMAKE_CUDA${CMAKE_CXX_STANDARD}_STANDARD_COMPILE_OPTION "-std=c++${CMAKE_CXX_STANDARD}")
			set(CMAKE_CUDA${CMAKE_CXX_STANDARD}_EXTENSION_COMPILE_OPTION "-std=c++${CMAKE_CXX_STANDARD}")
			list(APPEND CMAKE_CUDA_COMPILE_FEATURES cuda_std_${CMAKE_CXX_STANDARD})
			set(CMAKE_CUDA${CMAKE_CXX_STANDARD}_COMPILE_FEATURES cuda_std_${CMAKE_CXX_STANDARD})
			set(CMAKE_CUDA_STANDARD_LATEST ${CMAKE_CXX_STANDARD})
		endif()
		set_target_properties(meq_core_objects PROPERTIES
			CUDA_STANDARD ${CMAKE_CXX_STANDARD}
			CUDA_STANDARD_REQUIRED ON
			CUDA_EXTENSIONS OFF)

		# THE ARCHITECTURE IS READ OUT OF MFEM AND NOT GUESSED. CLAUDE.md
		# records MFEM's own cache defaulting to sm_60 on a card that is
		# compute 7.5, with nothing warning about it -- so MEQ picking its own
		# default would be a second copy of the same silent mistake. config.mk
		# carries the flag MFEM was actually compiled with, as
		# `-gencode arch=compute_75,code=sm_75`, and FindMFEM.cmake already
		# exposes that file's path. `native` is the fallback, which is right on
		# a machine that has the card and fails loudly on one that does not.
		set(_meq_cuda_arch "")
		if(MFEM_CONFIG_MK AND EXISTS "${MFEM_CONFIG_MK}")
			file(READ "${MFEM_CONFIG_MK}" _meq_mfem_cfg)
			string(REGEX MATCH "code=sm_([0-9]+)" _meq_arch_match "${_meq_mfem_cfg}")
			if(CMAKE_MATCH_1)
				set(_meq_cuda_arch "${CMAKE_MATCH_1}")
			endif()
			unset(_meq_mfem_cfg)
		endif()
		if(NOT _meq_cuda_arch)
			set(_meq_cuda_arch "native")
		endif()

		# THE TWO FLAGS MFEM'S OWN BUILD USES, AND mfem::forall DOES NOT
		# COMPILE WITHOUT THEM. A MFEM_HOST_DEVICE lambda is an nvcc extension:
		# without --expt-extended-lambda the error is "__host__ or __device__
		# annotation on lambda requires --extended-lambda nvcc flag", which
		# names a flag rather than the header that needs it. They are set on
		# the one file rather than the target so that nothing else in meq_core
		# inherits nvcc's opinions. config.mk shows MFEM compiling itself with
		# exactly these.
		set_source_files_properties(
			src/meq/PointLocatorDevice.cpp
			src/meq/SourceViewDevice.cpp
			PROPERTIES
				LANGUAGE CUDA
				COMPILE_OPTIONS "--expt-extended-lambda;--expt-relaxed-constexpr")
		# DeviceRowsDevice.cpp TAKES ONE MORE FLAG, AND IT IS LOAD BEARING.
		# -fmad=false stops nvcc contracting `total += a*b` into an FMA. The
		# contraction is not an error -- it rounds ONCE where a separate
		# multiply and add round twice, so it is the more accurate of the two --
		# but meq::DeviceRows exists to reproduce meq::CompressedRows::dot()
		# BIT FOR BIT, and MEQ's host build carries no -march, so baseline
		# x86-64 has no FMA and the host rounds twice. Measured: with the
		# contraction left on, the card gives 3037906131.2962995 where the host
		# gives ...2999, and DeviceRowsTests fails 5 of its rows under
		# MEQ_TEST_DEVICE=cuda while passing on the debug backend -- which is
		# host arithmetic and therefore cannot see this at all.
		#
		# It is the right trade HERE and would not be everywhere: this kernel
		# exists to avoid a 698 KB transfer, not to be fast, so an FMA it
		# cannot use costs nothing measurable and buys the digit-for-digit
		# comparison DEVICE-PLAN.md section 4 rests on. The other two device
		# files keep the default deliberately; neither claims bit-identity.
		set_source_files_properties(
			src/meq/DeviceNPCDevice.cpp
			PROPERTIES
				LANGUAGE CUDA
				COMPILE_OPTIONS "--expt-extended-lambda;--expt-relaxed-constexpr")
		set_source_files_properties(
			src/meq/CutRouteDevice.cpp
			src/meq/DeviceRowsDevice.cpp
			src/meq/ResidentIterateDevice.cpp
			src/meq/ContinuousFieldDevice.cpp
			src/meq/SafetyFactorShapeDevice.cpp
			PROPERTIES
				LANGUAGE CUDA
				COMPILE_OPTIONS "--expt-extended-lambda;--expt-relaxed-constexpr;-fmad=false")
		# CutRouteDevice.cpp takes it because K1 and K3 are meq::CutRule's own
		# arithmetic, held to the host's certificate and points to the bit
		# (CutRouteTests), and K4's sums are ordered for DeviceRows' contract.
		# ContinuousFieldDevice.cpp takes it too: its one kernel is the host
		# route's loop over meq::LinearBlocks, operation for operation, and its
		# acceptance under `debug` is equality to the bit (M-385). So does
		# SafetyFactorShapeDevice.cpp, whose one kernel is shapeEntry(), the
		# host loop's own function (M-411).
		# ResidentIterateDevice.cpp shares that flag for that reason: its five
		# plasma loops, its gather and its ordered dot reproduce host loops
		# operation for operation, against host-computed radii and weights, so
		# the device route can be compared with the host digit for digit once
		# the iterate is resident -- and a contraction would cost exactly that.
		# DeviceQuadratureDevice.cpp keeps the DEFAULT contraction, which is the
		# other side of the trade M-190 records. It is an element-loop
		# quadrature, not a reduction whose job is to reproduce a host sum: the
		# arithmetic IS the work, an FMA is the more accurate of the two
		# roundings, and its acceptance is agreement to round-off against the
		# host loop rather than equality to the bit. DEVICE-PLAN.md section 3.4a
		# says to settle that per kernel before writing it, and this is the
		# first kernel it was settled the other way for.
		set_source_files_properties(
			src/meq/DeviceQuadratureDevice.cpp
			PROPERTIES
				LANGUAGE CUDA
				COMPILE_OPTIONS "--expt-extended-lambda;--expt-relaxed-constexpr")
		# AxisSearchDevice.cpp ALSO KEEPS THE DEFAULT CONTRACTION, and the
		# reason is the same one DeviceQuadratureDevice.cpp gives rather than
		# the one DeviceRowsDevice.cpp gives. It roots a polynomial by Newton:
		# the arithmetic is the work, there is no host summation order to
		# reproduce, and its acceptance is that --device cuda reaches the same
		# equilibrium as --device cpu -- which a last-bit difference in a
		# Jacobian entry cannot threaten, since the Newton converges to the
		# root of the same polynomial either way. M-220's envelope argument is
		# the formal version: what this feeds is a STATIONARY point, whose
		# value costs nothing and whose position costs half the digits.
		set_source_files_properties(
			src/meq/AxisSearchDevice.cpp
			PROPERTIES
				LANGUAGE CUDA
				COMPILE_OPTIONS "--expt-extended-lambda;--expt-relaxed-constexpr")
		list(APPEND MEQ_CORE_SOURCES_DEVICE_LANGUAGE
			src/meq/AxisSearchDevice.cpp
			src/meq/ContinuousFieldDevice.cpp
			src/meq/CutRouteDevice.cpp
			src/meq/DeviceNPCDevice.cpp
			src/meq/DeviceQuadratureDevice.cpp
			src/meq/DeviceRowsDevice.cpp
			src/meq/PointLocatorDevice.cpp
			src/meq/ResidentIterateDevice.cpp
			src/meq/SafetyFactorShapeDevice.cpp
			src/meq/SourceViewDevice.cpp)
		set_target_properties(meq_core_objects PROPERTIES
			CUDA_SEPARABLE_COMPILATION ON
			CUDA_ARCHITECTURES "${_meq_cuda_arch}")
		# MFEM's link line names -lcusparse and -lcublas without their
		# directory, which a link that CMake hands to the CUDA toolchain gets
		# implicitly. A test is a host-only link against meq_core_tests and
		# would not find them.
		find_package(CUDAToolkit REQUIRED)
		target_link_directories(meq_core_objects PUBLIC "${CUDAToolkit_LIBRARY_DIR}")
		list(LENGTH MEQ_CORE_SOURCES_DEVICE_LANGUAGE _meq_device_file_count)
		message(STATUS
			"meq: ${_meq_device_file_count} sources compile as CUDA, arch ${_meq_cuda_arch}")
	elseif(MFEM_FOUND AND MFEM_USE_HIP)
		enable_language(HIP)
		# THE SAME TEN, AND THE LIST IS SHARED WITH THE CUDA ARM RATHER THAN
		# RESTATED. This arm carried two of them for as long as there were two,
		# and a device file added to the CUDA branch did not reach it -- which
		# is not a slow path but a COMPILE ERROR, mfem::forall's static_assert
		# firing under the host compiler, and only on a machine nobody here
		# has. A second copy of a list is a second thing to keep in step by
		# hand, which is the defect meq::limiterPolygonMaximum() and
		# meq::extensionFdStep() both are.
		set(MEQ_CORE_SOURCES_DEVICE_LANGUAGE
			src/meq/AxisSearchDevice.cpp
			src/meq/ContinuousFieldDevice.cpp
			src/meq/CutRouteDevice.cpp
			src/meq/DeviceNPCDevice.cpp
			src/meq/DeviceQuadratureDevice.cpp
			src/meq/DeviceRowsDevice.cpp
			src/meq/PointLocatorDevice.cpp
			src/meq/ResidentIterateDevice.cpp
			src/meq/SafetyFactorShapeDevice.cpp
			src/meq/SourceViewDevice.cpp)
		set_source_files_properties(
			${MEQ_CORE_SOURCES_DEVICE_LANGUAGE}
			PROPERTIES LANGUAGE HIP)
		# -ffp-contract=off is hipcc's spelling of the CUDA arm's -fmad=false,
		# and it is on DeviceRowsDevice.cpp for the same reason: meq::DeviceRows
		# exists to reproduce meq::CompressedRows::dot() BIT FOR BIT against a
		# host build with no -march and therefore no FMA. UNTESTED, as the whole
		# arm is -- cuDSS restricts MEQ to CUDA today -- so it is written to
		# follow the CUDA arm's decisions rather than to be discovered later.
		set_source_files_properties(
			src/meq/CutRouteDevice.cpp
			src/meq/DeviceRowsDevice.cpp
			src/meq/ResidentIterateDevice.cpp
			src/meq/ContinuousFieldDevice.cpp
			src/meq/SafetyFactorShapeDevice.cpp
			PROPERTIES
				LANGUAGE HIP
				COMPILE_OPTIONS "-ffp-contract=off")
		list(LENGTH MEQ_CORE_SOURCES_DEVICE_LANGUAGE _meq_device_file_count)
		message(STATUS
			"meq: ${_meq_device_file_count} sources compile as HIP")
	endif()

	# PRIVATE, unlike MFEM: netcdf appears only inside Output.cpp and
	# ConductorStore.cpp and in no header -- ConductorStore.hpp deliberately
	# takes plain vectors -- so nothing that includes meq's headers needs it
	# on its line.
	if(NETCDFCXX_FOUND)
		target_link_libraries(meq_core_objects PRIVATE PkgConfig::NETCDFCXX)
		target_compile_definitions(meq_core_objects PUBLIC MEQ_USE_NETCDF)
	endif()

	# Guarded by compiler id rather than assumed: these are the GCC/Clang
	# spellings, and nothing here is worth breaking a configure over on a
	# compiler that spells them differently.
	target_compile_options(meq_core_objects PRIVATE
		$<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall;-Wextra>)
else()
	message(WARNING
		"meq: none of the meq_core sources exist yet, so the library target "
		"was not created. Nothing depending on it will be built.")
endif()

# ---------------------------------------------------------------------------
# meq_core and meq_core_tests: one set of objects, two libraries
# ---------------------------------------------------------------------------
#
# meq_core is STATIC, with libmfem behind it, for meq, meq-convert and the
# Python module, which ship self-contained (python/CMakeLists.txt hides both
# inside the module). Nothing about what is installed depends on the rest of
# this section.
#
# meq_core_tests is SHARED and is what every test executable links: meq's
# objects and ALL of libmfem, linked once, whole. A test linking meq_core
# instead carries the part of MFEM it touches -- about 70 MB per executable,
# on a CUDA build 27 MB of host code and 33 MB of fatbins -- and there are about
# ninety of them, which is a 7 GB build tree where sharing it is under 1 GB.
#
# THE TRAP IS A SECOND COPY OF MFEM. A test that links libmfem.a as well as
# this library, directly or through anything that carries MFEM::MFEM, has two
# of MFEM's globals -- mfem::Device, the memory manager, mfem::out -- in one
# process, and which one a call reaches depends on where it was linked from:
# a silent ODR violation, not a link error. So this library exports MFEM and
# passes on only MFEM::headers and MFEM::dependencies, and the SharedTestCore
# ctest asserts that no test executable defines an MFEM or meq function the
# library also defines.
#
# A static libmfem goes into a shared object only if it, and every static
# archive it names, was compiled position independent (CLAUDE_MFEM.md). One
# that was not is detected here, and the tests then link meq_core as they
# would without this library.
option(MEQ_SHARED_TEST_CORE
	"Link the tests against one shared library carrying meq_core and MFEM" ON)
set(MEQ_TEST_CORE meq_core)
set(MEQ_TEST_CORE_CARRIES_MFEM OFF)

if(TARGET meq_core_objects)
	add_library(meq_core STATIC)
	target_link_libraries(meq_core PUBLIC meq_core_objects)
	if(MFEM_FOUND)
		target_link_libraries(meq_core PUBLIC MFEM::MFEM)
	endif()
	if(MFEM_FOUND AND MFEM_USE_CUDA)
		# Its objects arrive from meq_core_objects, so CMake does not see the
		# relocatable device code in it unless told: a consumer -- meq, the
		# Python module -- then skips the device link and fails on
		# __cudaRegisterLinkedBinary_*.
		set_target_properties(meq_core PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
	endif()

	set(_meq_test_core_mfem "")
	if(NOT MEQ_SHARED_TEST_CORE)
		set(_meq_test_core_mfem "off")
	elseif(NOT MFEM_FOUND)
		set(_meq_test_core_mfem "none")
	elseif(MFEM_LIBRARY MATCHES "\\.so(\\.[0-9.]+)?$")
		set(_meq_test_core_mfem "shared")
	else()
		# EVERY STATIC ARCHIVE ON MFEM'S LINK LINE, WHOLE, INTO A SHARED OBJECT,
		# undefined symbols allowed: what fails is exactly a relocation a
		# shared object cannot carry, which is the linker's own verdict on
		# -fPIE code. libmfem.a whole pulls in every third-party archive it
		# names -- gslib's libgs.a, for FindPointsGSLIB -- so each is asked
		# too. A few seconds, once: the verdict is cached against every
		# archive's path and timestamp, so a rebuilt one is asked again.
		set(_meq_archives "")
		set(_meq_mfem_key "")
		foreach(_item IN LISTS MFEM_LIBRARIES)
			if(_item MATCHES "\\.a$" AND EXISTS "${_item}")
				list(APPEND _meq_archives "${_item}")
				file(TIMESTAMP "${_item}" _meq_stamp "%s" UTC)
				string(APPEND _meq_mfem_key "${_item}@${_meq_stamp};")
			endif()
		endforeach()
		list(REMOVE_DUPLICATES _meq_archives)
		if(NOT MEQ_MFEM_PIC_KEY STREQUAL _meq_mfem_key)
			set(_meq_probe "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/meq-mfem-pic-probe")
			file(MAKE_DIRECTORY "${_meq_probe}")
			set(MEQ_MFEM_NOT_PIC "")
			foreach(_archive IN LISTS _meq_archives)
				execute_process(COMMAND "${CMAKE_CXX_COMPILER}" -shared -o probe.so
						-Wl,--whole-archive "${_archive}" -Wl,--no-whole-archive
					WORKING_DIRECTORY "${_meq_probe}" RESULT_VARIABLE _meq_rc
					OUTPUT_QUIET ERROR_QUIET)
				if(NOT _meq_rc EQUAL 0)
					list(APPEND MEQ_MFEM_NOT_PIC "${_archive}")
				endif()
			endforeach()
			file(REMOVE_RECURSE "${_meq_probe}")
			if(MEQ_MFEM_NOT_PIC)
				set(MEQ_MFEM_PIC OFF)
			else()
				set(MEQ_MFEM_PIC ON)
			endif()
			set(MEQ_MFEM_PIC ${MEQ_MFEM_PIC} CACHE INTERNAL
				"MFEM's static archives link into a shared object")
			set(MEQ_MFEM_NOT_PIC "${MEQ_MFEM_NOT_PIC}" CACHE INTERNAL
				"MFEM's static archives that do not")
			set(MEQ_MFEM_PIC_KEY "${_meq_mfem_key}" CACHE INTERNAL
				"The archives MEQ_MFEM_PIC describes")
			unset(_meq_probe)
			unset(_meq_rc)
		endif()
		unset(_meq_archives)
		unset(_meq_stamp)
		unset(_meq_mfem_key)
		if(MEQ_MFEM_PIC)
			set(_meq_test_core_mfem "whole")
		else()
			set(_meq_test_core_mfem "not-pic")
		endif()
	endif()

	if(_meq_test_core_mfem MATCHES "^(none|shared|whole)$")
		add_library(meq_core_tests SHARED)
		target_link_libraries(meq_core_tests PUBLIC meq_core_objects)
		if(_meq_test_core_mfem STREQUAL "shared")
			target_link_libraries(meq_core_tests PUBLIC MFEM::MFEM)
		elseif(_meq_test_core_mfem STREQUAL "whole")
			# PRIVATE, and that is the point: a shared library's private
			# dependencies stop at it, so the archive reaches no test.
			target_link_libraries(meq_core_tests PRIVATE
				"$<LINK_LIBRARY:WHOLE_ARCHIVE,MFEM::MFEM>")
			set(MEQ_TEST_CORE_CARRIES_MFEM ON)
		endif()
		# Every symbol resolved when the library is linked, rather than in
		# whichever test happens to call it first.
		#
		# -Bsymbolic-functions binds the library's calls to its own functions
		# at link time, as the static link of each test did, rather than
		# through the PLT: MFEM is compiled -fPIC with semantic interposition,
		# so without it every call MFEM makes to itself is an indirect jump.
		# Functions only: variables still go through the GOT, so a test's
		# copy-relocated reference to an MFEM or meq global stays the one copy.
		target_link_options(meq_core_tests PRIVATE
			"LINKER:--no-undefined" "LINKER:-Bsymbolic-functions")
		if(MFEM_FOUND AND MFEM_USE_CUDA)
			# meq's device sources are relocatable device code, so the device
			# link happens here, once; the tests have no device code of their
			# own. libmfem's kernels are whole-program and need none.
			set_target_properties(meq_core_tests PROPERTIES
				CUDA_SEPARABLE_COMPILATION ON
				CUDA_RESOLVE_DEVICE_SYMBOLS ON
				CUDA_ARCHITECTURES "${_meq_cuda_arch}")
		endif()
		set(MEQ_TEST_CORE meq_core_tests)
		if(_meq_test_core_mfem STREQUAL "whole")
			message(STATUS "meq: the tests link meq_core_tests, a shared library carrying meq_core and all of MFEM")
		else()
			message(STATUS "meq: the tests link meq_core_tests, a shared library carrying meq_core")
		endif()
	elseif(_meq_test_core_mfem STREQUAL "not-pic")
		string(REPLACE ";" ", " _meq_not_pic "${MEQ_MFEM_NOT_PIC}")
		message(STATUS "meq: not position independent: ${_meq_not_pic}. So the "
			"tests link meq_core and each carries its own MFEM; rebuild these "
			"with -fPIC (MFEM: CMAKE_POSITION_INDEPENDENT_CODE=ON) for one "
			"shared copy (CLAUDE_MFEM.md)")
		unset(_meq_not_pic)
	endif()
	unset(_meq_test_core_mfem)
endif()

# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------

if(MEQ_BUILD_APP)
	if(NOT TARGET meq_core)
		message(FATAL_ERROR "MEQ_BUILD_APP is ON but meq_core has no sources to build from.")
	endif()

	add_executable(meq apps/meq.cpp)
	target_link_libraries(meq PRIVATE meq_core)

	# meq-convert: the GLVis and ParaView files of a run, from its .nc. A
	# separate program because the .nc is MEQ's one default output and these
	# formats are views of it, made after the run by the same library calls.
	add_executable(meq-convert apps/meq-convert.cpp)
	target_link_libraries(meq-convert PRIVATE meq_core)

	# The commit, so a run can be traced back to the tree that produced it. Not
	# fatal when git is absent or this is an unpacked tarball -- the version
	# falls back to the project version alone.
	#
	# READ AT BUILD TIME, NOT AT CONFIGURE TIME, AND cmake/GitCommit.cmake SAYS
	# WHY AT LENGTH: an execute_process() here runs once per configure, so a
	# long-lived build directory stamps every binary -- and every .nc those
	# binaries write -- with whatever HEAD was the day it was created. This
	# generates the header once at configure so a first build has one, and
	# refreshes it before every link.
	set(MEQ_GIT_COMMIT "unknown")
	configure_file(
		"${CMAKE_CURRENT_SOURCE_DIR}/cmake/Version.hpp.in"
		"${CMAKE_CURRENT_BINARY_DIR}/meq_version.hpp"
		@ONLY)
	add_custom_target(meq_version_header
		COMMAND "${CMAKE_COMMAND}"
			"-DMEQ_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
			"-DMEQ_BINARY_DIR=${CMAKE_CURRENT_BINARY_DIR}"
			"-DMEQ_PROJECT_VERSION=${PROJECT_VERSION}"
			-P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/GitCommit.cmake"
		BYPRODUCTS "${CMAKE_CURRENT_BINARY_DIR}/meq_version.hpp"
		COMMENT "Recording the commit meq is being built from"
		VERBATIM)
	add_dependencies(meq meq_version_header)
	target_include_directories(meq PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

	# meq-run: the mesh generator and the solver, from one file.
	#
	# GENERATED INTO THE BUILD DIRECTORY BESIDE THE BINARY IT RUNS, with both
	# paths baked in, so it searches for nothing: not for meq -- which an older
	# build earlier on PATH would answer -- and not for tools/mesh, which is in
	# the source tree and not in this one. That is also why it is not a script
	# you can run from apps/: it is a build product, exactly as meq is.
	#
	# Two steps because $<TARGET_FILE:meq> is a generator expression and
	# configure_file cannot expand one; file(GENERATE) can, and it is also what
	# sets the execute bit.
	set(MEQ_RUN_BINARY "$<TARGET_FILE:meq>")
	set(MEQ_RUN_TOOLS "${CMAKE_CURRENT_SOURCE_DIR}/tools")
	configure_file(
		"${CMAKE_CURRENT_SOURCE_DIR}/apps/meq-run.in"
		"${CMAKE_CURRENT_BINARY_DIR}/meq-run.configured"
		@ONLY)
	file(GENERATE
		OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/meq-run"
		INPUT "${CMAKE_CURRENT_BINARY_DIR}/meq-run.configured"
		FILE_PERMISSIONS
			OWNER_READ OWNER_WRITE OWNER_EXECUTE
			GROUP_READ GROUP_EXECUTE
			WORLD_READ WORLD_EXECUTE)

	# The install: bin/meq, bin/meq-convert, bin/meq-run, and the generators meq-run names under
	# share/meq/tools, so the installed pair works with the build tree gone. The
	# installed meq-run is configured a second time with paths relative to
	# itself rather than into this build tree.
	include(GNUInstallDirs)
	install(TARGETS meq meq-convert RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
	set(MEQ_RUN_BINARY "meq")
	file(RELATIVE_PATH MEQ_RUN_TOOLS
		"${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR}"
		"${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_DATADIR}/meq/tools")
	configure_file(
		"${CMAKE_CURRENT_SOURCE_DIR}/apps/meq-run.in"
		"${CMAKE_CURRENT_BINARY_DIR}/install/meq-run"
		@ONLY)
	install(PROGRAMS "${CMAKE_CURRENT_BINARY_DIR}/install/meq-run"
		DESTINATION "${CMAKE_INSTALL_BINDIR}")
	install(PROGRAMS "${CMAKE_CURRENT_SOURCE_DIR}/tools/mesh/halfdisc.py"
		DESTINATION "${CMAKE_INSTALL_DATADIR}/meq/tools/mesh")

	if(MEQ_PYTHON)
		if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/extern/pybind11/CMakeLists.txt")
			add_subdirectory(python)
		else()
			message(STATUS
				"meq: extern/pybind11 is empty, so the Python module is not built; "
				"git submodule update --init populates it")
		endif()
	endif()
endif()

# ---------------------------------------------------------------------------
# libmeq.so: MEQ as one shared object that exports meq:: and nothing else
# ---------------------------------------------------------------------------
#
# OFF by default. The route MANTA-PLUGIN-ABI-PLAN.md recommends for a C++
# plugin: MaNTA's adapter (compiled with `pkg-config --cflags manta`) links this,
# and every Eigen, toml11, Boost and MFEM instantiation MEQ makes stays bound
# inside it -- cmake/meq-exports.map makes them local -- so MaNTA's exported
# copies (it links -rdynamic) cannot interpose them and the adapter's
# differently-flagged copies cannot merge with them. MEQ's own flags, standard
# and answers are then the default build's, and only the adapter needs
# MaNTA's. Needs MFEM built position independent (CLAUDE_MFEM.md), as the
# Python module does.
option(MEQ_SHARED_LIBRARY "Build libmeq.so, exporting only meq:: symbols" OFF)
if(MEQ_SHARED_LIBRARY)
	if(NOT TARGET meq_core)
		message(FATAL_ERROR "MEQ_SHARED_LIBRARY is ON but meq_core has no sources")
	endif()
	if(CMAKE_VERSION VERSION_LESS 3.24)
		message(FATAL_ERROR "MEQ_SHARED_LIBRARY needs CMake 3.24 (WHOLE_ARCHIVE)")
	endif()
	set_target_properties(meq_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
	file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/meq_shared.cpp"
		"// libmeq.so is meq_core, whole; see CMakeLists.txt, MEQ_SHARED_LIBRARY.\n")
	add_library(meq_shared SHARED "${CMAKE_CURRENT_BINARY_DIR}/meq_shared.cpp")
	target_link_libraries(meq_shared PRIVATE "$<LINK_LIBRARY:WHOLE_ARCHIVE,meq_core>")
	target_link_options(meq_shared PRIVATE
		"LINKER:--version-script=${CMAKE_CURRENT_SOURCE_DIR}/cmake/meq-exports.map"
		"LINKER:--no-undefined")
	set_target_properties(meq_shared PROPERTIES
		OUTPUT_NAME meq
		LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/cmake/meq-exports.map")
	if(MFEM_USE_CUDA)
		set_target_properties(meq_shared PROPERTIES CUDA_RESOLVE_DEVICE_SYMBOLS ON)
	endif()
	message(STATUS "meq: libmeq.so (MEQ_SHARED_LIBRARY), exporting meq:: only")
endif()

if(MEQ_BUILD_TESTS)
	enable_testing()
	add_subdirectory(tests)
endif()

# ---------------------------------------------------------------------------
# Documentation
# ---------------------------------------------------------------------------
#
# Sphinx, built with -W to match .readthedocs.yaml's fail_on_warning, so a
# local build that is green is one that will publish.
#
# The dependencies get an environment of their own rather than being installed
# anywhere shared: docs/requirements.txt holds Sphinx below 8 for
# sphinx-material, unmaintained since 2023, and there is no reason to hold
# anything else to a docs constraint. Read the Docs installs the same
# requirements file, so the pins live in one place.
#
# Not part of ALL, and it needs no MFEM -- these pages document the library
# rather than being generated from it.
set(MEQ_DOCS_VENV "${PROJECT_SOURCE_DIR}/.venv-docs" CACHE PATH
    "Virtualenv holding Sphinx and its theme")
set(MEQ_DOCS_HTML "${PROJECT_BINARY_DIR}/docs/html" CACHE PATH
    "Where the `docs` target writes the rendered HTML")
set(MEQ_VENV_PYTHON "python3" CACHE STRING
    "Interpreter used to create the documentation virtualenv")

add_custom_target(docs
	COMMAND ${CMAKE_COMMAND}
	        -DDOCS_VENV=${MEQ_DOCS_VENV}
	        -DDOCS_HTML=${MEQ_DOCS_HTML}
	        -DVENV_PYTHON=${MEQ_VENV_PYTHON}
	        -DSOURCE_DIR=${PROJECT_SOURCE_DIR}
	        -P "${PROJECT_SOURCE_DIR}/cmake/MeqDocs.cmake"
	USES_TERMINAL
	COMMENT "Building the Sphinx documentation"
	VERBATIM)

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------

message(STATUS "meq ${PROJECT_VERSION}: ${CMAKE_BUILD_TYPE} build with ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
message(STATUS "  MFEM      ${MFEM_VERSION} at ${MFEM_DIR}")
if(MFEM_FEATURES)
	string(REPLACE ";" " " _meq_mfem_features "${MFEM_FEATURES}")
	string(REPLACE "MFEM_USE_" "" _meq_mfem_features "${_meq_mfem_features}")
	message(STATUS "            options: ${_meq_mfem_features}")
endif()
message(STATUS "  toml11    ${TOML11_INCLUDE_DIR}")
message(STATUS "  app       ${MEQ_BUILD_APP} (MEQ_BUILD_APP)")
message(STATUS "  tests     ${MEQ_BUILD_TESTS} (MEQ_BUILD_TESTS)")
