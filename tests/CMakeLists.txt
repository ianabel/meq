# Unit tests for meq_core.
#
# One executable per test file, each its own Boost.Test module, each registered
# with ctest. Keeping them separate means a test that crashes the process --
# which, in a library that calls into MFEM, is a realistic failure mode -- takes
# down only its own suite and is named precisely by ctest.
#
# EVERY TEST LINKS ${MEQ_TEST_CORE} AND NOTHING ELSE OF MEQ'S OR MFEM'S: the
# shared meq_core_tests, which carries meq's objects and all of MFEM once, or
# meq_core where MFEM cannot go into a shared object (CMakeLists.txt). Never
# meq_core or MFEM::MFEM beside meq_core_tests -- that is a second copy of
# MFEM's globals in the process, and SharedTestCore below is the check.

# CONFIG mode: FindBoost was removed in CMake 4, so this relies on the
# BoostConfig.cmake that Boost itself installs (1.90 here). The imported target
# defines BOOST_UNIT_TEST_FRAMEWORK_DYN_LINK when it resolves to the shared
# library, which is what makes Boost.Test emit its own main(); without it the
# link fails with an undefined reference to main.
find_package(Boost CONFIG REQUIRED COMPONENTS unit_test_framework)

# EVERY TEST RUNS IN THIS BUILD TREE AND WRITES NOTHING INTO THE SOURCE TREE.
# Each runs in output/<test>/ of this directory's binary dir (set at the end
# of this file), so whatever a test writes -- a driver run's .nc, a variant
# TOML, a generated mesh -- lands there and goes when the build tree does. What a test
# READS from the source tree it names through MEQ_SOURCE_DIR, through
# tests/SourceTree.hpp, and never by a path relative to the working directory.
# MEQ_RUNS_DIR is where tools/ write an independent code's answer that a test
# compares against (geq's, through tools/geq-benchmark); a test that needs one
# says which command writes it when it is absent.
add_compile_definitions(
	MEQ_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
	MEQ_RUNS_DIR="${MEQ_RUNS_DIR}")

# Each entry is the base name of a file in unit/, and by convention tests the
# unit of the same name: ConfigTests.cpp tests src/meq/Config.cpp.
set(MEQ_UNIT_TESTS
	BandTableTests
	BoundaryShapeTests
	ClosureTableTests
	CoilsTests
	ConductorFieldTests
	ConductorStoreTests
	ConfigTests
	ContentSourceTests
	CutRouteTests
	CutRuleTests
	ExteriorDtNTests
	FaceQuadratureTableTests
	FluxFamilyTests
	InverseBandTests
	InverseBandFamilyTests
	InverseBandFieldTests
	LabelExtensionTests
	MaterialsTests
	MeshSizingTests
	NewtonTailTests
	OutputTests
	AxisSearchTests
	DeviceBasisTests
	DeviceConductorsTests
	DeviceQuadratureTests
	DeviceRowsTests
	DistributionMomentsTests
	DistributionPressureTests
	PassedDensityTests
	HeldInputTests
	DualTests
	PlasmaComponentTests
	PointLocatorTests
	PressureIntegratorTests
	PressureSourceTests
	ProfilesTests
	RegularisedLeastSquaresTests
	ResidentIterateTests
	RotatingSourceTests
	SafetyFactorTests
	SourceTests
	SourceFactoryTests
	SourceViewTests
	ThroatPolygonTests
	TransportCellsTests
	TriangleBasisTests
	WarmStartTests
	ZernikeTests)

foreach(_test IN LISTS MEQ_UNIT_TESTS)
	set(_test_source "${CMAKE_CURRENT_SOURCE_DIR}/unit/${_test}.cpp")

	# The test files are being written alongside the units they cover, so
	# both halves have to be there before there is anything to build: a test
	# whose unit is missing from meq_core would configure happily and then
	# fail at link with undefined references.
	string(REGEX REPLACE "Tests$" "" _unit "${_test}")
	list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/${_unit}.cpp" _unit_index)

	if(NOT EXISTS "${_test_source}")
		message(STATUS "meq: no ${_test}.cpp yet, test not registered")
	elseif(NOT TARGET meq_core OR _unit_index EQUAL -1)
		message(STATUS "meq: ${_test}.cpp exists but src/meq/${_unit}.cpp does not, test not registered")
	else()
		add_executable(${_test} "unit/${_test}.cpp")
		target_link_libraries(${_test} PRIVATE
			${MEQ_TEST_CORE}
			Boost::unit_test_framework)

		# So that a unit test can reach the closed-form solutions in
		# analytic/. SourceFactoryTests uses one to check that the library's
		# copy of the Example 5 source has not drifted from the fixture's.
		target_include_directories(${_test} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")

		add_test(NAME ${_test} COMMAND ${_test})

		# MKL_THREADING_LAYER=GNU USED TO BE SET HERE AND IS DELIBERATELY
		# NOT ANY MORE. It guarded a real trap: libblas.so.3 on the
		# development machine was an alternatives symlink to libmkl_rt.so,
		# the MKL dispatcher, whose default threading layer silently
		# returned wrong BLAS-3 results to UMFPACK. meq no longer loads
		# that dispatcher -- it builds against its own SuiteSparse, which
		# links oneAPI's threading layer directly -- so the variable became
		# inert, measured as bit-identical output across three
		# value-asserting suites with it set and unset.
		#
		# It is dropped rather than kept as a cheap guard because MOST
		# MACHINES WILL NOT HAVE MKL AT ALL, and a variable naming a
		# library that is not there is a false instruction to whoever reads
		# it next. Choosing a threading layer belongs in CMake, which can
		# look at what the build actually links, and that is where it goes
		# when meq runs on more than one machine.
		#
		# MKL_NUM_THREADS=1 STAYS, and for a completely different reason:
		# not correctness but a factor of 140. It is a no-op wherever MKL
		# is absent, so it costs a non-MKL machine nothing. UMFPACK
		# calls BLAS on the small dense frontal matrices of a sparse LU,
		# thousands of times, and each threaded call costs a fork, a join
		# and a barrier that dwarf the arithmetic. Measured on this
		# machine, one process, nothing else running:
		#
		#     SolovievConvergence   MKL=1    1.24 s
		#     SolovievConvergence   MKL=16 177.83 s   at 273% CPU
		#
		# 273% of sixteen cores is the shape of the answer -- the threads
		# are spinning on barriers, not working. Tests that never reach
		# UMFPACK are untouched (SamplerConvergence: 0.64 s against
		# 0.63 s), which is what identifies the cause.
		#
		# This did not use to bite, and the reason is worth knowing: the
		# link line used to carry libmkl_sequential behind SuiteSparse,
		# so MKL resolved to the sequential layer whatever it was asked
		# for. Pointing MFEM's PARDISO at oneAPI's threaded layer removed
		# it and revealed the real behaviour. The suite was never
		# deliberately sequential; it was accidentally so.
		#
		# The culprit there is MFEM's element-local dense LU rather than
		# UMFPACK, which degrades by only about 40% across the whole
		# thread range. See CLAUDE.md under Traps.
		#
		# It is set per test rather than expected of whoever runs ctest,
		# because a benchmark or a suite that takes two hours instead of
		# one minute is not a failure anybody reads as a threading
		# problem.
		set_tests_properties(${_test} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1")
	endif()
endforeach()

# InverseBandFamilyTests' disabled study printEdgeDerivativeConvergence takes
# the band's threaded LAPACK LU (meq::lapackDenseSolver()) where meq_core has
# it: src/meq/InverseBandField.cpp needs MFEM, so CI's MFEM-free half builds the
# test without it and the study runs on the default LU there.
if(MFEM_FOUND AND TARGET InverseBandFamilyTests)
	target_compile_definitions(InverseBandFamilyTests PRIVATE MEQ_TEST_HAVE_LAPACK_LU)
endif()

# ---------------------------------------------------------------------------
# convergence -- a measured rate, not a tolerance
# ---------------------------------------------------------------------------

# The acceptance criterion for each stage of the port. These assert an order of
# accuracy against a closed-form solution, which is what catches the failure the
# unit tests above cannot see: a sign or weight convention that converges, at the
# right rate, to the wrong function. See CLAUDE.md, "Testing stance".
#
# They are registered the same way as the unit tests -- one executable, one
# Boost.Test module, one ctest -- and differ only in living under convergence/
# and in needing tests/ on the include path, since they pull the closed-form
# solutions out of analytic/.
set(MEQ_CONVERGENCE_TESTS
	ConductorSubtraction
	FieldConvergence
	OutputConvergence
	SamplerConvergence
	SolovievConvergence
	NewtonConvergence
	SolverContract
	TraceSolverComparison
	WarmStartConvergence
	HighBetaConvergence
	ExtensionConvergence
	EstimatorConvergence
	AdaptiveRefinement
	PedestalConvergence
	MillerConvergence
	SolovievGeometryConvergence
	RotatingNormalisedConvergence
	RotatingSolovievConvergence
	RotatingSourceConvergence
	RotatingNewtonConvergence
	# MANTA-EQUILIBRIUM-PLAN.md section 4.2: dR/dT, the residual's derivative
	# in the source's table entries, applied and transposed, every column
	# against a difference of the assembled residual.
	TableDerivative
	# The discrete tangent d psi_h/d lambda against the closed-form d psi/d lambda,
	# at psi's rates, in L2 and L-infinity.
	TangentConvergence
	# J^{-1} at a retained linearisation with psi_ax's border -- the bordered
	# tangent, retained to the bit, and 1/sigma_min from it.
	LinearisedSolve
	# The reconstruction's tangent against a difference of the reconstruction:
	# the frozen-coefficient map, and what a following tau's derivative adds
	# to it (M-575).
	ReconstructionTangent
	# The point routes and the integrands as data under a Device (M-386):
	# each against its host loop. Skips loudly with no Device; the arms below
	# configure one.
	DeviceIntegrals
	# Maschke & Perrin's section 4, the second exact rotating equilibrium. It
	# solves the SAME equation as the rotating Solov'ev case above, so nothing
	# about the discretisation is new; what is new is that its (4.7) constrains
	# only omega^2/T, leaving both an arbitrary function of psi. It is therefore
	# the only closed form MEQ has that can drive meq::RotatingSource with
	# psi-DEPENDENT temperature and rotation, where the alternative check is a
	# central difference of MEQ's own f().
	MaschkePerrinConvergence
	# The one thing the flow campaign was missing: meq::RotatingSource at
	# C'( psi ) != 0 against an INDEPENDENT closed form. C is the exponent both
	# species share and C' is non-zero only where omega^2/T varies from surface
	# to surface -- which is the term Li & Zhu print with the wrong sign, and
	# which no exact rotating solution can reach, C constant being precisely what
	# makes the equation solvable in closed form. So the fixture is a manufactured
	# one, tests/analytic/VaryingCentrifugal.hpp, deriving (96), (97) and (136)
	# from the paper and calling no MEQ code. It carries a bisection route of its
	# own beside the algebra, so that two transcriptions agreeing is not the whole
	# of the evidence.
	VaryingCentrifugalConvergence
	CriticalPointConvergence
	FluxSurfaceConvergence
	# psi~ and q~, the continuous pair the flux-surface extraction roots and
	# weights by (ContinuousField.hpp): the interpolant's reproduction of its
	# degree, continuity and psihat's moments, threaded equal to serial, and
	# psi*'s and q*'s orders kept against Solov'ev's closed form.
	ContinuousFieldConvergence
	# The extraction's acceptance: the family does not jump where a node
	# crosses an element face, one crossing found and bisected on the box,
	# with psi* and q* as the control that the instrument sees a jump (M-364).
	ExtractionContinuity
	FluxGridConvergence
	SurfaceAverageConvergence
	SurfaceFitConvergence
	# FB-A, the one free-boundary stage that needs no free boundary: a vacuum
	# solve on a mesh whose inner edge IS the axis, where the flux mass ( r q, v ) degenerates and the operator's 1/r is not
	# integrable. It is an ordinary convergence test because it has an ordinary
	# exact solution -- see tests/analytic/VacuumHarmonic.hpp for why one exists
	# at all.
	AxisConvergence
	# XP-1, the connectivity of the confined plasma support. It is a convergence
	# test rather than a unit one because the flood fill's INPUT is a mesh and a
	# solved field; the fill itself is MFEM-free and is unit tested as
	# PlasmaComponentTests.
	PlasmaConnectivity
	# setTauFollowsReaction()'s face stabilisation through upstream's device
	# seam, batched against the element loop; its device arms are below.
	FollowingTauSeam
	# The following tau's c reads the profiles' continuous curvature: the
	# residual continuous as a face point crosses a knot, and c's central
	# difference across one tending to EvalGrad()'s one-sided slopes (M-634).
	ContinuousReaction
	# MR-1, the solver's half of a mirror's support: XP-1's fill
	# is OFF under PlasmaSupportShape::Box, asserted against a one-sided control
	# on the same field, and checkAxialCutoff() reads the current the prescribed
	# |z| bound cuts through. No solve runs; the field is a closed form.
	MirrorSupport
	# XP-2: psi_bnd from the located X-point, as an outer fixed point.
	XPointOuter
	# XP-3: the same statement made INSIDE the Newton -- the X-point is two more
	# unknowns and q_r = q_z = 0 are two more rows. It shares XPointOuter's
	# fixture through convergence/DivertedMachine.hpp, deliberately: its headline
	# assertion is agreement with that case, so the two must solve one machine.
	XPointBorder
	# THE BORDER'S JACOBIAN AGAINST A DIFFERENCE OF ITS CONSTRAINTS, which is the
	# check NewtonConvergence.cpp has always made on the FIELD block and which
	# the border has never had. M-118 records two defects one would have caught.
	# What it settles is the envelope assumption the axis row rests on, in the
	# one form that is decidable from outside the assembly: the row is supported
	# on potential dofs, so it asserts that the constraint cannot respond to the
	# FLUX -- and a flux perturbation moves the axis while leaving psi_h alone.
	BorderJacobian
	# EDGE-NEWTON-PLAN.md CE-1: the cut source and the edge Jacobian on the
	# serial route, one element and assembled, at j = 0, 1, 2, against a
	# central difference, with the edge term switched off as the control;
	# and the cut rule's refusals, a Device's last.
	CutSourceJacobian
	# EDGE-NEWTON-PLAN.md CE-3: the border columns and rows on the cut rule,
	# their edge parts included, against central differences of the bordered
	# residual at j = 0 with the borders' edge parts off as the control; and
	# Newton's order per component on bordered solves.
	CutBorderJacobian
	# EDGE-NEWTON-PLAN.md CE-6: the cut rule under a Device against the host,
	# on printed digits, and upstream's additive element-local term against
	# the serial element loop. Its plain run is the cpu reference and asserts
	# nothing; the debug and cuda arms below are the test.
	CutRouteParity
	# EDGE-NEWTON-PLAN.md CE-8: the mirror's box on the cut rule at j = 0 --
	# both labels' edge terms and border edge parts against central
	# differences with an edge-off control per label, Newton per component,
	# psi_h's order, the doubly cut element named and refined, and the
	# throat's alignment and source ratio.
	MirrorBoxCutRule
	# EDGE-NEWTON-PLAN.md section 1.9: an element one label cuts into more
	# than one arc at the state the solve ends on, named and refined, and the
	# refined j = 0 box solve quadratic with no crawl; transients counted.
	CutRuleMultiArc
	SimplexCutRule
	# The compressed border rows and the threaded plasma loops, one case each
	# sharing a fixture. The first compresses the eleven border rows that walked the whole
	# 109,200-entry vector onto the indices they are non-zero on; the second threads
	# the five plasma element loops that build them. Both claim EXACTNESS rather
	# than agreement -- dropping a term that is exactly zero cannot move a sum,
	# and an L2 scatter is disjoint by construction -- so both assert at
	# 0.000e+00 rather than at a tolerance. It calls the five assemblers
	# directly, which is what they were made public for: a race that does not
	# fire on this mesh at this thread count leaves a whole-solve pin looking
	# perfect.
	BorderAssembly
	# What the bordered Newton reports of its own steps: the localisation's
	# face points against the face integrators', and the linear tail of a
	# wrong Jacobian that the crawl detector cannot see.
	BorderDiagnostics
	# [solver] UpDownSymmetry: the dof-for-dof projection onto fields even in z,
	# which exists so a DOUBLE NULL need not be told which of its two saddles to
	# follow. Two cases, and the second is the one MAST-U meets: the projection
	# is the identity on a problem that already has the symmetry -- the flux's
	# per-component sign being what that can fail on -- and it REFUSES a mesh
	# whose dofs are not mirror-paired, which gmsh's triangulation of a
	# perfectly symmetric machine is not.
	UpDownSymmetry
	# FB-1's coupling matrix P: the trace projection of the exterior modes onto
	# Gamma_h. It needs a curved boundary and so needs MFEM, which is why it is
	# a convergence test rather than a unit one -- ExteriorDtN's own tests, which
	# CI can run, stop at the operator.
	FreeBoundaryCoupling
	# FB-4: what the plasma edge costs the order. The source stops dead on a
	# curve no mesh line follows and that moves while Newton runs, and the
	# answer is that the PROFILE decides the rate rather than the quadrature --
	# psi* keeps k+2 exactly when p' vanishes at the edge to order j >= k. It
	# also carries the measurement that says why no cut quadrature was built.
	PlasmaEdgeConvergence
	# psi_ax is the largest NODAL value of psi_h, and nothing in that definition
	# says the largest nodal value is a magnetic axis. This is the guard --
	# CriticalPointFinder::checkAxis(), which reads the normalised flux at a zero
	# of q_h and must find 1 there -- and it is a convergence test rather than a
	# unit one because half of it drives the bordered Newton.
	AxisAgreement
	# MR-2: psi_ax pinned at a PRESCRIBED point, which a mirror
	# needs because it has no magnetic axis. It needs no mirror to test: on a
	# tokamak, pinned at the axis LocatedAxis converged to, the two constraints
	# are one equation, so the answers must agree to the root finder's accuracy
	# -- and the same pin a quarter of an element away is the control that must not.
	PrescribedAxisPoint
	# FB-6's remaining capability gap: the limiter as a CURVE rather than a
	# prescribed point, restricted to the POLYGON the mesh is fitted to. A
	# convergence test rather than a unit one because the contact is found on a
	# mesh and the constraint is closed by the bordered Newton -- and because the
	# assertion with teeth is Newton's own observed ORDER, which is the only
	# thing that can see whether the border row really is exact.
	LimiterCurve
	# ROADMAP.md item 10: driving the equilibrium by q( psi ) rather than by
	# g( psi ). A convergence test because the loop is solve -> extract ->
	# invert -> re-solve, and what it asserts is that the fixed point is the
	# equilibrium whose target q was built from a KNOWN g.
	# Stage IN-5: surfaces that do not close. A convergence
	# test because what it asserts is that a Chebyshev series in normalised arc
	# length converges on an open curve while a periodic basis cannot.
	OpenSurfaces
	SafetyFactorSolver
	# What fixes the scale of a q-driven equilibrium: the outer Jacobian along
	# the continuum of equilibria with the same p( Psi_N ) and q( Psi_N ), and
	# what holding psi_ax does to it (M-353).
	SafetyFactorScale
	# The q-driven loop on a curved fixed boundary, whose outer surfaces lie in
	# the band: a round trip on a Miller boundary.
	QDrivenCurvedBoundary
	# MANTA-EQUILIBRIUM-PLAN.md section 4.1: meq::Run::resolve() and
	# meq::EquilibriumSnapshot -- the session a transport code re-solves in
	# memory, transactional and deterministic given its warm start.
	RunSession
	# ANISOTROPY-PLAN.md AN-7d: a plasma held through the session, its
	# distributions, potential and rotation given: route A's own answer
	# handed back is the answer, and what the mode reads off its own.
	HeldSession
	# A reused GradShafranovSolver -- replaceSource(), resetSolveHistory(), the
	# trace analysis kept -- is a fresh one to the bit: what lets the session
	# keep its spare solver's forms (M-SESSION-5).
	SolverReuse
	# MANTA-EQUILIBRIUM-PLAN.md sections 4.5 and 4.6: whether the geometry MaNTA
	# reads is continuous in the tables where a flux-surface node crosses an
	# element face -- one crossing found and bisected on the box, about a
	# minute -- and the session's noise across warm starts.
	SessionSmoothness
	# MANTA-EQUILIBRIUM-PLAN.md MC-6: the rotating mirror family's tangent in
	# a state direction against the frozen-state central difference, and its
	# data-level transpose.
	MirrorFamilyTangent
	# MC-5 on the box and the composed row: dR/dT's transpose, the state's
	# response to each table and G' dT against differenced session resolves,
	# on the cut and fixed rules under a following and a fixed tau.
	MirrorTableResponse
	# MC-8's tier-1 response, G' dp, on a content-driven session at k = 3:
	# each kind of MaNTA's inputs against differenced session resolves.
	ContentResponse
	# The q-driven loop on a free plasma edge, limited and diverted: psi_bnd and
	# the X-point as borders of the tangent, against re-solved differences, and
	# a round trip on each.
	QDrivenFreeEdge
	# The q-driven solve's three scale pins, R0B0, ToroidalFlux and
	# PlasmaCurrent, returning one equilibrium (M-357).
	QDrivenScalePin
	# The delivered g^2 converges to the closed form its target was measured
	# from as the mesh and the knots refine together (M-393).
	QDrivenConsistency
	# RED, deliberately: the bordered inner Newton stalls on a sharp g g' near
	# the axis that continuation reaches (TODO, M-398).
	InnerSolveStall
	# ANISOTROPY-PLAN.md's AN-0 to AN-2. At AN-0 it checks only the fixture,
	# tests/analytic/ManufacturedAnisotropic.hpp, against its own operator and
	# against tools/anisotropic_equation.py's symbolic closed form; the solves
	# arrive with AN-1 and AN-2.
	AnisotropicConvergence
	# ANISOTROPY-PLAN.md's AN-7c: an equilibrium posed by one pressure function
	# P( psi_N, R, z, B ), against tests/analytic/ManufacturedPressure.hpp.
	PressureFunctionConvergence
	PressureCutRule)

# DriverAcceptance is registered separately below: it runs the meq BINARY rather
# than linking the library, so it needs the app to have been built and needs the
# path to it, and it must not be registered when MEQ_BUILD_APP is OFF.

# RunSession's cases labelled `long` in the source (boost::unit_test::label)
# run as RunSessionLong, below, and the rest as RunSession: the session's
# contract on a 768-element rotating source, seconds in all, stays in the
# fast tier.
set(MEQ_TEST_ARGS_RunSession "--run_test=!@long")

# ---------------------------------------------------------------------------
# A slow binary split into several ctests, so `ctest -j` runs its parts side
# by side. Wall time only: every case runs as it would in one process.
# ---------------------------------------------------------------------------
#
#   meq_add_split_test( <binary> [NAME <ctest>] [SUITE <suite>] GROUPS <part>... )
#
# Each <part> is a ctest running the cases listed in MEQ_SPLIT_<part>, by
# name; the last ctest, <ctest> (the binary's name by default), runs every
# case of the binary, or of <suite>, that no part names. So a case added later
# runs there and is never dropped, and a part's name list cannot leave a case
# out. Cases are named, not labelled, so a disabled case stays disabled: only
# naming one runs it, and no part names one. With SUITE the catch-all selects
# the suite, which enables its disabled cases, so it is given only for a suite
# that has none. Each case is named once, which configure checks. Cases that
# share a function-local static stay in one part, or the split repeats it.
# Each part runs in its own output/<ctest>/ (below), so it makes its own
# meshes there on its first run.
function(meq_add_split_test _binary)
	cmake_parse_arguments(PARSE_ARGV 1 _split "" "NAME;SUITE" "GROUPS")
	if(NOT _split_NAME)
		set(_split_NAME ${_binary})
	endif()
	set(_path "")
	set(_select "")
	if(_split_SUITE)
		set(_path "${_split_SUITE}/")
		set(_select "--run_test=${_split_SUITE}")
	endif()
	set(_named "")
	foreach(_part IN LISTS _split_GROUPS)
		if(NOT MEQ_SPLIT_${_part})
			message(FATAL_ERROR "meq: ${_part} names no case of ${_binary}")
		endif()
		list(JOIN MEQ_SPLIT_${_part} "," _cases)
		add_test(NAME ${_part} COMMAND ${_binary} "--run_test=${_path}${_cases}")
		list(APPEND _named ${MEQ_SPLIT_${_part}})
	endforeach()
	set(_once ${_named})
	list(REMOVE_DUPLICATES _once)
	if(NOT _once STREQUAL _named)
		message(FATAL_ERROR "meq: a case of ${_binary} is named in two of ${_split_GROUPS}")
	endif()
	list(JOIN _named "," _cases)
	add_test(NAME ${_split_NAME} COMMAND ${_binary} ${_select} "--run_test=!${_path}${_cases}")
	set_tests_properties(${_split_GROUPS} ${_split_NAME} PROPERTIES ENVIRONMENT "MKL_NUM_THREADS=1")
endfunction()

# The convergence tests split below; the loop builds them and registers none.
set(MEQ_SPLIT_CONVERGENCE_TESTS
	ContentResponse FreeBoundaryCoupling HeldSession MirrorBoxCutRule MirrorTableResponse
	PlasmaConnectivity PressureCutRule)

foreach(_test IN LISTS MEQ_CONVERGENCE_TESTS)
	set(_test_source "${CMAKE_CURRENT_SOURCE_DIR}/convergence/${_test}.cpp")

	# Every convergence test drives the solver, so there is nothing to build
	# until GradShafranov is in meq_core.
	list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/GradShafranov.cpp" _solver_index)

	if(NOT EXISTS "${_test_source}")
		message(STATUS "meq: no ${_test}.cpp yet, test not registered")
	elseif(NOT TARGET meq_core OR _solver_index EQUAL -1)
		message(STATUS "meq: ${_test}.cpp exists but src/meq/GradShafranov.cpp does not, test not registered")
	else()
		add_executable(${_test} "convergence/${_test}.cpp")

		# For "analytic/Soloviev.hpp" and
		# "analytic/ManufacturedNonlinear.hpp". meq_core already carries
		# src/ and src/meq/, so "meq/GradShafranov.hpp" needs nothing here.
		target_include_directories(${_test} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")

		target_link_libraries(${_test} PRIVATE
			${MEQ_TEST_CORE}
			Boost::unit_test_framework)

		# Not optional, and least optional here of anywhere in the tree: the
		# hybridized trace system is solved by UMFPACK, whose BLAS-3 calls MKL
		# silently corrupts under its default threading layer. The symptom is a
		# convergence table full of plausible numbers that are wrong, which is
		# exactly what this test exists to detect and exactly what it would then
		# fail to detect. See the comment on the unit tests above.
		# meq_add_split_test() sets the same on every part.
		if(NOT _test IN_LIST MEQ_SPLIT_CONVERGENCE_TESTS)
			add_test(NAME ${_test} COMMAND ${_test} ${MEQ_TEST_ARGS_${_test}})
			set_tests_properties(${_test} PROPERTIES
				ENVIRONMENT "MKL_NUM_THREADS=1")
		endif()
	endif()
endforeach()

# THE SPLIT CONVERGENCE TESTS. Each part's cost is estimated from its solves,
# not timed per case.
#
# MirrorBoxCutRule: the psi_h ladder, twelve box solves to n = 128, alone;
# the doubly cut element, the transients, the throat and the label jump, the
# other solve ladders, together; the fixture, the Jacobians against their
# differences, Newton's order and the refusals in the catch-all. The
# transients' damped arm is disabled and named by none.
set(MEQ_SPLIT_MirrorBoxCutRuleLadder psiHConvergesAtItsFixedMeshRateOnTheBox)
set(MEQ_SPLIT_MirrorBoxCutRuleSolves
	aDoublyCutElementIsNamedRefinedAndTheRefinedSolveConverges
	aTransientDoublyCutElementIsMeasured
	theThroatsSourceRatioIsTheClosedFormAndItsWarningAParameter
	theLabelJumpIndicatorReadsAClosedForm)
# PressureCutRule: the rates at each sign of Delta, a part each, and the rest.
set(MEQ_SPLIT_PressureCutRuleRaised aRaisedTensionCostsTheFluxAnOrderAndThePotentialNothing)
set(MEQ_SPLIT_PressureCutRuleLowered aLoweredTensionCostsTheFluxAnOrderAndThePotentialNothing)
# MirrorTableResponse and ContentResponse: one enabled case a part; the
# disabled studies and probes (ContentResponse's theProbeForPython, run by
# PythonResponse) are named by none.
set(MEQ_SPLIT_MirrorTableResponseFixedRule onTheFixedRuleUnderAFixedTau)
set(MEQ_SPLIT_ContentResponseBand aStateServesOneBandWhateverTheRoute)
# FreeBoundaryCoupling: the conductor cases and the bordered solves as parts,
# the projection, sweeps and linear solves in the catch-all. FB-T's cross,
# confinementWithAPrescribedCurrentIsTheFourthCell, is disabled and named by
# none.
set(MEQ_SPLIT_FreeBoundaryCouplingConductors
	aConductorOutsideGammaReachesTheSolveThroughTheDatum
	aConductorOutsideGammaReachesTheCoupledSolve
	theConductorModelIsWorthMeasuring
	theTwoConductorRoutesAgreeOnTheOverlap
	aConductorInsideGammaIsRefusedInEitherOrder)
set(MEQ_SPLIT_FreeBoundaryCouplingBorders
	theExteriorCouplingClosesInOneBorderedNewton
	theCoupledSolveSurvivesTheAdaptiveLoop
	theBorderedSystemClosesOnANonlinearSource
	theBoundaryIndicatorRefinesGammaHAndMovesTheCoefficients
	theTwoBordersConvergeTogether
	theLimiterConstraintIsEvaluatedWhereItIsAsked
	theTwoBorderSolveReportsATrueMagneticAxis
	theAxisSourceGuardSeparatesThePoleFromTheLimiter)
# PlasmaConnectivity: the fill's own cases as a part, the bordered solves
# in the catch-all. PlasmaConnectivityFoldOn_<device>, below, runs one case
# by name and is not part of the split.
set(MEQ_SPLIT_PlasmaConnectivityFill
	theFillSeparatesThePrivateFluxRegionFromThePlasma
	theLimiterCaseAlreadyHasMoreThanOneLobe
	theConnectivityChangeIsNotAJumpAtTheSizeThatMatters
	theFirstFillSeedsAtTheNormalisationsExtremumNotATallerOne)
# HeldSession: GF1's answer handed back at two degrees, and the
# bi-Maxwellians, a part each; the mode's contract and its refusals together.
set(MEQ_SPLIT_HeldSessionGF1 routeAsAnswerHandedBackIsTheAnswerOnGF1)
set(MEQ_SPLIT_HeldSessionPressures aBiMaxwellianIsItsClosedFormInTheFileAndOnTheLines)
if(TARGET HeldSession AND TARGET meq)
	meq_add_split_test(HeldSession GROUPS HeldSessionGF1 HeldSessionPressures)
endif()
if(TARGET PressureCutRule)
	meq_add_split_test(PressureCutRule GROUPS PressureCutRuleRaised PressureCutRuleLowered)
endif()
if(TARGET MirrorBoxCutRule)
	meq_add_split_test(MirrorBoxCutRule GROUPS MirrorBoxCutRuleLadder MirrorBoxCutRuleSolves)
endif()
if(TARGET MirrorTableResponse)
	meq_add_split_test(MirrorTableResponse GROUPS MirrorTableResponseFixedRule)
endif()
if(TARGET ContentResponse)
	meq_add_split_test(ContentResponse GROUPS ContentResponseBand)
endif()
if(TARGET FreeBoundaryCoupling)
	meq_add_split_test(FreeBoundaryCoupling
		GROUPS FreeBoundaryCouplingConductors FreeBoundaryCouplingBorders)
endif()
if(TARGET PlasmaConnectivity)
	meq_add_split_test(PlasmaConnectivity GROUPS PlasmaConnectivityFill)
endif()

# The session's mirror cases (RunSession's suite `mirror`, SessionSmoothness's
# mirror arm) run tests/data/mirror-rotating.toml on meq-run's mesh, made once,
# so they are compiled in where the wrapper is built.
foreach(_session IN ITEMS RunSession HeldSession SessionSmoothness MirrorFamilyTangent MirrorTableResponse ContentResponse)
	if(TARGET ${_session} AND TARGET meq)
		target_compile_definitions(${_session} PRIVATE
			MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
		add_dependencies(${_session} meq)
	endif()
endforeach()

# RunSession's slow cases, labelled `long` in the source: the mirror suite and
# the label extension's cases. A second label in the source splits them into
# six ctests of 0.5 to 5 minutes (MEASUREMENTS.md M-775), so `ctest -j` runs
# them side by side. RunSessionLong is every `long` case with none of these
# labels, so a new slow case lands there. Selecting a suite by label enables
# its disabled cases, so the mirror suite's timings and probes, run by name,
# are filtered out again by name.
set(_run_session_groups threads adapt content spare extension)
if(TARGET RunSession)
	foreach(_group IN LISTS _run_session_groups)
		string(SUBSTRING "${_group}" 0 1 _first)
		string(TOUPPER "${_first}" _first)
		string(SUBSTRING "${_group}" 1 -1 _rest)
		add_test(NAME RunSession${_first}${_rest} COMMAND RunSession --run_test=@${_group})
		set_tests_properties(RunSession${_first}${_rest} PROPERTIES ENVIRONMENT "MKL_NUM_THREADS=1")
	endforeach()
	list(TRANSFORM _run_session_groups PREPEND "!@" OUTPUT_VARIABLE _run_session_off)
	list(JOIN _run_session_off ":" _run_session_off)
	add_test(NAME RunSessionLong COMMAND RunSession --run_test=@long
	         "--run_test=${_run_session_off}"
	         "--run_test=!mirror/probeTheAdaptiveMirrorsEstimates,probeTheSessionFixturesCost,profileOneContentDrivenGF1Solve,theCostOfAWarmResolveAgainstTheFileRestart,theCostOfReadingTheLines")
	set_tests_properties(RunSessionLong PROPERTIES ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# SafetyFactorScale reads its Jacobians' singular values with Eigen, which
# meq_core requires anyway.
if(TARGET SafetyFactorScale)
	target_link_libraries(SafetyFactorScale PRIVATE Eigen3::Eigen)
endif()

# THE REFINING g^2 STUDY AND ITS PROBES: BUILT BUT NOT REGISTERED. Every case
# is a measurement taken once (MEASUREMENTS.md M-391 to M-398) and disabled,
# so as a ctest it would be a module with no case to run; run them by name:
#     cd builds/<name>/tests && MKL_NUM_THREADS=1 ./QRefiningStudy --run_test=<case>
# writeTheExampleTarget is examples/q-driven-q.dat's provenance.
list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/GradShafranov.cpp" _solver_index)
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/QRefiningStudy.cpp")
	add_executable(QRefiningStudy "convergence/QRefiningStudy.cpp")
	target_include_directories(QRefiningStudy PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(QRefiningStudy PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
endif()

# THE BORDER FOLD ON THE DEVICE INTEGRAND'S BATCHED ROUTE: PlasmaConnectivity's
# confined control again, under an mfem::Device that MEQ_TEST_DEVICE configures
# before any case runs. The fold reaches the batched local block only through
# MixedSystemHybridization::AddNextGradientCorrection(), so this is the case that
# shows it does; the case itself asserts that the device integrand was taken.
# `debug` needs no GPU, and `cuda` is registered only where MFEM has it.
if(TARGET PlasmaConnectivity)
	set(_fold_devices debug)
	if(MFEM_USE_CUDA)
		list(APPEND _fold_devices cuda)
	endif()
	foreach(_device IN LISTS _fold_devices)
		add_test(NAME PlasmaConnectivityFoldOn_${_device}
			COMMAND PlasmaConnectivity
			        --run_test=theBorderedNewtonHasNoShelfOnTheConfinedEigenproblem)
		set_tests_properties(PlasmaConnectivityFoldOn_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device}")
	endforeach()
	unset(_fold_devices)
endif()

# THE CUT RULE'S DEVICE ROUTE: CutRouteTests' kernel cases under a Device,
# K1 to K4 against the host's certificate, rules and integrator. `debug` is
# host arithmetic through the device memory model; `cuda` is the card. On a
# build without device kernels both skip loudly; the host cases run in the
# plain test.
if(TARGET CutRouteTests)
	set(_cut_devices debug)
	if(MFEM_USE_CUDA)
		list(APPEND _cut_devices cuda)
	endif()
	foreach(_device IN LISTS _cut_devices)
		add_test(NAME CutRouteTests_${_device} COMMAND CutRouteTests)
		set_tests_properties(CutRouteTests_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device}")
	endforeach()
	unset(_cut_devices)
endif()

# THE CONDUCTORS' FIELD ON THE DEVICE: DeviceConductorsTests' kernel case
# under a Device, against meq::ConductorField on the host. The plain test
# holds the transcription to Boost and to the host field to the bit.
if(TARGET DeviceConductorsTests)
	set(_conductor_devices debug)
	if(MFEM_USE_CUDA)
		list(APPEND _conductor_devices cuda)
	endif()
	foreach(_device IN LISTS _conductor_devices)
		add_test(NAME DeviceConductorsTests_${_device} COMMAND DeviceConductorsTests)
		set_tests_properties(DeviceConductorsTests_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device}")
	endforeach()
	unset(_conductor_devices)
endif()

# The `debug` arm takes the j = 0 box alone beside the hook case: under it the
# shipped machine's limited solve took 4234 s, K3 following the limiter's
# tangency on one host core at every evaluation (MEASUREMENTS.md M-513). The
# card takes all three cases.
if(TARGET CutRouteParity)
	add_test(NAME CutRouteParity_debug COMMAND CutRouteParity)
	set_tests_properties(CutRouteParity_debug PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=debug;MEQ_CUT_PARITY_ONLY=j0")
	if(MFEM_USE_CUDA)
		add_test(NAME CutRouteParity_cuda COMMAND CutRouteParity)
		set_tests_properties(CutRouteParity_cuda PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=cuda")
	endif()
endif()

# THE FOLLOWING TAU ON THE DEVICE SEAM: FollowingTauSeam under an mfem::Device,
# where the seam hands the face tau to upstream's batched residual
# and gradient; the case asserts the routes were taken where kernels are built.
if(TARGET FollowingTauSeam)
	set(_seam_devices debug)
	if(MFEM_USE_CUDA)
		list(APPEND _seam_devices cuda)
	endif()
	foreach(_device IN LISTS _seam_devices)
		add_test(NAME FollowingTauSeam_${_device} COMMAND FollowingTauSeam)
		set_tests_properties(FollowingTauSeam_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device}")
	endforeach()
	unset(_seam_devices)
endif()

# THE WARM START AND THE GUESS SEED THREADED UNDER A DEVICE: WarmStartTests'
# default arm is `debug`, whose registering host memory keeps both on one
# thread; only `cuda`'s plain host memory lets meq::setupLoopMayThread() thread
# them, so the cuda arm is the one that runs the threaded loops under a Device.
if(TARGET WarmStartTests AND MFEM_USE_CUDA)
	add_test(NAME WarmStartTests_cuda COMMAND WarmStartTests)
	set_tests_properties(WarmStartTests_cuda PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=cuda")
endif()

# THE WARM START'S LOCATOR UNDER A DEVICE: PointLocatorTests' parity case runs
# the host loop and then the kernel, under `debug` by default; the cuda arm
# runs the kernel on the card, where the arithmetic may contract differently.
if(TARGET PointLocatorTests AND MFEM_USE_CUDA)
	add_test(NAME PointLocatorTests_cuda COMMAND PointLocatorTests)
	set_tests_properties(PointLocatorTests_cuda PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=cuda")
endif()

# THE PICARD PATHS UNDER A DEVICE: NewtonConvergence's four-path case, which
# moves the iterate between KINSOL's vectors and the solver's aliases --
# DEVICE-PLAN.md section 1.2's sites 1 and 2, on the fallback the driver's
# reactive ladder takes after an observed Newton failure. CUDA only: under
# `debug` MFEM hands KINSOL serial vectors and the Anderson path stops after
# one iteration at the wrong answer, unattributed and outside anything a run
# configures (M-318).
if(TARGET NewtonConvergence AND MFEM_USE_CUDA)
	add_test(NAME NewtonConvergencePaths_cuda
		COMMAND NewtonConvergence
		        --run_test=everyNonlinearPathReachesTheSameExactSolution)
	set_tests_properties(NewtonConvergencePaths_cuda PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=cuda")
endif()

# SessionJumps: ExtractionJumps' picture through the session -- what makes
# the geometry MaNTA reads jump as a table moves, on the box and on TCV, and
# how the jump scales with the mesh (MEASUREMENTS.md M-364, M-365, M-366,
# taken under its former name, ExtractionJumps). BUILT BUT NOT REGISTERED: it
# asserts nothing, and each case is a measurement of minutes, run one at a
# time with --run_test=<case> and MKL_NUM_THREADS=1. SessionSmoothness is the
# assertion it serves.
list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/GradShafranov.cpp" _solver_index)
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/SessionJumps.cpp")
	add_executable(SessionJumps "convergence/SessionJumps.cpp")
	target_include_directories(SessionJumps PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(SessionJumps PRIVATE ${MEQ_TEST_CORE} Boost::unit_test_framework)
endif()

# THE RETAINED LINEARISATION AND THE FLUX-SURFACE EXTRACTION UNDER A DEVICE.
# Both read buffers raw that a Device leaves valid only on the card: the
# extraction's continuous pair was built on the device's zeros (M-382), and
# the linearised solve's back-solves and refinement residuals were indexed
# stale (M-383), so under --device cuda the family was missing and the
# bordered tangent wrong, while --device debug faulted. Each arm runs the cases
# that assert against a closed form or to the bit, under MEQ_TEST_DEVICE and
# on MEQ_TEST_SERIAL_ROUTES's bit-exact host routes, so that a run with that
# variable alone reproduces the debug arm to the bit in double.
# `debug` needs no GPU and exercises the host fallbacks on a build without
# device kernels; `cuda` is registered only where MFEM has it. Neither asserts
# that a kernel ran, so neither needs deviceKernelsBuilt().
set(_da_devices debug)
if(MFEM_USE_CUDA)
	list(APPEND _da_devices cuda)
endif()
foreach(_device IN LISTS _da_devices)
	# theRetainedFactorisationAnswersAsAFreshOneDoes asserts the retained solve
	# reproduces itself TO THE BIT. Under `cuda` it does not: a direction solved
	# again after another answers 8e-8 of its largest entry apart in single,
	# while the first solve after a fresh linearisation answers to the bit --
	# the solve carries state between calls on the card and not under `debug`
	# (MEASUREMENTS.md M-383, open). So `debug` runs it and `cuda` does not.
	set(_linearised_cases theBorderedTangentConvergesAtDegreeTwo,theInverseNormEstimateGrowsAsTheOperatorNearsItsFold,withoutABorderTheRetainedTangentIsSolveTangents,theLimiterBorderIsInTheTangent,theXPointBorderIsInTheTangent,theInitialStateIsWhereTheSolveStarts,theDeviceRouteIsTheHostRoute)
	if(_device STREQUAL "debug")
		string(APPEND _linearised_cases ",theRetainedFactorisationAnswersAsAFreshOneDoes")
	endif()
	if(TARGET LinearisedSolve)
		add_test(NAME LinearisedSolveDevice_${_device}
			COMMAND LinearisedSolve --run_test=${_linearised_cases})
		set_tests_properties(LinearisedSolveDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device};MEQ_TEST_SERIAL_ROUTES=1")
	endif()
	if(TARGET TangentConvergence)
		add_test(NAME TangentConvergenceDevice_${_device}
			COMMAND TangentConvergence
			        --run_test=theTangentInTheAmplitudeIsTheConstantItShouldBe,theTangentConvergesAtTheSolutionsRatesAtDegreeTwo)
		set_tests_properties(TangentConvergenceDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device};MEQ_TEST_SERIAL_ROUTES=1")
	endif()
	# The q-driven tangent and loop: the round trip on the box (every piece
	# of the Jacobian, quadratically) and on the limited box (psi_bnd's
	# border and label). CUDA ONLY: under `debug` the limited round trip took
	# 1046 s and the box's did not finish in 3990 s on a loaded machine
	# (MEASUREMENTS.md M-402); DeviceParity's q-driven case is the loop's
	# `debug` arm, and LinearisedSolve's border cases the borders'.
	# THE SHAPE DERIVATIVE'S GATHER (M-408): its kernel against the host loop
	# in one process, to the bit under `debug`. One evaluation on 8 cells, so
	# cheap enough for both arms.
	if(TARGET SafetyFactorSolver)
		add_test(NAME SafetyFactorShapeDevice_${_device}
			COMMAND SafetyFactorSolver --run_test=theShapeDerivativesGatherIsTheHostsOnTheDevice)
		set_tests_properties(SafetyFactorShapeDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device};MEQ_TEST_SERIAL_ROUTES=1")
	endif()
	if(TARGET SafetyFactorSolver AND _device STREQUAL "cuda")
		add_test(NAME SafetyFactorSolverDevice_${_device}
			COMMAND SafetyFactorSolver --run_test=theLoopRecoversTheFieldItsTargetWasBuiltFrom)
		set_tests_properties(SafetyFactorSolverDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device};MEQ_TEST_SERIAL_ROUTES=1")
	endif()
	if(TARGET QDrivenFreeEdge AND _device STREQUAL "cuda")
		add_test(NAME QDrivenFreeEdgeDevice_${_device}
			COMMAND QDrivenFreeEdge --run_test=theLimitedLoopRecoversItsField)
		set_tests_properties(QDrivenFreeEdgeDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device};MEQ_TEST_SERIAL_ROUTES=1")
	endif()
	# THE CONTINUOUS FIELDS ON THE DEVICE ROUTE (M-385): the blocks against
	# the quadratures, the kernel against the host loop (to the bit under
	# `debug`; it skips loudly on a build without device kernels), and the
	# fields' continuity and moments as buildContinuousFields() makes them
	# under a Device.
	if(TARGET ContinuousFieldConvergence)
		add_test(NAME ContinuousFieldConvergenceDevice_${_device}
			COMMAND ContinuousFieldConvergence
			        --run_test=theBlocksAreTheQuadrature,theDeviceRouteIsTheHostRoute,theFieldsAreContinuousAndTakePsihatsMoments)
		set_tests_properties(ContinuousFieldConvergenceDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device};MEQ_TEST_SERIAL_ROUTES=1")
	endif()
	# THE ANISOTROPY UNDER A DEVICE: refused by name, every kind of it, since
	# none has a device route and each would solve with a per-point host loop
	# inside the solve (DEVICE-PLAN.md section 10, MEASUREMENTS.md M-470).
	if(TARGET AnisotropicConvergence)
		add_test(NAME AnisotropicConvergenceDevice_${_device}
			COMMAND AnisotropicConvergence --run_test=anAnisotropyIsRefusedUnderADevice)
		set_tests_properties(AnisotropicConvergenceDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device}")
	endif()
	if(TARGET DeviceIntegrals)
		add_test(NAME DeviceIntegralsDevice_${_device} COMMAND DeviceIntegrals)
		set_tests_properties(DeviceIntegralsDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device}")
	endif()
	if(TARGET ExtractionContinuity)
		add_test(NAME ExtractionContinuityDevice_${_device}
			COMMAND ExtractionContinuity
			        --run_test=theFamilyIsLabelledOnTheFieldItRoots)
		set_tests_properties(ExtractionContinuityDevice_${_device} PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MEQ_TEST_DEVICE=${_device};MEQ_TEST_SERIAL_ROUTES=1")
	endif()
endforeach()
unset(_da_devices)
unset(_linearised_cases)

# ---------------------------------------------------------------------------
# The performance harness. BUILT BUT NOT REGISTERED AS A TEST, deliberately.
#
# Everything it reports is a timing, and this project's standing rule is that a
# threaded timing on this machine is a measurement about the machine rather than
# about the code. A ctest that fails when the machine is busy teaches people to
# ignore the suite. It returns non-zero only for the two CORRECTNESS properties
# that make its timings meaningful -- threaded assembly reproducing serial
# assembly bit for bit, and PARDISO reproducing UMFPACK -- so it is still usable
# in CI as a guard, just not as a benchmark gate.
#
# Run it through tests/performance/scan.sh.
# ---------------------------------------------------------------------------

list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/GradShafranov.cpp" _solver_index)
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/performance/TraceSolverScaling.cpp")
	add_executable(TraceSolverScaling "performance/TraceSolverScaling.cpp")
	target_include_directories(TraceSolverScaling PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(TraceSolverScaling PRIVATE ${MEQ_TEST_CORE})

	# ONE ctest out of the performance harness, and it is not a benchmark gate.
	#
	# cuDSS agreement is the one thing about the device path that CAN be asserted
	# on this machine: its timings vary by a factor of thirty run to run, but it
	# either reaches UMFPACK's answer or it does not. SolverContract cannot check
	# it, because cuDSS reads its data through MFEM's device-aware accessors and
	# so needs an mfem::Device, which is global state that has to be configured
	# before any other MFEM object exists -- doing that inside a Boost test case
	# would change how every other test in that binary allocates.
	#
	# So the check runs here instead, on the smallest sizes that exercise the
	# path, with --repeats 1 because this is a correctness run and the timings it
	# prints are noise. The binary exits 0 with a "skipped" line when the build
	# has no CUDA, so this passes on a machine with no GPU rather than failing
	# for not having one.
	add_test(NAME cuDSSTraceSolver
		COMMAND TraceSolverScaling --device cuda --orders 2 --sizes 8,16
		        --no-assembly-timing --repeats 1)
	set_tests_properties(cuDSSTraceSolver PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# ExtractionJumps: the instrument behind MEASUREMENTS.md's M-364 -- what
# makes the flux-surface geometry jump as a source parameter moves, and how the
# jump scales with the mesh. BUILT BUT NOT REGISTERED: it asserts nothing, and
# each case is a measurement of minutes, run one at a time with
# --run_test=<case> and MKL_NUM_THREADS=1. ExtractionContinuity is the
# assertion it serves.
list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/GradShafranov.cpp" _solver_index)
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/ExtractionJumps.cpp")
	add_executable(ExtractionJumps "convergence/ExtractionJumps.cpp")
	target_include_directories(ExtractionJumps PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(ExtractionJumps PRIVATE ${MEQ_TEST_CORE} Boost::unit_test_framework)
endif()

# ExtractionNoise: the instrument behind MEASUREMENTS.md's M-371 -- which
# link of the chain from the solution to the family carries the family's
# noise between neighbouring states, in single and in double. BUILT BUT NOT
# REGISTERED: it asserts nothing; run with --run_test=<case> and
# MKL_NUM_THREADS=1.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/ExtractionNoise.cpp")
	add_executable(ExtractionNoise "convergence/ExtractionNoise.cpp")
	target_include_directories(ExtractionNoise PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(ExtractionNoise PRIVATE ${MEQ_TEST_CORE} Boost::unit_test_framework)
endif()

# RecoveryPrecision: the instrument behind MEASUREMENTS.md's M-379 onwards --
# why MFEM's element-local HDG recovery (RecoverFEMSolution()) and its
# reconstruction (Reconstruct()) lose precision in single, separated into
# solve arithmetic, cancellation and the stored data. BUILT BUT NOT
# REGISTERED: it asserts nothing; run with --run_test=<case> and
# MKL_NUM_THREADS=1.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/RecoveryPrecision.cpp")
	add_executable(RecoveryPrecision "convergence/RecoveryPrecision.cpp")
	target_include_directories(RecoveryPrecision PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(RecoveryPrecision PRIVATE ${MEQ_TEST_CORE} Boost::unit_test_framework)
endif()

# InversionScaling -- the same rules, for the solution-inversion chain.
#
# NOT a ctest, and unlike TraceSolverScaling it contributes no ctest either:
# every property it asserts on is already asserted by FluxSurfaceConvergence,
# CriticalPointConvergence, SurfaceFitConvergence and SurfaceAverageConvergence
# on the serial path, and the ones that are NOT -- threaded extraction
# reproducing serial extraction bit for bit, and the candidate kernels
# reproducing the code they would replace -- are properties of a THREAD COUNT
# and of a build, which is exactly the kind of thing this project keeps out of
# the suite. It exits non-zero for them all the same, so it is usable as a
# guard by whoever runs it.
#
# Eigen is OPTIONAL and header only. It is used by section 3 alone, to PRICE
# the least-squares solve that src/meq/SurfaceFit.cpp hand-rolls -- nothing in
# src/meq includes it and nothing in meq depends on it, so a build without it
# prints "Eigen is not available" and measures everything else. If it ever
# earns its place in the library, INSTALL.md and the install chapter of docs/
# both enumerate dependencies and would have to say so.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/performance/InversionScaling.cpp")
	add_executable(InversionScaling "performance/InversionScaling.cpp")
	target_include_directories(InversionScaling PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(InversionScaling PRIVATE ${MEQ_TEST_CORE})

	find_package(Eigen3 QUIET NO_MODULE)
	if(TARGET Eigen3::Eigen AND NOT Eigen3_VERSION VERSION_LESS 3.3)
		target_link_libraries(InversionScaling PRIVATE Eigen3::Eigen)
		target_compile_definitions(InversionScaling PRIVATE MEQ_HAVE_EIGEN)
		message(STATUS "meq: Eigen ${Eigen3_VERSION} found, InversionScaling will price the least-squares solve against it")
	else()
		message(STATUS "meq: Eigen not found, InversionScaling skips its least-squares comparison")
	endif()

	# OpenMP for section 4, which is the only place in meq that opens a parallel
	# region of its own. MFEM's own -fopenmp comes through MFEM_COMPILE_OPTIONS
	# already -- see cmake/FindMFEM.cmake -- but asking for it here is what makes
	# the dependency explicit rather than inherited.
	find_package(OpenMP QUIET COMPONENTS CXX)
	if(TARGET OpenMP::OpenMP_CXX)
		target_link_libraries(InversionScaling PRIVATE OpenMP::OpenMP_CXX)
	endif()
endif()

# NpcThreadScaling -- what AssemblyMode::Threaded is worth on a NONLINEAR solve,
# and whether PARDISO's MKL threads are reachable at the same time.
#
# NOT a ctest, and it contributes none, for the standing reason: every number in
# it is a timing. It exits non-zero only for the correctness properties that make
# those timings mean anything, so it is usable as a guard by whoever runs it.
#
# It exists BESIDE TraceSolverScaling rather than inside it because that harness
# times a LINEAR solve, and MFEM has since threaded MultNL() -- the residual and
# the Jacobian assembly, and so every NPC step. A linear problem never calls
# MultNL at all, so the option's value has moved to a loop the older harness
# structurally cannot reach. The bit-identity check here is likewise the
# nonlinear counterpart of SolverContract's, and it is the one that sees
# meq::SourceIntegrator.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/performance/NpcThreadScaling.cpp")
	add_executable(NpcThreadScaling "performance/NpcThreadScaling.cpp")
	# PARDISO's reproducible mode on one right-hand side and on several, raw
	# MKL calls with MFEM's settings: MEASUREMENTS.md M-612's reproducer.
	add_executable(PardisoReproducibilityProbe "performance/PardisoReproducibilityProbe.cpp")
	target_link_libraries(PardisoReproducibilityProbe PRIVATE ${MEQ_TEST_CORE})
	target_include_directories(NpcThreadScaling PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(NpcThreadScaling PRIVATE ${MEQ_TEST_CORE})

	# omp_get_max_threads() only, to report the thread count it is running at --
	# a threaded timing that does not say how many threads it used is not a
	# measurement. MFEM's own -fopenmp arrives through MFEM_COMPILE_OPTIONS
	# already; asking here makes the dependency explicit rather than inherited.
	find_package(OpenMP QUIET COMPONENTS CXX)
	if(TARGET OpenMP::OpenMP_CXX)
		target_link_libraries(NpcThreadScaling PRIVATE OpenMP::OpenMP_CXX)
	endif()
endif()

# DeviceAudit -- timings of the c4ee278..1e8a3ad accuracy pieces under a Device.
# Not a ctest: every number is a timing.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/performance/DeviceAudit.cpp")
	add_executable(DeviceAudit "performance/DeviceAudit.cpp")
	target_include_directories(DeviceAudit PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(DeviceAudit PRIVATE ${MEQ_TEST_CORE})
endif()

# NewtonStepProfile -- WHERE a Newton step's time goes, split into legs that do
# not overlap. The measurement HDG-NEWTON-STEP-PROFILE-FROM-HDGDEV.md asks for.
#
# NOT a ctest, same standing reason: every number is a timing. It exits non-zero
# only when a case fails to converge, since a leg share taken from a diverged
# solve is a share of the wrong thing.
#
# It is separate from NpcThreadScaling rather than a flag on it because the two
# answer different questions and want different statistics. That harness asks
# whether threading and PARDISO are worth taking and reports a BEST-of, which is
# right for a minimum wall time; this one asks what fraction of a step each leg
# is and reports a MEDIAN of five, which is right for a share -- and upstream's
# request says so explicitly, their own 1.36-1.59x on one loop having been
# unresolvable against a 5% end-to-end scatter.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/performance/NewtonStepProfile.cpp")
	# Where a session's resolve spends its time, leg by leg, against the file
	# restart: MANTA-EQUILIBRIUM-PLAN.md section 4.1.
	add_executable(SessionCost "performance/SessionCost.cpp")
	target_include_directories(SessionCost PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(SessionCost PRIVATE ${MEQ_TEST_CORE})

	# What a given distribution's pressure table costs, and its error:
	# ANISOTROPY-PLAN.md AN-7b.
	add_executable(DistributionTableScaling "performance/DistributionTableScaling.cpp")
	target_include_directories(DistributionTableScaling PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(DistributionTableScaling PRIVATE ${MEQ_TEST_CORE})

	add_executable(NewtonStepProfile "performance/NewtonStepProfile.cpp")
	target_include_directories(NewtonStepProfile PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(NewtonStepProfile PRIVATE ${MEQ_TEST_CORE})

	find_package(OpenMP QUIET COMPONENTS CXX)
	if(TARGET OpenMP::OpenMP_CXX)
		target_link_libraries(NewtonStepProfile PRIVATE OpenMP::OpenMP_CXX)
	endif()
endif()

# ---------------------------------------------------------------------------
# The driver, end to end. Everything above calls the library directly; this is
# the only test that goes through a config file and out to files, which is the
# path a user takes.
# ---------------------------------------------------------------------------

if(TARGET meq AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/DriverAcceptance.cpp")
	add_executable(DriverAcceptance "convergence/DriverAcceptance.cpp")
	target_include_directories(DriverAcceptance PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(DriverAcceptance PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)

	# Passed rather than guessed. A test that assumed "../meq" would keep
	# passing while running nothing at all under a different generator.
	target_compile_definitions(DriverAcceptance PRIVATE
		MEQ_DRIVER_PATH="$<TARGET_FILE:meq>"
		# And the wrapper beside it. Not a target -- file(GENERATE) writes a
		# script, so there is no $<TARGET_FILE:> for it -- but the path is
		# fixed by the same file(GENERATE) call in the top-level CMakeLists.
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")

	# Five ctests. Each writes into its own output/<ctest>/, so two never
	# share a file, and makes its own meq-run meshes there on its first run.
	# GF1's fold, two GF1 solves at L1 k = 3, is about half the binary alone.
	# The q-driven example is run once and read by two cases
	# (qDrivenExampleRan()), and the shipped adaptive run once for two
	# (shippedAdaptiveRun(), in the catch-all), so each pair stays in one
	# part.
	set(MEQ_SPLIT_DriverAcceptanceFold theDriverRefusesAnAnswerPastTheElementFold)
	set(MEQ_SPLIT_DriverAcceptanceQDriven
		aQDrivenRunConvergesOnTheFollowingTau
		theDriverSolvesForTheToroidalField
		theQDrivenRunReportsTheSafetyFactorItReached
		aQDrivenRunWhoseOuterLoopFailsExitsTwo)
	set(MEQ_SPLIT_DriverAcceptanceMirror
		aSymmetricMirrorIsMeshedAsItsOwnImage
		theFileSaysWhatEachElementIsMadeOf
		everyAdaptiveFrameSaysWhatEachElementIsMadeOf
		theHostsDefaultTauFollowsTheReaction)
	set(MEQ_SPLIT_DriverAcceptanceMachines
		theProfileScaleCrossesThePicardPreStage
		theDriverSolvesADivertedTokamak
		theDriverMeshesTheMachineItSolves
		aSaddleAbovePsiBndIsReported
		theDriverSolvesACoilSubtractedMachine
		theDriverSolvesACoilSubtractedLimitedMachine
		theFilamentStackMovesTowardsTheRectangleItDivides
		theColdStartFindsTheAxisWithoutTheRetryRung
		theTcvShapedSolvesFromColdOnThreeNearbyMeshes
		theSymmetricMeshOfMastKeepsItsVacuum)
	meq_add_split_test(DriverAcceptance GROUPS DriverAcceptanceFold DriverAcceptanceQDriven
		DriverAcceptanceMirror DriverAcceptanceMachines)
else()
	message(STATUS "meq: DriverAcceptance not registered (needs MEQ_BUILD_APP=ON)")
endif()

# InverseSolve is IV-3's acceptance (INVERSE-AND-RECONSTRUCTION-PLAN.md section
# 9): the DIII-D machine solved forward through the library, isoflux targets
# read off its own separatrix, four coil currents perturbed and made unknowns,
# and the currents asserted to come back. It drives the LIBRARY, not the
# binary -- the driver has no inverse path until IV-5 -- and needs meq-run only
# to make the machine's mesh, which is a build product of the file.
if(TARGET meq AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/InverseSolve.cpp")
	add_executable(InverseSolve "convergence/InverseSolve.cpp")
	target_include_directories(InverseSolve PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(InverseSolve PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(InverseSolve PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	add_test(NAME InverseSolve COMMAND InverseSolve)
	set_tests_properties(InverseSolve PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
else()
	message(STATUS "meq: InverseSolve not registered (needs MEQ_BUILD_APP=ON)")
endif()

# MachineFixedBoundary runs the SHIPPED examples/fixed-*.toml through the
# shipped binary, so it needs the driver's path, as DriverAcceptance does.
#
# IT IS A DRIVER TEST ON PURPOSE. What rots about an example is the FILE -- a
# key renamed, a default moved, a table's path -- and a library-level fixture
# would re-implement the curved path and then notice none of that.
# DeviceParity runs the SHIPPED nonlinear examples under --device cpu and again
# under --device debug and asserts the printed answers AND the Newton counts
# agree. It needs the driver and no GPU: the debug backend is device memory
# semantics with host arithmetic, which is where every defect it guards lived.
#
# IT IS SLOW BY THE STANDARDS OF THIS SUITE -- 387 s measured, against the
# lint's 350 and FreeBoundaryCoupling's 1000 -- and that is the price of the
# only check that can see M-187's class of defect, a right answer reached with
# four times the work. It has found four in three runs (M-211, M-213, M-214)
# on a path where the host suite is green. DEVICE-PLAN.md section 4, stage 4.
#
# IT WAS RED on machine-f-diiid for exactly as long as M-214 stood, and went
# green when upstream fixed it. The failure message still carries that case's
# one-key control, because the next defect of the same family will present the
# same way and the control is what names it.
if(TARGET meq AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/DeviceParity.cpp")
	add_executable(DeviceParity "convergence/DeviceParity.cpp")
	target_include_directories(DeviceParity PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(DeviceParity PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(DeviceParity PRIVATE
		MEQ_DRIVER_PATH="$<TARGET_FILE:meq>")
	add_test(NAME DeviceParity COMMAND DeviceParity)
	set_tests_properties(DeviceParity PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
else()
	message(STATUS "meq: DeviceParity not registered (needs MEQ_BUILD_APP=ON)")
endif()

if(TARGET meq AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/MachineFixedBoundary.cpp")
	add_executable(MachineFixedBoundary "convergence/MachineFixedBoundary.cpp")
	target_include_directories(MachineFixedBoundary PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(MachineFixedBoundary PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(MachineFixedBoundary PRIVATE
		MEQ_DRIVER_PATH="$<TARGET_FILE:meq>")
	add_test(NAME MachineFixedBoundary COMMAND MachineFixedBoundary)
	set_tests_properties(MachineFixedBoundary PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
else()
	message(STATUS "meq: MachineFixedBoundary not registered (needs MEQ_BUILD_APP=ON)")
endif()

# OutputConversion runs the shipped meq and meq-convert: the .nc is the default
# output, the formats are made from it byte for byte, and it is the restart.
if(TARGET meq AND TARGET meq-convert
   AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/OutputConversion.cpp")
	add_executable(OutputConversion "convergence/OutputConversion.cpp")
	target_include_directories(OutputConversion PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(OutputConversion PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(OutputConversion PRIVATE
		MEQ_DRIVER_PATH="$<TARGET_FILE:meq>"
		MEQ_CONVERT_PATH="$<TARGET_FILE:meq-convert>")
	add_test(NAME OutputConversion COMMAND OutputConversion)
	set_tests_properties(OutputConversion PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
else()
	message(STATUS "meq: OutputConversion not registered (needs MEQ_BUILD_APP=ON)")
endif()

# GeqSourceComparison evaluates meq::RotatingSource at an exported geq state and
# compares against geq's own current density. It is the only check in the tree
# of MEQ's rotating source against an INDEPENDENT implementation of eq (136).
#
# IT NEEDS NEITHER THE DRIVER NOR A MESH NOR PYTHON, so it builds anywhere
# meq_core does -- including a configuration without MFEM, since
# meq::RotatingSource is MFEM-free by the same rule meq::Profiles and
# meq::Source are. What it compares against, geq's point sets, is geq's answer
# and is regenerated rather than committed: that needs ../geq, ../freegs4e and
# the benchmark venv, takes seconds, and the test names the command when the
# files are absent. CI has none of them and excludes it by name.
list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/RotatingSource.cpp" _rotating_index)
if(TARGET meq_core AND NOT _rotating_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/GeqSourceComparison.cpp")
	add_executable(GeqSourceComparison "convergence/GeqSourceComparison.cpp")
	target_include_directories(GeqSourceComparison PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(GeqSourceComparison PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)

	add_test(NAME GeqSourceComparison COMMAND GeqSourceComparison)
	set_tests_properties(GeqSourceComparison PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
else()
	message(STATUS "meq: GeqSourceComparison not registered")
endif()

# VacuumMirror is MR-3: geq's mirror coils, no plasma, the
# half-disc from tools/mesh/halfdisc.py and the exterior coupling live, against
# meq::coilPsi() at a rate and against geq's own vacuum field.
#
# IT MAKES ITS MESH, as InverseSolve does through meq-run: the geometry is a
# build product of halfdisc.py's command line, written once in the test, so it
# needs python3 with gmsh at test time. The mesh goes to the build tree, as
# everything a test writes does.
list(FIND MEQ_CORE_SOURCES_PRESENT "src/meq/GradShafranov.cpp" _solver_index)
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/VacuumMirror.cpp")
	add_executable(VacuumMirror "convergence/VacuumMirror.cpp")
	target_include_directories(VacuumMirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(VacuumMirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(VacuumMirror PRIVATE
		MEQ_HALFDISC_PATH="${CMAKE_SOURCE_DIR}/tools/mesh/halfdisc.py"
		MEQ_TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}")
	add_test(NAME VacuumMirror COMMAND VacuumMirror)
	set_tests_properties(VacuumMirror PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
else()
	message(STATUS "meq: VacuumMirror not registered")
endif()

# PY-5: a mirror's transport geometry on its open field lines -- VacuumMirror's
# machine against meq::coilPsi()'s field traced by an ODE, the status codes on
# exact fields, and mirror-rotating through meq::Run under h and k. Its own
# mesh stem; halfdisc.py as VacuumMirror runs it.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/MirrorGeometry.cpp")
	add_executable(MirrorGeometry "convergence/MirrorGeometry.cpp")
	target_include_directories(MirrorGeometry PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(MirrorGeometry PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(MirrorGeometry PRIVATE
		MEQ_HALFDISC_PATH="${CMAKE_SOURCE_DIR}/tools/mesh/halfdisc.py"
		MEQ_TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}")
	# The driver suite runs examples/mirror-rotating.toml through meq::Run on
	# meq-run's mesh, so it is compiled in where the wrapper is built.
	if(TARGET meq)
		target_compile_definitions(MirrorGeometry PRIVATE
			MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	endif()
	# The driver suite, mirror-rotating solved under h and k, as
	# MirrorGeometryDriver, and its lines' one well as MirrorGeometryWells;
	# the exact fields' suites as MirrorGeometry.
	set(MEQ_SPLIT_MirrorGeometryDriver driver)
	set(MEQ_SPLIT_MirrorGeometryWells wells)
	meq_add_split_test(MirrorGeometry GROUPS MirrorGeometryDriver MirrorGeometryWells)
endif()

# GF1Mirror: GF1 (tools/geq-benchmark/cases/gf1) through meq::Run, a
# session's warm resolve in the midplane gauge, and instruments run by name.
# Its own mesh, made by meq-run, so it is compiled where the wrapper is
# built; python3 with gmsh at test time.
if(TARGET meq_core AND TARGET meq AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/GF1Mirror.cpp")
	add_executable(GF1Mirror "convergence/GF1Mirror.cpp")
	target_include_directories(GF1Mirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(GF1Mirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(GF1Mirror PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	add_test(NAME GF1Mirror COMMAND GF1Mirror)
	set_tests_properties(GF1Mirror PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# ClosureMirror: a kinetic closure from the file (tools/geq-benchmark/cases/
# closure): what its run writes and warns of, a part each. Its own meshes, made by meq-run.
if(TARGET meq_core AND TARGET meq AND TARGET meq-convert AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/ClosureMirror.cpp")
	add_executable(ClosureMirror "convergence/ClosureMirror.cpp")
	target_include_directories(ClosureMirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(ClosureMirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(ClosureMirror PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run"
		MEQ_CONVERT_PATH="$<TARGET_FILE:meq-convert>")
	set(MEQ_SPLIT_ClosureMirrorLines theClosuresLinesAreItsFields)
	set(MEQ_SPLIT_ClosureMirrorPrescribed aPrescribedDeltasLinesAreItsFields)
	meq_add_split_test(ClosureMirror GROUPS ClosureMirrorLines ClosureMirrorPrescribed)
endif()

# SizedMirror: MESH-SIZING-PLAN.md, the mesh sized from the source meets its
# target on two of geq's race cases, through meq-run and meq::Run.
if(TARGET meq_core AND TARGET meq AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/SizedMirror.cpp")
	add_executable(SizedMirror "convergence/SizedMirror.cpp")
	target_include_directories(SizedMirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(SizedMirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(SizedMirror PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	add_dependencies(SizedMirror meq)
	add_test(NAME SizedMirror COMMAND SizedMirror)
	set_tests_properties(SizedMirror PROPERTIES ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# MirrorLabelExtension: SMOOTH-LABEL-EXTENSION-PLAN.md SL-1, gf1-jump's
# inner label at the extension's rate through meq::Run, on meq-run's meshes.
if(TARGET meq_core AND TARGET meq AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/MirrorLabelExtension.cpp")
	add_executable(MirrorLabelExtension "convergence/MirrorLabelExtension.cpp")
	target_include_directories(MirrorLabelExtension PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(MirrorLabelExtension PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(MirrorLabelExtension PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	# One enabled case a part, each on its own meq-run meshes; the studies
	# are disabled and named by none.
	set(MEQ_SPLIT_MirrorLabelExtensionTable aTableHandedInIsExtendedAndItsResponseIsTheResolvesDifferenced)
	meq_add_split_test(MirrorLabelExtension GROUPS MirrorLabelExtensionTable)
endif()

# AdaptiveLabelLines: ADAPTIVE-SESSION-PLAN.md AS-1, the adaptive loop's label
# term on gf1-jump through meq::Run, on meq-run's meshes.
if(TARGET meq_core AND TARGET meq AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/AdaptiveLabelLines.cpp")
	add_executable(AdaptiveLabelLines "convergence/AdaptiveLabelLines.cpp")
	target_include_directories(AdaptiveLabelLines PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(AdaptiveLabelLines PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(AdaptiveLabelLines PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	add_test(NAME AdaptiveLabelLines COMMAND AdaptiveLabelLines)
	set_tests_properties(AdaptiveLabelLines PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# AdaptiveTarget: ADAPTIVE-SESSION-PLAN.md AS-2, the adaptive loop stopping on
# [accuracy] Target on gf1-jump through meq::Run, its served slots judged.
if(TARGET meq_core AND TARGET meq AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/AdaptiveTarget.cpp")
	add_executable(AdaptiveTarget "convergence/AdaptiveTarget.cpp")
	target_include_directories(AdaptiveTarget PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(AdaptiveTarget PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(AdaptiveTarget PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	# The session's adapt as AdaptiveTargetSession, the loop's runs as
	# AdaptiveTarget: each solves the judge.
	set(MEQ_SPLIT_AdaptiveTargetSession aSessionAdaptsAtItsTargetAndMeetsIt)
	meq_add_split_test(AdaptiveTarget GROUPS AdaptiveTargetSession)
endif()

# MirrorInverseBand is INVERSE-EQUILIBRIUM-PLAN.md IE-1: a shipped mirror's
# band as a field-aligned inverse equilibrium through meq::Run::inverseBand(),
# on meq-run's meshes.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/MirrorInverseBand.cpp")
	add_executable(MirrorInverseBand "convergence/MirrorInverseBand.cpp")
	target_include_directories(MirrorInverseBand PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(MirrorInverseBand PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(MirrorInverseBand PRIVATE
		MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
	add_test(NAME MirrorInverseBand COMMAND MirrorInverseBand)
	set_tests_properties(MirrorInverseBand PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# RotatingMirror is MR-4: VacuumMirror's machine with the
# rotating plasma in it, both labels pinned at points and the box support, on
# geq's problem from tools/geq-benchmark/reference/rotating. It shares
# VacuumMirror's machine through convergence/MirrorMachine.hpp, and so its
# needs: python3 with gmsh at test time, the mesh into the build tree.
#
# ONE BINARY, TWO TESTS, by Boost suite: RotatingMirror is the solve's
# acceptance (MR-4b) and RotatingMirrorResolution the study (MR-4c, and MR-4d
# against geq's untracked answer, which export_rotating.py writes). The study
# is most of the cost, and the split lets ctest -j run the two side by side;
# ANISOTROPY-PLAN.md AN-3a: a position Delta on the rotating mirror with the
# packs meshed. RotatingMirror's machine, MirrorMachine.hpp's meshes, its own
# stem; halfdisc.py as RotatingMirror runs it.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/AnisotropicMirror.cpp")
	add_executable(AnisotropicMirror "convergence/AnisotropicMirror.cpp")
	target_include_directories(AnisotropicMirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(AnisotropicMirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(AnisotropicMirror PRIVATE
		MEQ_HALFDISC_PATH="${CMAKE_SOURCE_DIR}/tools/mesh/halfdisc.py"
		MEQ_TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}")
	add_test(NAME AnisotropicMirror COMMAND AnisotropicMirror)
	set_tests_properties(AnisotropicMirror PROPERTIES ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# PressureMirror is ANISOTROPY-PLAN.md AN-7c on the free-boundary rotating
# mirror: what a kinetic code hands over, against the rotating source and against
# a bi-Maxwellian's closed form. RotatingMirror's machine, its own mesh stem.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/PressureMirror.cpp")
	add_executable(PressureMirror "convergence/PressureMirror.cpp")
	target_include_directories(PressureMirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(PressureMirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	# Its meshes go into the working directory, one per ctest.
	target_compile_definitions(PressureMirror PRIVATE
		MEQ_HALFDISC_PATH="${CMAKE_SOURCE_DIR}/tools/mesh/halfdisc.py"
		MEQ_TEST_OUTPUT_DIR=".")
	# Each part's solves share nothing; the packs meshed and subtracted, to
	# level 2, are the longest.
	set(MEQ_SPLIT_PressureMirrorSubtracted theSubtractedMirrorIsTheMeshedOne)
	set(MEQ_SPLIT_PressureMirrorCells
		theMaxwelliansOnCellsAreTheWholeOnes
		aBiMaxwellianOnCellsIsItsClosedForm)
	meq_add_split_test(PressureMirror GROUPS PressureMirrorSubtracted PressureMirrorCells)
endif()

# ContentDrivenMirror is MC-7 (MANTA-EQUILIBRIUM-PLAN.md section 8.5): the
# content-driven solve on RotatingMirror's machine, its own mesh stem.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/ContentDrivenMirror.cpp")
	add_executable(ContentDrivenMirror "convergence/ContentDrivenMirror.cpp")
	target_include_directories(ContentDrivenMirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(ContentDrivenMirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(ContentDrivenMirror PRIVATE
		MEQ_HALFDISC_PATH="${CMAKE_SOURCE_DIR}/tools/mesh/halfdisc.py"
		MEQ_TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}")
	add_test(NAME ContentDrivenMirror COMMAND ContentDrivenMirror)
	set_tests_properties(ContentDrivenMirror PROPERTIES ENVIRONMENT "MKL_NUM_THREADS=1")
endif()

# each makes its own mesh files, so they do not race.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/RotatingMirror.cpp")
	add_executable(RotatingMirror "convergence/RotatingMirror.cpp")
	target_include_directories(RotatingMirror PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(RotatingMirror PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	# Its meshes go into the working directory, output/<ctest>/, since the
	# border suite runs as two ctests on one stem and a mesh per process
	# written to one path by both would race.
	target_compile_definitions(RotatingMirror PRIVATE
		MEQ_HALFDISC_PATH="${CMAKE_SOURCE_DIR}/tools/mesh/halfdisc.py"
		MEQ_TEST_OUTPUT_DIR=".")
	add_test(NAME RotatingMirror COMMAND RotatingMirror --run_test=solve)
	add_test(NAME RotatingMirrorResolution COMMAND RotatingMirror --run_test=resolution)
	# The midplane gauge on the same machine -- the
	# one equilibrium in both gauges, geq's in the midplane gauge, and the
	# three-species case at M = 6 the fixed radius cannot pose. Its own suite
	# and its own mesh stem, so it runs beside the resolution study.
	add_test(NAME RotatingMirrorMidplane COMMAND RotatingMirror --run_test=midplane)
	# And on a FIXED curve, the vacuum's crossing: Newton quadratic, why the
	# frozen table was not, three species at M = 6, the true-midplane
	# densities relabelled off the answer posing the same plasma, and the
	# coarsest mesh's three-species ceiling as constant tau's local fold.
	add_test(NAME RotatingMirrorVacuumGauge COMMAND RotatingMirror --run_test=vacuum_gauge)
	# The same gauge with its crossings as border unknowns of the Newton --
	# GradShafranovSolver::setMidplaneGaugeKnots() -- against the frozen
	# refresh; its agreement with geq is RotatingMirrorMidplane's, the same
	# solve at the default 32 knots. Its own suite and mesh stem, so it runs
	# beside the rest.
	# Two ctests: the following tau's cases and the border columns against
	# their differences as RotatingMirrorBorderFollowing, the rest of the suite,
	# which has no disabled case, as RotatingMirrorBorder.
	set(MEQ_SPLIT_RotatingMirrorBorderFollowing
		aTauThatFollowsTheReactionLiftsTheElementFoldAndIsQuadratic
		aTauThatFollowsTheReactionOnTheCutRuleIsQuadratic
		theReconstructionsTangentCarriesTheFollowingTauOnTheCutRule
		eachBorderColumnIsTheResidualsDerivativeOnTheFixedRule
		eachBorderColumnIsTheResidualsDerivativeOnTheCutRule)
	meq_add_split_test(RotatingMirror NAME RotatingMirrorBorder SUITE border
		GROUPS RotatingMirrorBorderFollowing)
	# The bordered gauge's route from the vacuum through the held table,
	# against the starts it replaces, and the outer loop on the curve.
	add_test(NAME RotatingMirrorRoute COMMAND RotatingMirror --run_test=route)
	# ANISOTROPY-PLAN.md AN-5: MR-4d's matrix with AN-4's Delta in both codes,
	# against geq's untracked answer, which export_anisotropic.py writes.
	add_test(NAME RotatingMirrorAnisotropic COMMAND RotatingMirror --run_test=anisotropic)
	# The bordered midplane gauge under a prescribed Delta: its rows against
	# their own derivatives, the solve quadratic, Delta = 0 the isotropic
	# gauge.
	add_test(NAME RotatingMirrorAnisotropicMidplane COMMAND RotatingMirror --run_test=anisotropic_midplane)
	# AN-6e: a mirrorfp closure, geq's tables in both codes.
	add_test(NAME RotatingMirrorClosure COMMAND RotatingMirror --run_test=closure)
	set_tests_properties(RotatingMirror RotatingMirrorResolution RotatingMirrorMidplane
		RotatingMirrorVacuumGauge RotatingMirrorRoute
		RotatingMirrorAnisotropic RotatingMirrorAnisotropicMidplane RotatingMirrorClosure PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
	# MR-5's acceptance: examples/mirror-rotating.toml through the shipped
	# binary, against the library on geq's problem. It needs the driver and its
	# wrapper, so the suite is compiled in only where both are built -- the
	# paths are passed rather than guessed, DriverAcceptance's reason.
	if(TARGET meq)
		target_compile_definitions(RotatingMirror PRIVATE
			MEQ_DRIVER_PATH="$<TARGET_FILE:meq>"
			MEQ_RUN_PATH="${CMAKE_BINARY_DIR}/meq-run")
		add_test(NAME RotatingMirrorDriver COMMAND RotatingMirror --run_test=driver)
		# The estimator judged on the same file run adaptively, against MR-4c's
		# reference through the binary; and the file under --device cuda against
		# the host, skipped loudly without a card. Their own ctests and their
		# own generated meshes, so all three run side by side.
		add_test(NAME RotatingMirrorAdaptive COMMAND RotatingMirror --run_test=adaptive)
		add_test(NAME RotatingMirrorDevice COMMAND RotatingMirror --run_test=device)
		set_tests_properties(RotatingMirrorDriver RotatingMirrorAdaptive
			RotatingMirrorDevice PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1")
	endif()
else()
	message(STATUS "meq: RotatingMirror not registered")
endif()

# ElementRegions is ER-0: what each element is made
# of, by the solver's own support test at its own points. It meshes geq's
# mirror four ways through convergence/MirrorMachine.hpp, so it has that
# header's needs -- python3 with gmsh at test time, the meshes into the build
# tree -- and, where the driver is built, measures AlignConductors through the
# driver's own --mesh-command.
if(TARGET meq_core AND NOT _solver_index EQUAL -1
		AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/convergence/ElementRegions.cpp")
	add_executable(ElementRegions "convergence/ElementRegions.cpp")
	target_include_directories(ElementRegions PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}")
	target_link_libraries(ElementRegions PRIVATE
		${MEQ_TEST_CORE}
		Boost::unit_test_framework)
	target_compile_definitions(ElementRegions PRIVATE
		MEQ_HALFDISC_PATH="${CMAKE_SOURCE_DIR}/tools/mesh/halfdisc.py"
		MEQ_TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}")
	if(TARGET meq)
		target_compile_definitions(ElementRegions PRIVATE
			MEQ_DRIVER_PATH="$<TARGET_FILE:meq>")
	endif()
	add_test(NAME ElementRegions COMMAND ElementRegions)
	set_tests_properties(ElementRegions PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1")
else()
	message(STATUS "meq: ElementRegions not registered")
endif()

# ---------------------------------------------------------------------------
# naming -- the identifier convention, enforced
# ---------------------------------------------------------------------------

# The house convention (UpperCamelCase types and enum values, lowerCamelCase
# functions, methods, variables, parameters and members) is written down in
# ../.clang-tidy as readability-identifier-naming options. This test is what
# makes it more than a document.
#
# clang-tidy is deliberately NOT wired into CMAKE_CXX_CLANG_TIDY: that would run
# it on every compile, and it is an opt-in check rather than something to pay
# for on every build.
find_program(CLANG_TIDY_EXE NAMES clang-tidy)
mark_as_advanced(CLANG_TIDY_EXE)

if(NOT CLANG_TIDY_EXE)
	message(STATUS "meq: clang-tidy not found, naming test not registered")
elseif(NOT MEQ_CORE_SOURCES_PRESENT)
	message(STATUS "meq: no ported sources yet, naming test not registered")
else()
	# clang-tidy reads the flags for each file out of the compile database
	# that CMAKE_EXPORT_COMPILE_COMMANDS writes into the build tree, which is
	# also what limits the check to the ported code: the compile database
	# contains exactly what some target compiles, and the list below is
	# meq_core's. The run, src/meq/Run.cpp, is in it and is checked;
	# apps/meq.cpp, the command line over it, is not in the list and is not.
	# attic/ used to be excluded here permanently; it was removed 2026-09-07.
	#
	# HeaderFilterRegex in ../.clang-tidy is what pulls src/meq/*.hpp into the
	# check: a header is not a translation unit, so GradShafranov.hpp is seen
	# only because GradShafranov.cpp includes it.
	#
	# AND A SOURCE A DEVICE COMPILER OWNS IS SKIPPED, BECAUSE clang-tidy CANNOT
	# PARSE IT. The compile database is also what defeats it: a CUDA or HIP
	# entry carries nvcc's flags, which clang rejects as unknown arguments
	# before it reads a line of MEQ. The result is sixteen
	# clang-diagnostic-errors and a check that has run on nothing, reported as
	# a failure -- which is the right report and the wrong test. CMakeLists.txt
	# fills MEQ_CORE_SOURCES_DEVICE_LANGUAGE only when a device language was
	# enabled, so on a host build all five ARE checked. The convention
	# still applies to them; what is missing is an instrument, and the cost is
	# recorded here rather than hidden by an exclusion with no comment.
	set(_naming_sources "")
	foreach(_source IN LISTS MEQ_CORE_SOURCES_PRESENT)
		list(FIND MEQ_CORE_SOURCES_DEVICE_LANGUAGE "${_source}" _is_device)
		if(_is_device EQUAL -1)
			list(APPEND _naming_sources "${CMAKE_SOURCE_DIR}/${_source}")
		endif()
	endforeach()

	# --warnings-as-errors is what makes this a test rather than a report:
	# clang-tidy exits 0 while printing complaints otherwise. Only the naming
	# check is promoted, so a compiler warning from some header does not fail
	# the run -- though a compile *error* still does, which is what should
	# happen, since a file that does not parse has not been checked.
	#
	# ONE TEST PER TRANSLATION UNIT, naming.<file>, all labelled `naming`, so
	# ctest schedules them across its slots: one clang-tidy over every file
	# runs them one after another, about thirty minutes, where the slowest
	# file alone (Run.cpp) takes about ninety seconds -- the time is MFEM's
	# headers parsed once per translation unit either way. `ctest -L naming`
	# runs the check entire. A violation in a header fails every translation
	# unit that includes it, which names the same defect more than once and
	# changes no verdict.
	foreach(_source IN LISTS _naming_sources)
		get_filename_component(_naming_stem "${_source}" NAME_WE)
		add_test(NAME naming.${_naming_stem}
			COMMAND "${CLANG_TIDY_EXE}"
				-p "${CMAKE_BINARY_DIR}"
				"--config-file=${CMAKE_SOURCE_DIR}/.clang-tidy"
				--quiet
				--warnings-as-errors=readability-identifier-naming
				"${_source}")
		set_tests_properties(naming.${_naming_stem} PROPERTIES LABELS naming)
	endforeach()
endif()

# ---------------------------------------------------------------------------
# MfemFreeIncludes -- the MFEM-free half stays free of MFEM
# ---------------------------------------------------------------------------
#
# CI builds only the half of meq that does not need MFEM (CMakeLists.txt,
# MEQ_CORE_SOURCES_NEEDING_MFEM, and .github/workflows/ci.yml). Every tree here
# has MFEM, so a file of that half that reaches mfem.hpp through some meq header
# compiles here and breaks there, and nothing local says so.
# cmake/CheckMfemFree.cmake preprocesses each file of the half -- meq_core's
# sources that are not on that list, and the unit tests of those units -- with
# its own compile command and fails on the first MFEM header it opens, naming
# the chain of includes that led there. Preprocessing only: about ten seconds.
if(MEQ_CORE_SOURCES_PRESENT AND CMAKE_EXPORT_COMPILE_COMMANDS)
	set(_mfem_free "")
	foreach(_source IN LISTS MEQ_CORE_SOURCES_PRESENT)
		list(FIND MEQ_CORE_SOURCES_NEEDING_MFEM "${_source}" _needs_mfem)
		if(_needs_mfem EQUAL -1)
			string(APPEND _mfem_free "${PROJECT_SOURCE_DIR}/${_source}\n")
			get_filename_component(_unit "${_source}" NAME_WE)
			if(TARGET ${_unit}Tests)
				string(APPEND _mfem_free "${CMAKE_CURRENT_SOURCE_DIR}/unit/${_unit}Tests.cpp\n")
			endif()
		endif()
	endforeach()
	file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/mfem-free-sources.txt" "${_mfem_free}")
	add_test(NAME MfemFreeIncludes
		COMMAND "${CMAKE_COMMAND}"
			"-DCOMPILE_COMMANDS=${PROJECT_BINARY_DIR}/compile_commands.json"
			"-DLIST=${CMAKE_CURRENT_BINARY_DIR}/mfem-free-sources.txt"
			-P "${PROJECT_SOURCE_DIR}/cmake/CheckMfemFree.cmake")
	unset(_mfem_free)
	unset(_needs_mfem)
	unset(_unit)
endif()

# ---------------------------------------------------------------------------
# PythonDriverParity, PythonProfiles, PythonResolve, PythonResults,
# PythonBandTable and PythonSession -- the Python module (PY-1 to PY-4, PY-6's
# band tables, and MC-4's session)
# ---------------------------------------------------------------------------
#
# pytest under the interpreter the module was built for, with this build's
# package first on the path, the binary and the wrapper passed rather than
# guessed, and bytecode and pytest's cache kept out of the source tree.
if(TARGET _meq)
	add_test(NAME PythonDriverParity
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_driver_parity.py")
	# PythonProfiles: species profiles as arrays (PY-2), through the module.
	add_test(NAME PythonProfiles
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_profiles.py")
	# PythonResolve: an Equilibrium solved again as its profiles change (PY-3).
	add_test(NAME PythonResolve
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_resolve.py")
	# PythonResults: the solved state in memory, under the .nc's names (PY-4).
	add_test(NAME PythonResults
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_results.py")
	# PythonBandTable: a mirror's band tables on the whole plasma (PY-6, MB-0).
	add_test(NAME PythonBandTable
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_band_table.py")
	# PythonSession: meq.Session, one live run re-solved in memory (MC-4).
	add_test(NAME PythonSession
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_session.py")
	# PythonHeld: a held plasma through meq.Session (AN-7d), HeldSession's
	# module half.
	add_test(NAME PythonHeld
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_held.py")
	# PythonSizedMesh: [mesh.generate] SizeFromSource's mesh under the module
	# (MESH-SIZING-PLAN.md), and the generator's refusals.
	add_test(NAME PythonSizedMesh
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
			"${CMAKE_SOURCE_DIR}/tests/python/test_sized_mesh.py")
	set_tests_properties(PythonDriverParity PythonProfiles PythonResolve PythonResults PythonBandTable PythonSession PythonHeld PythonSizedMesh PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1;PYTHONPATH=${MEQ_PYTHON_ROOT}:${CMAKE_SOURCE_DIR}/tests/python;PYTHONPYCACHEPREFIX=${CMAKE_BINARY_DIR}/pycache;MEQ_SOURCE_DIR=${CMAKE_SOURCE_DIR};MEQ_DRIVER_PATH=$<TARGET_FILE:meq>;MEQ_RUN_PATH=${CMAKE_BINARY_DIR}/meq-run")
	# PythonMantaAdapter: meq.manta, MaNTA's EquilibriumModel over a
	# content-driven session (MC-8, MEQ's half). Its registration case runs
	# where MaNTA's python is on the path -- MEQ_MANTA_PYTHONPATH, a MaNTA
	# build's python/ (../../manta/build/release/python here) -- and skips
	# loudly elsewhere.
	set(MEQ_MANTA_PYTHONPATH "" CACHE PATH
		"A MaNTA build's python/ directory, for PythonMantaAdapter's registration case; empty skips it")
	set(_meq_manta_path "")
	if(MEQ_MANTA_PYTHONPATH)
		set(_meq_manta_path ":${MEQ_MANTA_PYTHONPATH}")
	endif()
	# Its cases on the small fixture here, in three ctests split by the
	# module fixtures they take, so none is built twice: the cases on the
	# solved session (`coupled`, and `lined` over it) as
	# PythonMantaAdapterCoupled; the adaptive section's (`adaptive_dir`,
	# `adapting`) as PythonMantaAdapterAdaptive; and every other case, built
	# without a solve, as PythonMantaAdapter, which deselects the others by
	# node id, so a case added later runs there. --rootdir fixes the node
	# ids --deselect reads. MaNTA's first GF1 solve by continuation, the
	# file's `long` case, as PythonMantaAdapterGF1.
	set(_manta_file "${CMAKE_SOURCE_DIR}/tests/python/test_manta_adapter.py")
	set(_manta_pytest "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -rs -p no:cacheprovider
		"--rootdir=${CMAKE_SOURCE_DIR}/tests/python")
	set(_manta_PythonMantaAdapterCoupled
		test_each_solve_is_timed_by_leg
		test_the_adapter_is_a_fresh_session
		test_the_moment_order_is_chosen_where_its_error_lands
		test_meq_s_configuration_inline_is_its_toml_s
		test_the_geometry_is_the_lines
		test_geometry_and_the_response_at_every_set_in_one_call
		test_pi_prime_is_pi_differenced
		test_the_response_is_the_solves_differenced
		test_the_held_content_step_reaches_the_exact_steps_answer
		test_a_solve_from_the_last_answer_lays_no_points_at_its_first_residual
		test_a_reset_run_repeats_its_first_run_to_the_bit
		test_a_content_that_is_not_positive_is_refused
		test_the_model_registers_with_manta
		test_the_output_points_are_served_for_their_values_only
		test_the_lengths_x_derivatives_are_the_lines_differenced
		test_v_primes_x_derivative_is_nearer_a_finer_bands_than_its_difference
		test_the_nodes_x_derivatives_are_the_lines_differenced
		test_a_continuation_that_cannot_step_is_refused_by_name
		test_r_mid_is_the_midplane_node
		test_r_midplane_is_the_gauges_crossing
		test_dr_midplane_dx_is_the_lines_differenced
		test_the_densities_are_boltzmann_from_r_midplane)
	# The output-time case alone: its longest, at the cost of opening the
	# `coupled` fixture a second time.
	set(_manta_PythonMantaAdapterOutputTime
		test_an_output_time_solve_leaves_the_next_step_unchanged)
	set(_manta_PythonMantaAdapterAdaptive
		test_probe_the_adaptive_estimates
		test_the_first_solve_adapts_before_it_returns
		test_an_adapt_is_the_same_inputs_on_a_new_mesh_and_a_stale_response_is_refused
		test_an_adapt_at_or_below_the_target_returns_its_answer
		test_a_restart_from_meq_s_nc_resumes_on_the_adapted_mesh_in_no_newton_step
		test_a_restart_on_the_default_band_route_serves_the_session_s_band
		test_a_reset_run_repeats_its_adapts_to_the_bit
		test_manta_adapts_and_restarts_through_the_model)
	set(_manta_parts PythonMantaAdapterCoupled PythonMantaAdapterOutputTime PythonMantaAdapterAdaptive)
	set(_manta_deselect "")
	foreach(_part IN LISTS _manta_parts)
		list(TRANSFORM _manta_${_part} PREPEND "${_manta_file}::" OUTPUT_VARIABLE _ids)
		add_test(NAME ${_part} COMMAND ${_manta_pytest} -m "not long" ${_ids})
		foreach(_case IN LISTS _manta_${_part})
			list(APPEND _manta_deselect --deselect "test_manta_adapter.py::${_case}")
		endforeach()
	endforeach()
	add_test(NAME PythonMantaAdapter
		COMMAND ${_manta_pytest} -m "not long" "${_manta_file}" ${_manta_deselect})
	add_test(NAME PythonMantaAdapterGF1
		COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -rs -p no:cacheprovider -m long "${_manta_file}")
	# PythonMantaGiven: the adapter on a plasma given to it, and the loop a
	# kinetic code closes through it (AN-7f); on GF1 as PythonMantaGivenGF1.
	add_test(NAME PythonMantaGiven
		COMMAND ${_manta_pytest} -s -m "not long" "${CMAKE_SOURCE_DIR}/tests/python/test_manta_given.py")
	add_test(NAME PythonMantaGivenGF1
		COMMAND ${_manta_pytest} -s -m long "${CMAKE_SOURCE_DIR}/tests/python/test_manta_given.py")
	set_tests_properties(PythonMantaAdapter ${_manta_parts} PythonMantaAdapterGF1 PythonMantaGiven PythonMantaGivenGF1 PROPERTIES
		ENVIRONMENT "MKL_NUM_THREADS=1;PYTHONPATH=${MEQ_PYTHON_ROOT}:${CMAKE_SOURCE_DIR}/tests/python${_meq_manta_path};PYTHONPYCACHEPREFIX=${CMAKE_BINARY_DIR}/pycache;MEQ_SOURCE_DIR=${CMAKE_SOURCE_DIR};MEQ_DRIVER_PATH=$<TARGET_FILE:meq>;MEQ_RUN_PATH=${CMAKE_BINARY_DIR}/meq-run")

	# PythonResponse: meq.Session.apply_response(), MC-8's tier-1 response,
	# against the C++ call to the bit (ContentResponse's probe, run by name)
	# and against differenced resolves. MKL_CBWR=COMPATIBLE in both
	# processes: the module carries its own static MKL and the probe the
	# install's shared one, and on GF1 at k = 3 the two part in the last bits
	# (the response 1e-13 apart, d omega/dx 2e-10) unless both take MKL's
	# reproducible code path, where they agree to the bit (MEASUREMENTS.md
	# M-597).
	if(TARGET ContentResponse)
		add_test(NAME PythonResponse
			COMMAND "${MEQ_PYTHON_EXECUTABLE}" -m pytest -q -p no:cacheprovider
				"${CMAKE_SOURCE_DIR}/tests/python/test_response.py")
		set_tests_properties(PythonResponse PROPERTIES
			ENVIRONMENT "MKL_NUM_THREADS=1;MKL_CBWR=COMPATIBLE;PYTHONPATH=${MEQ_PYTHON_ROOT}:${CMAKE_SOURCE_DIR}/tests/python;PYTHONPYCACHEPREFIX=${CMAKE_BINARY_DIR}/pycache;MEQ_SOURCE_DIR=${CMAKE_SOURCE_DIR};MEQ_DRIVER_PATH=$<TARGET_FILE:meq>;MEQ_RUN_PATH=${CMAKE_BINARY_DIR}/meq-run;MEQ_RESPONSE_PROBE=$<TARGET_FILE:ContentResponse>")
	endif()
else()
	message(STATUS "meq: PythonDriverParity not registered (no Python module in this build)")
endif()

# ---------------------------------------------------------------------------
# SharedTestCore -- one copy of MFEM in every test process
# ---------------------------------------------------------------------------
#
# Where meq_core_tests carries libmfem whole, no test executable may define an
# MFEM or meq function the library also defines: cmake/CheckTestLinkage.cmake
# says how that is read off nm. It checks every executable built in this
# directory, registered or not.
if(MEQ_TEST_CORE_CARRIES_MFEM AND CMAKE_NM)
	get_property(_meq_targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
	set(_meq_executables "")
	foreach(_target IN LISTS _meq_targets)
		get_target_property(_type ${_target} TYPE)
		if(_type STREQUAL "EXECUTABLE")
			string(APPEND _meq_executables "$<TARGET_FILE:${_target}>\n")
		endif()
	endforeach()
	file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/test-executables.txt"
		CONTENT "${_meq_executables}")
	add_test(NAME SharedTestCore
		COMMAND "${CMAKE_COMMAND}"
			"-DNM=${CMAKE_NM}"
			"-DCORE=$<TARGET_FILE:meq_core_tests>"
			"-DLIST=${CMAKE_CURRENT_BINARY_DIR}/test-executables.txt"
			-P "${PROJECT_SOURCE_DIR}/cmake/CheckTestLinkage.cmake")
	unset(_meq_targets)
	unset(_meq_executables)
endif()

# ---------------------------------------------------------------------------
# The `long` label: the tests that take a minute or more
# ---------------------------------------------------------------------------
#
# `ctest -LE long` is the fast tier, which CI runs on every push and pull
# request; the full suite, `long` included, runs on pushes to main and
# nightly (.github/workflows/ci.yml). The set is MEASURED, not judged: every
# test that took 60 s or more in a whole double suite run with ctest -j3 and
# OMP_NUM_THREADS=2 on an 8-core workstation, 33 of 217 (the other 184 took
# 60 s or less, 2,270 s of the suite's 12,720). The boundary is wall time, so
# re-measure when a test grows rather than guessing which side it is on; a
# test on the boundary (RotatingMirrorAnisotropic and InverseSolve, 59 s) is
# fast until a run says otherwise. A name not registered in this build is
# skipped.
set(MEQ_LONG_TESTS
	AdaptiveLabelLines AdaptiveTarget AdaptiveTargetSession AnisotropicMirror ContentDrivenMirror
	ContentResponse ContentResponseBand GF1Mirror
	CutBorderJacobian CutRuleMultiArc DeviceParity
	DriverAcceptance DriverAcceptanceFold DriverAcceptanceMachines DriverAcceptanceMirror
	DriverAcceptanceQDriven
	FreeBoundaryCoupling FreeBoundaryCouplingBorders FreeBoundaryCouplingConductors
	HeldSession HeldSessionGF1
	InverseBandFamilyTests LinearisedSolveDevice_debug
	MirrorBoxCutRule MirrorBoxCutRuleLadder MirrorBoxCutRuleSolves MirrorGeometry MirrorGeometryDriver
	MirrorGeometryWells
	MirrorLabelExtension MirrorLabelExtensionTable
	MirrorTableResponse PedestalConvergence
	PlasmaConnectivity PlasmaConnectivityFill PlasmaConnectivityFoldOn_debug PlasmaEdgeConvergence
	PressureCutRule PressureCutRuleLowered PressureCutRuleRaised
	PressureMirror PressureMirrorCells PressureMirrorSubtracted
	PythonMantaAdapterAdaptive PythonMantaAdapterCoupled PythonMantaAdapterGF1 PythonMantaAdapterOutputTime
	PythonMantaGivenGF1
	PythonResponse PythonSession
	QDrivenConsistency
	QDrivenFreeEdge RotatingMirrorAdaptive RotatingMirrorBorder RotatingMirrorBorderFollowing
	RotatingMirrorMidplane RotatingMirrorResolution RotatingMirrorVacuumGauge
	RunSessionAdapt RunSessionContent RunSessionLong
	RunSessionSpare RunSessionThreads
	SafetyFactorShapeDevice_debug SessionSmoothness SurfaceFitConvergence
	TangentConvergenceDevice_debug VacuumMirror)
foreach(_test IN LISTS MEQ_LONG_TESTS)
	if(TEST ${_test})
		set_property(TEST ${_test} APPEND PROPERTY LABELS long)
	endif()
endforeach()

# ---------------------------------------------------------------------------
# Each test's working directory: output/<test>/ in this build tree
# ---------------------------------------------------------------------------
#
# ONE PER TEST, NOT ONE SHARED, because under `ctest -j` two tests writing the
# same name into one directory race: InverseSolve and DriverAcceptance both have
# meq-run generate machine-f-diiid.msh and its stamp into the working directory,
# and a driver run's outputs are named by the configuration's Prefix, not by the
# test. A directory per test makes a test's products its own and says, on
# disk, which test left what. The directory is made at configure time because
# ctest does not make a WORKING_DIRECTORY that is missing.
get_property(_meq_tests DIRECTORY PROPERTY TESTS)
foreach(_test IN LISTS _meq_tests)
	set(_work "${CMAKE_CURRENT_BINARY_DIR}/output/${_test}")
	file(MAKE_DIRECTORY "${_work}")
	set_tests_properties(${_test} PROPERTIES WORKING_DIRECTORY "${_work}")
endforeach()
unset(_meq_tests)
