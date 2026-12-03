#pragma once

/*
 * THE BAND ON A SOLVED FIELD, WITHOUT A RUN: the boundary flux read off a
 * solved potential, and the problem of a band that carries no source. What
 * meq::Run::Impl builds for the run's own band (bandFlux(), bandProblem())
 * shares the first; the second is what a vacuum field's band is, and what
 * tests/convergence/MirrorGeometry.cpp checks the band against a traced coil
 * field with (INVERSE-EQUILIBRIUM-PLAN.md).
 */

#include "meq/InverseBand.hpp"
#include "meq/InverseBandFamily.hpp"

#include <cstddef>
#include <memory>

namespace mfem
{
	class GridFunction;
}

namespace meq
{
	class ConductorField;

	/**
	 * THE BAND'S FOUR SIDES ON A SOLVED FIELD: @a potential (psi~, continuous,
	 * on its own mesh) plus @a conductors' psi_c where given, and the exact
	 * gradient of the two, at a batch of points located once by
	 * meq::PointLocator; the evaluations threaded as the locator's search is
	 * (meq::setupLoopMayThread()). psi~ is evaluated in double arithmetic
	 * from its dofs, at the point itself, in either build (MEASUREMENTS.md
	 * M-589). @a potential and @a conductors must outlive
	 * the callback.
	 * @throws std::runtime_error from the callback for a point off the mesh.
	 */
	BandFlux inverseBandFlux( mfem::GridFunction const &potential, ConductorField const *conductors = nullptr );

	/// LAPACK's LU of the band's Newton matrix, kept (meq::BandDenseSolver):
	/// LAPACK's blocked algorithm on MFEM's LAPACK and BLAS, MKL's on an MKL
	/// build, its column tiles shared over @a threads threads, each BLAS call
	/// sequential on blocks fixed by the matrix's size, so the factors are the
	/// same bits at every thread count (MEASUREMENTS.md M-614).
	std::unique_ptr<BandDenseSolver> lapackDenseSolver( std::size_t threads );

	/// @a options as a solve on a solved field takes them: LAPACK's LU where
	/// no dense solver is given, and the data's precision double's where none
	/// is -- inverseBandFlux() reads psi~ in double from its dofs.
	InverseBandOptions fieldBandOptions( InverseBandOptions options = InverseBandOptions() );

	/**
	 * A BAND WITH NO SOURCE IN IT, psi_N in [ @a alpha, 1 - @a alpha ] of the
	 * labels @a psiInner (psi_N = 0) and @a psiBoundary (1): a vacuum field's.
	 * Its ends are @a ends' polygons (meq::polygonEnd()), whose caps
	 * inverseBandFamily() puts in V.
	 * @throws std::invalid_argument for alpha outside ( 0, 1/2 ), equal labels,
	 *         or ends polygonEnd() refuses.
	 */
	InverseBandProblem sourceFreeBandProblem( BandFlux flux, double psiInner, double psiBoundary, double alpha,
	                                          BandEnds const &ends );
}
