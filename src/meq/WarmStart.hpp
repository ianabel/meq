#ifndef MEQ_WARMSTART_HPP
#define MEQ_WARMSTART_HPP

#include "PointLocator.hpp"

#include "mfem.hpp"

#include <vector>

/*
 * Carrying a solved potential onto a different mesh, at the order it was
 * computed with.
 *
 * THREE RESTART ROUTES, AND THEY ARE NOT THE SAME PROBLEM. docs/running.rst is
 * the user-facing version of this list:
 *
 *   EXACT          same mesh, same degree. Read the stored GridFunction and hand
 *                  it straight to setInitialGuess(). Bitwise resumable, and it
 *                  needs nothing in this file.
 *   FULL ORDER     a different mesh or degree, same code. What this file is.
 *   INTERCHANGE    another code entirely: psi( R, Z ) on a structured grid, read
 *                  back by bilinear interpolation. That is Output.hpp's NetCDF
 *                  file, and it is genuinely the right format for foreign input
 *                  -- no MFEM, no mesh, no agreement about element types.
 *
 * THE THIRD IS NOT A SUBSTITUTE FOR THE SECOND, WHICH IS THE WHOLE ARGUMENT FOR
 * TAKING THE GSLIB DEPENDENCY. Bilinear interpolation on a structured grid is
 * SECOND ORDER however fine the grid is, so restarting a k = 3 solve through it
 * throws away almost everything the previous solve computed. It still converges
 * -- a guess is only a guess -- but "warm" is then doing less work than it
 * looks. Staying inside the finite element representation carries the full
 * k+1. WarmStartConvergence.cpp measures the difference rather than asserting
 * it, which is what justifies the dependency.
 *
 * WHY THIS IS A BATCHED TRANSFER AND NOT AN mfem::Coefficient. The obvious
 * design is a Coefficient that calls FindPoints per evaluation, and it would be
 * unusable: gslib's search amortises a hash and a crystal-router exchange over
 * the whole query, so one point at a time pays all of that per point. So the
 * transfer runs once, over every node of the target space, and the result is an
 * ordinary GridFunction on the target's own mesh -- which
 * GradShafranovSolver::setInitialGuess( GridFunction const & ) already accepts,
 * because a GridFunctionCoefficient over it evaluates on the mesh the solver is
 * actually using.
 *
 * POINTS THE SOURCE MESH DOES NOT COVER ARE COUNTED AND REPORTED. A refined
 * domain can reach beyond the stored one, and on the extension path D_h moves
 * outwards every adaptive cycle by construction. The guess is only a guess, so
 * the fallback need not be clever -- but a restart that silently found no data
 * for most of the domain is a restart that quietly became a cold start, and the
 * iteration count will not obviously say so.
 */

namespace meq
{

	/**
	 * Evaluates a stored field at the nodes of another finite element space.
	 *
	 * Setup is done once per source mesh and is the expensive part, so a caller
	 * transferring several fields from the same mesh -- psi and the two flux
	 * components, say -- should keep one of these rather than build one each
	 * time.
	 */
	class FieldTransfer
	{
		public:
			/// @param sourceMeshIn the mesh the stored field lives on. Borrowed,
			///                     and must outlive this object. Not const because
			///                     FindPointsGSLIB::Setup() is not.
			explicit FieldTransfer( mfem::Mesh &sourceMeshIn );

			~FieldTransfer();

			FieldTransfer( FieldTransfer const & ) = delete;
			FieldTransfer &operator=( FieldTransfer const & ) = delete;

			/**
			 * Fill @a target with @a source evaluated at @a target's nodes.
			 *
			 * @param source    a field on the mesh this was constructed with.
			 * @param fallback  evaluated at any node the source mesh does not
			 *                  cover. The Dirichlet datum is the sensible choice:
			 *                  it is what a cold start would have had there.
			 * @param target    filled. Its space decides where the source is
			 *                  sampled, so it must already be sized.
			 * @return          how many nodes fell outside the source mesh.
			 *
			 * The nodal reading is exact for the Gauss-Legendre L2 spaces MEQ
			 * uses, where a dof IS a point value. It is an interpolation rather
			 * than a projection for anything else, which for a starting guess is
			 * the right trade -- one pass, no mass matrix.
			 */
			int transfer( mfem::GridFunction const &source,
			              mfem::Coefficient &fallback,
			              mfem::GridFunction &target );

			/**
			 * CONTINUE THE SOURCE INTO THE BAND BETWEEN ITS Gamma_h AND Gamma
			 * BY THE EXTENSION ITSELF. A curved run's Gamma_h is inscribed in
			 * Gamma and moves towards it as the mesh refines, so a refined mesh
			 * has nodes the previous one does not cover, every one of them
			 * between the previous Gamma_h and Gamma -- the region the
			 * extension already crosses to write the boundary data. Each such
			 * node p is found on its transfer path: the face of Gamma_h and the
			 * point x on it whose path x -> a( x ) of @a path (the family the
			 * boundary data was transferred along) passes through p. Then
			 *
			 *     psi( p ) = psi_h( x ) + int_x^p grad_bar psi . dl,
			 *
			 * psi_h read AT x on the face's own cell and never beyond it, and
			 * grad_bar psi = R q_h from that cell's flux polynomial along the
			 * path's own segment -- mfem::PathIntegral on mfem::ElementExtension,
			 * the lift the extension takes, with meq::ContourTracer's sign
			 * (C u = -R q). So the warm start's value at p is the boundary
			 * extension evaluated there.
			 *
			 * WHERE Gamma_h ENDS ON FITTED BOUNDARY THE PATHS DO NOT REACH IT.
			 * The paths tile the band between two faces of Gamma_h because the
			 * faces share their vertex's path. A vertex of Gamma_h on ONE face of
			 * it -- where Gamma_h meets the box's own boundary, the axis R = 0 of
			 * a half disc -- has its path chosen by a fan about that face's
			 * normal alone, so it leaves the fitted boundary at an angle, and the
			 * wedge between that path and the fitted boundary's continuation
			 * beyond the vertex is swept by no path. A refined Gamma_h moves into
			 * it, so its points are legitimate. Such a point p takes the END
			 * VERTEX's continuation, along the straight ray from the vertex x0:
			 *
			 *     psi( p ) = psi_h( x0 ) + int_x0^p grad_bar psi . dl,
			 *
			 * on the end face's cell. That is the path rule with its foot held at
			 * the end of the face -- on the end path itself the two coincide --
			 * so its error is the band's: psi_h's at a point of its cell, plus
			 * delta times the cell's flux polynomial extrapolated over delta, with
			 * delta = | p - x0 | no longer than the band is wide there.
			 *
			 * A POINT ON NO PATH AND IN NO END'S WEDGE INSIDE Gamma IS A DEFECT: it
			 * is not between the previous Gamma_h and Gamma, so something upstream
			 * is wrong. It throws std::runtime_error naming the node.
			 *
			 * @param flux     q_h on the source mesh, MEQ's sign
			 *                 (GradShafranovSolver::flux()). Borrowed; null turns
			 *                 the continuation off, and uncovered nodes take the
			 *                 snap or the fallback as before.
			 * @param path     the transfer path family, built on the source mesh
			 *                 as the run built its own. Borrowed.
			 * @param gammaH   the boundary attribute of Gamma_h on the source mesh.
			 * @param levelSet the level set @a path was built on, negative inside
			 *                 Omega: what says an end's wedge stops at Gamma.
			 *                 Called from several threads at once, so it must be
			 *                 reentrant, as the run's is (meq::LevelSet).
			 */
			void setBandContinuation( mfem::GridFunction const *flux, mfem::TransferPath const *path,
			                          int gammaH, mfem::PositionFunction levelSet );

			/// Nodes the last transfer() continued into the band, and the
			/// segment length of each over its cell's size, delta/h, in the
			/// order of the target's points.
			std::vector<double> const &bandRatios() const;

			/// How many of bandRatios()'s points the last transfer() continued
			/// from an end of Gamma_h, in a wedge no path sweeps.
			int endContinued() const;

			/// Which: their indices among the last transfer()'s points, which
			/// are the target's elements in order, each element's points those
			/// of the rule of order 2p + 2 at its degree p.
			std::vector<int> const &endPoints() const;

			/// Nodes outside the source mesh on the last transfer().
			int missed() const;

			/// Nodes on the last transfer(), so a caller can report a fraction
			/// rather than a bare count.
			int queried() const;

			/// The largest distance gslib had to move a point to land it in an
			/// element, on the last transfer(). Large values mean the two meshes
			/// disagree about where the domain is, which a miss count of zero
			/// will not tell you on its own.
			double worstDistance() const;

		private:
			mfem::Mesh &sourceMesh;
			/// MEQ'S OWN LOCATOR, NOT gslib. M-175 and PointLocator.hpp say
			/// why: gslib has no floating-point abstraction, so it cannot be
			/// built alongside MFEM_PRECISION = single; its simplex path
			/// splits every triangle into three quads; and its device kernels
			/// are gated on tensor-product elements, which MEQ never has. It
			/// is used unconditionally rather than as a fallback so that the
			/// path MEQ ships is the path MEQ tests -- SamplerConvergence
			/// compares it against gslib wherever gslib is present.
			PointLocator locator;
			int misses;
			int points;
			double worstDist;
			/// setBandContinuation()'s path search and line integral, on every
			/// point not inside a cell; throws for a point on no path and in no
			/// end's wedge.
			void continueIntoBand( mfem::GridFunction const &source, mfem::Vector const &positions,
			                       mfem::Vector &values );

			mfem::GridFunction const *bandFlux = nullptr;
			mfem::TransferPath const *bandPath = nullptr;
			int bandGammaH = 0;
			mfem::PositionFunction bandLevelSet;
			std::vector<double> ratios;
			std::vector<int> ends;
			/// Per point of the last transfer(): continued into the band.
			std::vector<char> continued;
	};

}

#endif // MEQ_WARMSTART_HPP
