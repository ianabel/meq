#include "DeviceNPC.hpp"

#include "Crossings.hpp"
#include "Source.hpp"
#include "StageChecksum.hpp"
#include "StageChecksumMfem.hpp"

/*
 * THE DEVICE TRANSLATION UNIT FOR MEQ'S NPC OPERATOR.
 *
 * It is here and not in GradShafranov.cpp because instantiating upstream's
 * templated NPCResidual()/NPCGradient() pulls in HDGNLElementQuadrature, which
 * contains mfem::forall -- and that static_asserts under g++. One file per
 * feature is compiled by the device compiler; PointLocatorDevice.cpp carries
 * the full account.
 */

namespace meq
{

#if defined( MFEM_USE_CUDA_OR_HIP_LANG )

	namespace
	{

		class DeviceNPCOperator : public mfem::MixedSystemNPCOperator
		{
			public:
				DeviceNPCOperator( mfem::MixedSystemHybridization &hybridization,
				                   mfem::Array<int> const &offsetsIn,
				                   mfem::BlockVector const &loadIn,
				                   DeviceIntegrandInputs const &inputs,
				                   SourceView const &view,
				                   SourceReal permeabilityIn,
				                   DeviceConstants const &constantsIn )
					: mfem::MixedSystemNPCOperator( hybridization, offsetsIn, loadIn ),
					  hyb( &hybridization ), load( &loadIn ), hooks( inputs.hooks ),
					  source( inputs.source ), permeability( permeabilityIn ),
					  faceTauIn( inputs.faceTau ),
					  cached( view ), constants( &constantsIn )
				{
					offsets = offsetsIn;
					locOffsets = LocalOffsets();

					/*
					 * THE FIVE CONSTANTS ARE NOT BUILT HERE ANY MORE, AND
					 * THAT IS PHASE B LEAVING PHASE C.
					 *
					 * They were members, filled and uploaded in this
					 * constructor -- which is correct once and was happening
					 * SIXTEEN times, because this operator is rebuilt
					 * whenever the hybridization is re-finalised.
					 * meq::DeviceConstants now owns them, the
					 * caller declares it beside the flag vector it already
					 * declares for the same reason, and it outlives every
					 * rebuild.
					 */
				}

				/*
				 * THE TWO INTEGRANDS ARE FUNCTOR STRUCTS AND NOT LAMBDAS, AND
				 * THAT IS nvcc's DOING RATHER THAN A STYLE CHOICE.
				 *
				 * An extended __host__ __device__ lambda may not sit in a
				 * private member function, may not sit in one with a deduced
				 * return type, and may not first-capture inside a constexpr-if
				 * -- the last of which is what stopped upstream's tagged kernel
				 * compiling. A lambda cannot be RETURNED from a function at all
				 * without `auto`, so "build the callable and hand it over" is
				 * closed. A plain struct with a MFEM_HOST_DEVICE operator() is
				 * not an extended lambda, carries none of those restrictions,
				 * and is nameable -- so it can be built once and passed twice.
				 *
				 * **A HOST-ONLY BUILD SAYS NOTHING ABOUT WHETHER ANY OF THIS IS
				 * LEGAL**, which is the transferable part: every one of those
				 * rules is enforced only by the device compiler.
				 */
				struct ResidualIntegrand
				{
					SourceView view;
					KnotView const *knots;
					CoilView const *coils;
					int const *flags;
					int const *shiftOffsets;
					mfem::real_t const *shift;
					SourceReal permeability;
					int coilCount;
					bool hasShift;
					/// The cut rule's elements, carried by the additive term;
					/// null is none.
					int const *cut;
					/// The source held out of the residual entirely
					/// (DeviceSourceHooks::sourceHeld()).
					bool held;

					MFEM_HOST_DEVICE mfem::real_t operator()(
						int element, int point, mfem::real_t radius,
						mfem::real_t z, mfem::real_t u ) const
					{
						if ( held || ( cut != nullptr && cut[ element ] != 0 ) )
							return mfem::real_t( 0 );
						/*
						 * IN DOUBLE, AS SourceIntegrator EVALUATES IT: the flux
						 * with psi_c, the source and the division by R, rounded
						 * to real_t once (meq::SourceReal, M-514).
						 */
						SourceReal const psi = hasShift
							? SourceReal( u ) + SourceReal( shift[ shiftOffsets[ element ] + point ] )
							: SourceReal( u );

						// ( plasma, gated by the element flag ) + coil. One
						// expression for sourceValue()'s two branches; the gate
						// is the only difference between them.
						SourceReal total =
							coilF( coils, coilCount, permeability, radius, z );
						if ( flags[ element ] != 0 )
							total += sourceF( view, knots, radius, z, psi );

						// The weight and the basis contraction are upstream's,
						// so this returns the integrand and nothing else.
						return static_cast<mfem::real_t>( -total/SourceReal( radius ) );
					}
				};

				struct GradientIntegrand
				{
					SourceView view;
					KnotView const *knots;
					int const *flags;
					int const *shiftOffsets;
					mfem::real_t const *shift;
					bool hasShift;
					int const *cut;
					/// theta: 1 is the exact derivative, to the bit.
					mfem::real_t reaction;

					MFEM_HOST_DEVICE mfem::real_t operator()(
						int element, int point, mfem::real_t radius,
						mfem::real_t z, mfem::real_t u ) const
					{
						if ( cut != nullptr && cut[ element ] != 0 )
							return mfem::real_t( 0 );
						// **THE COILS CONTRIBUTE EXACTLY ZERO HERE**, which is
						// CoilAugmentedNormalisedSource::dFdPsi()'s own
						// definition: a coil current is amperes and depends on
						// no flux. So the gradient integrand is the plasma term
						// alone and the element gate is the whole of it.
						if ( flags[ element ] == 0 )
							return mfem::real_t( 0 );

						SourceReal const psi = hasShift
							? SourceReal( u ) + SourceReal( shift[ shiftOffsets[ element ] + point ] )
							: SourceReal( u );
						SourceReal const slope = sourceDFdPsi( view, knots, radius, z, psi );
						// SourceIntegrator::AssembleElementGrad()'s theta,
						// which is zero under Picard; in double, rounded once.
						if ( reaction == mfem::real_t( 1 ) )
							return static_cast<mfem::real_t>( -slope/SourceReal( radius ) );
						return static_cast<mfem::real_t>( -SourceReal( reaction )*slope/SourceReal( radius ) );
					}
				};

				/*
				 * setTauFollowsReaction()'S STABILISATION AT ONE SEAM POINT,
				 * and it must be the stabilisation's own Eval() and EvalGrad()
				 * (ReactionFollowingStabilization in GradShafranov.cpp) step
				 * for step: the floor's rule at the point, then the follow
				 * branch where it exceeds the floor, its slope the same
				 * ( 1/R ) d2F/dpsi2 (sourceD2FdPsi2()). The element gate and the R > 0
				 * test are SourceIntegrator::reactionAtTotal()'s, which
				 * GradientIntegrand shares. d tau/d uhat is zero: c reads u.
				 */
				struct FaceTau
				{
					SourceView view;
					KnotView const *knots;
					int const *flags;
					mfem::real_t const *size;
					mfem::real_t const *shift;
					mfem::HDGStabilizationRule floor;
					SourceReal theta;
					SourceReal join;
					int degree;
					int pointsPerPair;
					bool hasShift;

					/*
					 * IN DOUBLE, AS THE HOST'S value() AND reactionAtTotal()
					 * EVALUATE IT (meq::SourceReal): the total flux, c, the
					 * follow branch and its slope, rounded to
					 * real_t once where they are returned.
					 */
					MFEM_HOST_DEVICE mfem::real_t operator()(
						mfem::HDGFacePoint const &pt, mfem::real_t *d1s,
						mfem::real_t *d2s ) const
					{
						mfem::real_t const tauFloor = floor.Eval( pt.x );
						if ( d1s != nullptr )
						{
							*d1s = mfem::real_t( 0 );
							*d2s = mfem::real_t( 0 );
						}
						mfem::real_t const radius = pt.x[ 0 ];
						if ( flags[ pt.element ] == 0 || !( radius > mfem::real_t( 0 ) ) )
							return tauFloor;
						SourceReal const total = hasShift
							? SourceReal( pt.u ) + SourceReal( shift[ pt.pair*pointsPerPair + pt.point ] )
							: SourceReal( pt.u );
						SourceReal const r = radius;
						SourceReal const c = sourceDFdPsi( view, knots, radius, pt.x[ 1 ], total )/r;
						SourceReal const scale = theta*SourceReal( size[ pt.element ] )/( degree + 1 );
						SourceReal const follow = scale*c;
						SourceReal weight = SourceReal( 0 );
						SourceReal const tau = followingTauJoin( SourceReal( tauFloor ), follow, join, &weight );
						if ( !( weight > SourceReal( 0 ) ) )
							return tauFloor;
						if ( d1s != nullptr )
						{
							SourceReal const dc = sourceD2FdPsi2( view, knots, radius, pt.x[ 1 ], total )/r;
							*d1s = static_cast<mfem::real_t>( weight*scale*dc );
						}
						return static_cast<mfem::real_t>( tau );
					}
				};

				FaceTau faceTau() const
				{
					refresh();
					return FaceTau{
						cached,
						countedDeviceRead( constants->knots, __LINE__ ),
						countedDeviceRead( constants->flags, __LINE__ ),
						countedDeviceRead( constants->elementSize, __LINE__ ),
						countedDeviceRead( constants->faceShift, __LINE__ ),
						faceTauIn.floor,
						static_cast<SourceReal>( faceTauIn.theta ),
						static_cast<SourceReal>( faceTauIn.join ),
						faceTauIn.degree,
						faceTauIn.pointsPerPair,
						constants->faceShiftCount > 0 };
				}

				/*
				 * THE VIEW IS REFRESHED ON EVERY CALL, because psi_ax, psi_bnd
				 * and the current scale are unknowns of the bordered Newton and
				 * move between residual evaluations inside one step. The knots
				 * do not move within a solve, so only the scalars are taken.
				 */
				void refresh() const
				{
					SourceView fresh{};
					std::vector<KnotView> scratch;
					if ( source != nullptr
					     && makePlasmaSourceView( *source, fresh, scratch ) )
					{
						cached.psiAxis = fresh.psiAxis;
						cached.psiBoundary = fresh.psiBoundary;
						cached.currentScale = fresh.currentScale;
						cached.supportAxis = fresh.supportAxis;
						cached.supportBoundary = fresh.supportBoundary;
						cached.confineToPlasma = fresh.confineToPlasma;
						// The SHAPE too: a source boxed after this operator was
						// built would otherwise go on being integrated one-sided.
						cached.supportShape = fresh.supportShape;
						cached.axialEdge = fresh.axialEdge;
					}
				}

				ResidualIntegrand residualIntegrand( int const *cut, bool held = false ) const
				{
					refresh();
					// Counted, not bare: these are phase B's payload being
					// re-read once per residual, and whether that MOVES
					// anything is the measurement, not an assumption.
					return ResidualIntegrand{
						cached,
						countedDeviceRead( constants->knots, __LINE__ ),
						countedDeviceRead( constants->coils, __LINE__ ),
						countedDeviceRead( constants->flags, __LINE__ ),
						countedDeviceRead( constants->offsetsOfShift, __LINE__ ),
						countedDeviceRead( constants->shift, __LINE__ ),
						permeability, constants->coilCount,
						constants->shiftCount > 0, cut, held };
				}

				GradientIntegrand gradientIntegrand( int const *cut ) const
				{
					refresh();
					return GradientIntegrand{
						cached,
						countedDeviceRead( constants->knots, __LINE__ ),
						countedDeviceRead( constants->flags, __LINE__ ),
						countedDeviceRead( constants->offsetsOfShift, __LINE__ ),
						countedDeviceRead( constants->shift, __LINE__ ),
						constants->shiftCount > 0, cut,
						hooks != nullptr ? hooks->reactionWeight() : mfem::real_t( 1 ) };
				}

				/// finished() however the evaluation leaves.
				struct Finish
				{
					DeviceSourceHooks *hooks;
					~Finish()
					{
						if ( hooks != nullptr )
							hooks->finished();
					}
				};

				/*
				 * AFTER A CALL THE BATCHED ROUTE DECLINED, THE LOCAL RESIDUAL
				 * IS MADE AFRESH. Upstream's element loop (MultNL()) writes
				 * the blocks of rLoc and the alias of rTr on the HOST, so their
				 * bases go on believing the device copy they were last told of
				 * is current: under Device( "debug" ) the next residual's
				 * `r = 0` in NPCResidualStart() then writes a protected page
				 * and faults, and under CUDA it is a stale copy. The fallback
				 * runs one host core anyway, so a fresh allocation there costs
				 * nothing that matters; the batched route keeps its buffers.
				 * xLoc is only read there, and the gradient's operator may hold
				 * it, so it stays.
				 */
				void renewAfterFallback() const
				{
					if ( !fellBack )
						return;
					rLoc.Destroy();
					rTr.Destroy();
					fellBack = false;
				}

				void Mult( mfem::Vector const &x, mfem::Vector &y ) const override
				{
					renewAfterFallback();
					mfem::BlockVector const xb(
						const_cast<mfem::Vector &>( x ), offsets );
					/*
					 * THE OUTPUT AND THE LOCAL STATE ARE MADE DEVICE-VALID
					 * BEFORE THEIR BLOCKS ARE WRITTEN, OR THE TWO
					 * SyncFromBlocks() BELOW ARE DOWNLOADS.
					 *
					 * `BlockVector::SyncFromBlocks()` is `block.SyncAlias(
					 * base )` per block: it makes each BLOCK match its BASE,
					 * and `SyncAlias_` copies the block's device range down
					 * whenever the base says host. `y` arrives host-valid --
					 * every residual vector MEQ declares is a fresh
					 * `mfem::Vector v( n )` -- and `xLoc` is host-valid after
					 * `Update()`, so every residual evaluation downloaded five
					 * blocks the kernels had just written: 147 copies and
					 * 45 MB over `machine-f-diiid`, upstream's
					 * `MixedSystemNPCSolver::ArrayMult()` shape in MEQ's own copy.
					 * `Write()` marks the device copy live without
					 * moving anything, and a base that says device leaves the
					 * blocks nothing to catch up to -- while a block written on
					 * the HOST is then carried UP, so the flags stay honest on
					 * either route.
					 *
					 * Before `yb` is taken: an alias copies its base's flags
					 * when it is made.
					 */
					y.UseDevice( true );
					y.Write();
					mfem::BlockVector yb( y, offsets );

					/*
					 * AND EVERY BLOCK IS MADE DEVICE-CAPABLE BY NAME, because
					 * the copies below are `Vector::operator=`, which runs
					 * where either side's UseDevice() says -- and a block keeps
					 * the flags it was MADE with. `Update()` at an unchanged
					 * size returns early and keeps blocks made before the base
					 * was device-capable, so the copy ran on the host into a
					 * page the base had just been told was the device's:
					 * `mfem::Device( "debug" )` faulted in its memcpy, and under
					 * CUDA it was a silent host write repaired by an upload.
					 */
					for ( int b = 0; b < yb.NumBlocks(); ++b )
						yb.GetBlock( b ).UseDevice( true );

					xLoc.Update( locOffsets );
					xLoc.UseDevice( true );
					xLoc.Write();
					for ( int b = 0; b < xLoc.NumBlocks(); ++b )
						xLoc.GetBlock( b ).UseDevice( true );
					xLoc.GetBlock( 0 ) = xb.GetBlock( 0 );
					xLoc.GetBlock( 1 ) = xb.GetBlock( 1 );
					/*
					 * HYGIENE, AND NOT LOAD BEARING -- WHICH THIS COMMENT
					 * GOT WRONG AND UPSTREAM CAUGHT.
					 *
					 * This routine writes `xLoc`'s two blocks through aliases
					 * with flags of their own, so `xLoc` itself is left
					 * believing a host copy is current that is not. Carrying
					 * them up is the right thing to do with a vector whose
					 * flags would otherwise be a lie, and upstream keeps the
					 * same call in their own copy on the same grounds.
					 *
					 * **WHAT IT DOES NOT DO IS FIX A READ, BECAUSE NOTHING
					 * READS THE BASE.** `NPCResidual()` and both
					 * `NPCGradient()` overloads take `x.GetBlock( 0 )` and
					 * `x.GetBlock( 1 )` -- read out of
					 * `fem/mixed_system/mixed_system_hybridization.{hpp,cpp}` rather than
					 * assumed -- so a sync that carries the blocks UP to the
					 * base is inert for every consumer. The version of this
					 * comment that stood here said `NPCGradient()` reads the
					 * base and faults on it. It does not, and the fault MEQ
					 * actually observed was `Df_data += Df_lin_data` several
					 * frames further in: a different defect with a different
					 * cause, and upstream's to fix.
					 *
					 * **AND THE STEP-COUNT DEFECT THIS WAS CREDITED WITH
					 * CURING IS `b_tr`.** `MixedSystemNPCSolver` reuses it across
					 * calls; `NPCReduce()`'s host route wrote it through an
					 * alias and never carried that back, so from the second
					 * Newton step on the reduced right-hand side was wrong.
					 * Upstream reproduced it, added THIS sync, and the step
					 * count did not move. Fixed at `ce744b84de`;
					 * MEASUREMENTS.md M-207.
					 */
					xLoc.SyncFromBlocks();
					/*
					 * AND THE RESIDUAL'S LOCAL BLOCKS GO TO THE DEVICE FOR
					 * THE SAME REASON AS `xLoc`.
					 *
					 * Upstream's batched residual writes `rLoc`'s blocks on
					 * the device and then syncs each block to its BASE -- so a
					 * host-valid `rLoc` had both blocks downloaded inside
					 * `NonlinearResidualFinish()`, and the copies into `yb`
					 * below uploaded them again: 28 of each over
					 * `machine-f-diiid`, the potential block's re-upload
					 * alone 6.5 MB. Upstream named the cause in its reply to
					 * HDG-DEVICE-BUS-FROM-MEQ.md -- *MEQ's `r` has
					 * `UseDevice()` false* -- and it is the caller's to fix.
					 */
					rLoc.Update( locOffsets );
					rLoc.UseDevice( true );
					rLoc.Write();
					for ( int b = 0; b < rLoc.NumBlocks(); ++b )
						rLoc.GetBlock( b ).UseDevice( true );
					/*
					 * AND THE BLOCKS TOLD THAT THE DEVICE COPY IS THE LIVE ONE,
					 * or the element loop accumulates onto host garbage.
					 * NPCResidualStart()'s `r = 0` zeroes the BASE on the
					 * device; where the batched route declines, MultNL() then
					 * adds each element's rows into r's BLOCKS on the host, and
					 * a block whose flags still say "host valid" -- as the
					 * blocks a fresh Update() makes do -- is read without the
					 * zeros being carried down. Under CUDA that is
					 * uninitialised host memory, 6e20 in the first residual of
					 * FollowingTauSeam_cuda; under Device( "debug" ) the host
					 * pages are fresh zero-filled mappings and the defect is
					 * invisible. The stage checksums found it: identical
					 * inputs and trace row, flux and potential rows apart
					 * (MEASUREMENTS.md M-561).
					 */
					rLoc.SyncToBlocks();
					/*
					 * AND THE TRACE ROW, WHICH IS THE SAME DEFECT ONE ARGUMENT
					 * OVER. With no prolongation `NPCResidualStart()` makes
					 * its local trace row an ALIAS of `rTr`, the kernel writes
					 * the alias, and `NPCResidualFinish()` syncs the alias to
					 * this base -- so a host-valid `rTr` downloaded the row on
					 * every residual and the copy into `yb` below uploaded it
					 * again. Sized here because `NPCResidualStart()` resizes
					 * only on a mismatch, and a resize would reallocate past
					 * the `Write()`; with a prolongation the true-dof size is
					 * still the iterate's trace block.
					 */
					rTr.SetSize( xb.GetBlock( 2 ).Size() );
					rTr.UseDevice( true );
					rTr.Write();

					/*
					 * THE EXACT CUT RULE'S SPLIT (EDGE-NEWTON-PLAN.md section
					 * 5.2): the integrand returns zero on the cut elements, and
					 * their rows, integrated on their own rules, are upstream's
					 * additive element-local term. With the following tau, its
					 * face term through the seam too: upstream then takes the
					 * live face constraint on the batched route rather than the
					 * element loop.
					 */
					/*
					 * AND WITH THE SOURCE HELD OUT (DeviceSourceHooks::
					 * sourceHeld()), the integrand is zero everywhere and the
					 * hooks name no cut elements: the residual's affine part,
					 * what the retained linearisation differences.
					 */
					bool const held = hooks != nullptr && hooks->sourceHeld();
					mfem::Array<int> const *cutElements = nullptr;
					int const *cut = nullptr;
					mfem::Vector const *cutRows = nullptr;
					if ( held )
					{
						if ( faceTauIn.active )
							hyb->NPCResidual( *load, xLoc, xb.GetBlock( 2 ), rLoc, rTr,
							                  residualIntegrand( nullptr, true ), faceTau() );
						else
							hyb->NPCResidual( *load, xLoc, xb.GetBlock( 2 ), rLoc, rTr,
							                  residualIntegrand( nullptr, true ) );
					}
					else if ( hooks != nullptr
					          && hooks->cutTerms( false, xLoc.GetBlock( 1 ), cutElements, cut, cutRows ) )
					{
						Finish const finish{ hooks };
						if ( faceTauIn.active )
							hyb->NPCResidual( *load, xLoc, xb.GetBlock( 2 ), rLoc, rTr,
							                  residualIntegrand( cut ), faceTau(), *cutElements, *cutRows );
						else
							hyb->NPCResidual( *load, xLoc, xb.GetBlock( 2 ), rLoc, rTr,
							                  residualIntegrand( cut ), *cutElements, *cutRows );
					}
					else if ( faceTauIn.active )
						hyb->NPCResidual( *load, xLoc, xb.GetBlock( 2 ), rLoc, rTr,
						                  residualIntegrand( nullptr ), faceTau() );
					else
						hyb->NPCResidual( *load, xLoc, xb.GetBlock( 2 ), rLoc, rTr,
						                  residualIntegrand( nullptr ) );
					fellBack = fellBack || !hyb->CanBatchNonlinearResidual( faceTauIn.active );
					// THE RESIDUAL'S PIECES, as the call left them: which
					// route wrote which buffer, and whether its flags say so.
					if ( stageChecksumWanted() )
					{
						stageChecksum( "npc.x0", xLoc.GetBlock( 0 ) );
						stageChecksum( "npc.x1", xLoc.GetBlock( 1 ) );
						stageChecksum( "npc.xTrace", xb.GetBlock( 2 ) );
						stageChecksum( "npc.r0", rLoc.GetBlock( 0 ) );
						stageChecksum( "npc.r1", rLoc.GetBlock( 1 ) );
						stageChecksum( "npc.rTrace", rTr );
					}

					yb.GetBlock( 0 ) = rLoc.GetBlock( 0 );
					yb.GetBlock( 1 ) = rLoc.GetBlock( 1 );
					yb.GetBlock( 2 ) = rTr;

					/*
					 * BOTH HOPS, COPIED FROM MixedSystemNPCOperator::Mult RATHER THAN
					 * REASONED ABOUT. yb is an ALIAS of y and each block is an
					 * alias of yb -- three Memory objects with three sets of
					 * flags. Upstream's own comment records that without the
					 * first, a fresh Newton work vector reads zero and M-79's
					 * symptom comes back: a converged Newton that takes no
					 * steps.
					 *
					 * **WHAT `SyncFromBlocks()` DOES IS MAKE EACH BLOCK MATCH
					 * ITS BASE, NOT CARRY THE BLOCKS UP** -- it is
					 * `block.SyncAlias( base )`, and `SyncAlias_` reconciles the
					 * alias to the base's validity, copying the block's other
					 * copy across where the base says a location is live and the
					 * block does not. This comment said *up*. With `y` arriving
					 * host-valid, what happened was the device-written blocks
					 * being copied DOWN to match it -- the right values, paid
					 * for with a download per block per residual. See the top
					 * of this function for why `y` is now device-valid going
					 * in. M-238.
					 */
					yb.SyncFromBlocks();
					yb.SyncAliasMemory( y );
				}

				mfem::Operator &GetGradient( mfem::Vector const &x ) const override
				{
					renewAfterFallback();
					mfem::BlockVector const xb(
						const_cast<mfem::Vector &>( x ), offsets );

					// Device-valid before the blocks are written, and the blocks
					// device-capable by name; see Mult().
					xLoc.Update( locOffsets );
					xLoc.UseDevice( true );
					xLoc.Write();
					for ( int b = 0; b < xLoc.NumBlocks(); ++b )
						xLoc.GetBlock( b ).UseDevice( true );
					xLoc.GetBlock( 0 ) = xb.GetBlock( 0 );
					xLoc.GetBlock( 1 ) = xb.GetBlock( 1 );
					/*
					 * HYGIENE, AND NOT LOAD BEARING -- WHICH THIS COMMENT
					 * GOT WRONG AND UPSTREAM CAUGHT.
					 *
					 * This routine writes `xLoc`'s two blocks through aliases
					 * with flags of their own, so `xLoc` itself is left
					 * believing a host copy is current that is not. Carrying
					 * them up is the right thing to do with a vector whose
					 * flags would otherwise be a lie, and upstream keeps the
					 * same call in their own copy on the same grounds.
					 *
					 * **WHAT IT DOES NOT DO IS FIX A READ, BECAUSE NOTHING
					 * READS THE BASE.** `NPCResidual()` and both
					 * `NPCGradient()` overloads take `x.GetBlock( 0 )` and
					 * `x.GetBlock( 1 )` -- read out of
					 * `fem/mixed_system/mixed_system_hybridization.{hpp,cpp}` rather than
					 * assumed -- so a sync that carries the blocks UP to the
					 * base is inert for every consumer. The version of this
					 * comment that stood here said `NPCGradient()` reads the
					 * base and faults on it. It does not, and the fault MEQ
					 * actually observed was `Df_data += Df_lin_data` several
					 * frames further in: a different defect with a different
					 * cause, and upstream's to fix.
					 *
					 * **AND THE STEP-COUNT DEFECT THIS WAS CREDITED WITH
					 * CURING IS `b_tr`.** `MixedSystemNPCSolver` reuses it across
					 * calls; `NPCReduce()`'s host route wrote it through an
					 * alias and never carried that back, so from the second
					 * Newton step on the reduced right-hand side was wrong.
					 * Upstream reproduced it, added THIS sync, and the step
					 * count did not move. Fixed at `ce744b84de`;
					 * MEASUREMENTS.md M-207.
					 */
					xLoc.SyncFromBlocks();

					// The split, as Mult() takes it: the blocks of the cut
					// elements' term, added before D is factored.
					mfem::Array<int> const *cutElements = nullptr;
					int const *cut = nullptr;
					mfem::Vector const *cutBlocks = nullptr;
					mfem::Operator *gradient = nullptr;
					if ( hooks != nullptr
					     && hooks->cutTerms( true, xLoc.GetBlock( 1 ), cutElements, cut, cutBlocks ) )
					{
						Finish const finish{ hooks };
						gradient = faceTauIn.active
							? &hyb->NPCGradient( xLoc, xb.GetBlock( 2 ), gradientIntegrand( cut ), faceTau(),
							                     *cutElements, *cutBlocks )
							: &hyb->NPCGradient( xLoc, xb.GetBlock( 2 ), gradientIntegrand( cut ),
							                     *cutElements, *cutBlocks );
					}
					else
						gradient = faceTauIn.active
							? &hyb->NPCGradient( xLoc, xb.GetBlock( 2 ), gradientIntegrand( nullptr ), faceTau() )
							: &hyb->NPCGradient( xLoc, xb.GetBlock( 2 ), gradientIntegrand( nullptr ) );
					fellBack = fellBack || !hyb->CanBatchNonlinearGradient( faceTauIn.active );
					mfem::Operator &s = *gradient;
					jacobian.reset( new Jacobian( *hyb, s, offsets, locOffsets ) );
					return *jacobian;
				}

			private:



				mfem::MixedSystemHybridization *hyb;
				mfem::BlockVector const *load;
				/// The owner's per-evaluation answers, borrowed; may be null.
				DeviceSourceHooks *hooks;
				Source const *source;
				SourceReal permeability;
				/// The following tau's description; its tables are constants'.
				DeviceFaceTauInputs faceTauIn;

				mfem::Array<int> offsets, locOffsets;

				/// Phase B's payload, BORROWED. The caller owns it so that it
				/// outlives this operator's rebuilds -- see DeviceConstants.
				DeviceConstants const *constants;

				mutable SourceView cached;
				mutable mfem::BlockVector xLoc, rLoc;
				mutable mfem::Vector rTr;
				mutable std::unique_ptr<Jacobian> jacobian;
				/// The last residual or gradient took upstream's element loop.
				mutable bool fellBack = false;
		};

	}

	std::unique_ptr<mfem::MixedSystemNPCOperator> makeDeviceNPCOperator(
		mfem::MixedSystemHybridization &hybridization,
		mfem::Array<int> const &offsets,
		mfem::BlockVector const &load,
		DeviceIntegrandInputs const &inputs,
		DeviceConstants &constants )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return nullptr;
		if ( inputs.source == nullptr )
			return nullptr;

		SourceView view{};
		std::vector<KnotView> knotList;
		if ( !makePlasmaSourceView( *inputs.source, view, knotList ) )
			return nullptr;

		std::vector<CoilView> coilList;
		SourceReal permeability = 0;
		if ( !makeCoilViews( *inputs.source, coilList, permeability ) )
			return nullptr;

		// PHASE B. Uploads only what has actually changed since the last
		// rebuild, which on every rebuild but the first and the support
		// sweeps is nothing at all.
		constants.refresh( inputs, knotList, coilList );

		return std::make_unique<DeviceNPCOperator>(
			hybridization, offsets, load, inputs, view, permeability,
			constants );
	}

#else

	std::unique_ptr<mfem::MixedSystemNPCOperator> makeDeviceNPCOperator(
		mfem::MixedSystemHybridization &, mfem::Array<int> const &,
		mfem::BlockVector const &, DeviceIntegrandInputs const &,
		DeviceConstants & )
	{
		return nullptr;
	}

#endif

	/*
	 * PHASE B, AND IT IS OUTSIDE THE #if ON PURPOSE.
	 *
	 * A host build has no kernels to feed, so every comparison below finds
	 * nothing to do and every Read() is a no-op on an unregistered buffer --
	 * but the function still has to EXIST, because the caller declares a
	 * DeviceConstants whether or not a device compiler was present. The five
	 * device translation units each compile to a host stub for the same
	 * reason; this is the one piece of them that is not a stub because it is
	 * not device code.
	 */
	void DeviceConstants::refresh( DeviceIntegrandInputs const &inputs,
	                               std::vector<KnotView> const &knotList,
	                               std::vector<CoilView> const &coilList )
	{
		static_assert( std::is_trivially_copyable<KnotView>::value,
		               "KnotView is compared by memcmp below" );
		static_assert( std::is_trivially_copyable<CoilView>::value,
		               "CoilView is compared by memcmp below" );

		/*
		 * A ZERO-SIZED mfem::Array GIVES Read() NOTHING TO HAND A KERNEL, so
		 * an empty set still allocates one entry the kernel will not look at
		 * and the COUNTS are what gate it. Same convention the operator used
		 * when it owned these, and the kernels already rely on it.
		 */
		auto const changed = []( auto const &shadow, auto const *source,
		                         std::size_t count ) -> bool
		{
			if ( shadow.size() != count )
				return true;
			if ( count == 0 )
				return false;
			return std::memcmp( shadow.data(), source,
			                    count*sizeof( *source ) ) != 0;
		};

		/*
		 * EVERY FILL BELOW OPENS WITH HostWrite(), AND M-211 IS WHY.
		 *
		 * These buffers are now REFRESHED IN PLACE rather than freshly
		 * constructed, and `SetSize()` at an unchanged size reallocates
		 * nothing -- so `Array::operator[]` is a raw host write into a buffer
		 * whose live copy is on the device, and the `Read()` that follows sees
		 * a device copy MFEM still believes is current and copies nothing.
		 * The support changes between sweeps, the device keeps the old flags,
		 * and the run converges to a neighbouring answer: measured at
		 * `psi_ax = 3.759845e-01` against the host's `3.759851e-01`.
		 *
		 * **IT IS MEQ'S OWN meq::DeviceRows::upload() SHAPE, MET AGAIN** -- *a
		 * buffer refreshed in place is device-valid from its own previous use*
		 * -- and the first version of this function reproduced it exactly,
		 * because the code it was hoisted out of was CONSTRUCTING these arrays
		 * each time and a fresh mfem::Array has UseDevice() false. *A fill that
		 * is safe in a constructor is not safe in a refresh.*
		 */
		bool const first = !populated;

		if ( first || changed( knotShadow, knotList.data(), knotList.size() ) )
		{
			knotShadow = knotList;
			knots.SetSize( knotList.empty()
			               ? 1 : static_cast<int>( knotList.size() ) );
			knots.HostWrite();
			for ( std::size_t k = 0; k < knotList.size(); ++k )
				knots[ static_cast<int>( k ) ] = knotList[ k ];
			if ( knotList.empty() )
				knots[ 0 ] = KnotView{ 0, 0, 0 };
			countedDeviceRead( knots, __LINE__ );
		}

		if ( first || changed( coilShadow, coilList.data(), coilList.size() ) )
		{
			coilShadow = coilList;
			coilCount = static_cast<int>( coilList.size() );
			coils.SetSize( coilCount > 0 ? coilCount : 1 );
			coils.HostWrite();
			for ( int k = 0; k < coilCount; ++k )
				coils[ k ] = coilList[ static_cast<std::size_t>( k ) ];
			if ( coilCount == 0 )
				coils[ 0 ] = CoilView{ 0, 0, 0, 0, 0 };
			countedDeviceRead( coils, __LINE__ );
		}

		/*
		 * THE ONE THAT GENUINELY MOVES, AND IT MOVES ONCE PER SUPPORT SWEEP.
		 * XP-2 freezes the plasma support for the duration of a solve, so
		 * within a sweep this comparison finds nothing; between sweeps the
		 * fill has re-decided and the upload is real work rather than waste.
		 * That is the whole point of comparing instead of re-uploading: the
		 * buffer that changes still pays, and the four that do not stop
		 * paying.
		 */
		elementCount = inputs.elementCount;
		std::vector<int> freshFlags(
			static_cast<std::size_t>( elementCount > 0 ? elementCount : 0 ) );
		for ( int e = 0; e < elementCount; ++e )
			freshFlags[ static_cast<std::size_t>( e ) ] =
				inputs.elementInPlasma ? inputs.elementInPlasma[ e ] : 1;

		if ( first || changed( flagShadow, freshFlags.data(),
		                       freshFlags.size() ) )
		{
			flagShadow = freshFlags;
			flags.SetSize( elementCount > 0 ? elementCount : 1 );
			flags.HostWrite();
			for ( int e = 0; e < elementCount; ++e )
				flags[ e ] = freshFlags[ static_cast<std::size_t>( e ) ];
			if ( elementCount == 0 )
				flags[ 0 ] = 1;
			countedDeviceRead( flags, __LINE__ );
		}

		std::vector<int> freshOffsets(
			static_cast<std::size_t>( elementCount > 0 ? elementCount : 0 ) );
		for ( int e = 0; e < elementCount; ++e )
			freshOffsets[ static_cast<std::size_t>( e ) ] =
				inputs.conductorOffsets ? inputs.conductorOffsets[ e ] : 0;

		if ( first || changed( offsetShadow, freshOffsets.data(),
		                       freshOffsets.size() ) )
		{
			offsetShadow = freshOffsets;
			offsetsOfShift.SetSize( elementCount > 0 ? elementCount : 1 );
			offsetsOfShift.HostWrite();
			for ( int e = 0; e < elementCount; ++e )
				offsetsOfShift[ e ] =
					freshOffsets[ static_cast<std::size_t>( e ) ];
			if ( elementCount == 0 )
				offsetsOfShift[ 0 ] = 0;
			countedDeviceRead( offsetsOfShift, __LINE__ );
		}

		shiftCount = inputs.conductorValueCount;
		if ( first || changed( shiftShadow, inputs.conductorValues,
		                       static_cast<std::size_t>(
		                           shiftCount > 0 ? shiftCount : 0 ) ) )
		{
			shiftShadow.clear();
			if ( inputs.conductorValues != nullptr && shiftCount > 0 )
				shiftShadow.assign( inputs.conductorValues,
				                    inputs.conductorValues + shiftCount );
			shift.SetSize( shiftCount > 0 ? shiftCount : 1 );
			shift.HostWrite();
			for ( int k = 0; k < shiftCount; ++k )
				shift( k ) = static_cast<mfem::real_t>(
					inputs.conductorValues[ k ] );
			if ( shiftCount == 0 )
				shift( 0 ) = mfem::real_t( 0 );
			shift.UseDevice( true );
			countedDeviceRead( shift, __LINE__ );
		}

		/*
		 * THE FOLLOWING TAU'S TWO TABLES, per mesh as the conductor cache is,
		 * and refreshed the same way: |K|/|dK| per element, and psi_c at the
		 * seam's face points.
		 */
		auto fill = []( mfem::Vector &buffer, std::vector<double> &shadow,
		                double const *values, int count )
		{
			shadow.clear();
			if ( values != nullptr && count > 0 )
				shadow.assign( values, values + count );
			buffer.SetSize( count > 0 ? count : 1 );
			buffer.HostWrite();
			for ( int k = 0; k < count; ++k )
				buffer( k ) = static_cast<mfem::real_t>( values[ k ] );
			if ( count <= 0 )
				buffer( 0 ) = mfem::real_t( 0 );
			buffer.UseDevice( true );
			countedDeviceRead( buffer, __LINE__ );
		};
		DeviceFaceTauInputs const &tau = inputs.faceTau;
		int const sizeCount = tau.active ? tau.sizeCount : 0;
		if ( first || changed( sizeShadow, tau.size,
		                       static_cast<std::size_t>( sizeCount ) ) )
			fill( elementSize, sizeShadow, tau.size, sizeCount );
		faceShiftCount = tau.active ? tau.shiftCount : 0;
		if ( first || changed( faceShiftShadow, tau.shift,
		                       static_cast<std::size_t>( faceShiftCount ) ) )
			fill( faceShift, faceShiftShadow, tau.shift, faceShiftCount );

		populated = true;
	}

}
