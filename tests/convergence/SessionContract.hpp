#ifndef MEQ_TESTS_SESSION_CONTRACT_HPP
#define MEQ_TESTS_SESSION_CONTRACT_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "mfem/config/config.hpp"

#include "meq/InverseBand.hpp"

/*
 * THE SESSION'S SMOOTHNESS CONTRACT, IN THE FORMAT'S OWN UNITS -- MANTA-
 * EQUILIBRIUM-PLAN.md section 4.6.
 *
 * A differenced Jacobian at step h wants the map's noise well below
 * h |G'| times its tolerance. That is a statement about noise, not accuracy,
 * so it is written relative to the format: a quantity X read from the solved
 * state may differ between two solves of the same tables by no more than
 *
 *     C kappa_X eps |X|,
 *
 * eps the format's unit round-off, kappa_X the measured amplification from
 * the solve's trace to X, and C one constant. The same expression in every
 * build: in double it puts the geometry's noise near 1e-13, which MaNTA's
 * step of 1e-8 needs; in single near 6e-5, which a step of sqrt( kappa eps ),
 * about 1e-3, tolerates.
 *
 * A JUMP -- a discrete decision in the solve or the extraction changing with
 * the input -- does not scale with the format. A departure from smoothness is
 * asserted below C' times the geometry's noise bound, C' the number of noisy
 * values a jump or a second difference sums: what separates a jump from the
 * noise, in either format.
 */
namespace meq::test::session
{
	/// The format's unit round-off, half its machine epsilon.
	inline double unitRoundoff()
	{
		return 0.5*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
	}

	/// C: the noise allowed, in units of kappa eps. Two solves' traces
	/// reach the same values to 7 to 12 eps in both formats (M-SX-3).
	constexpr double noiseConstant = 32.0;

	/// kappa for the trace itself.
	constexpr double traceAmplification = 1.0;

	/// kappa for the flux-surface geometry MaNTA reads: its noise over the
	/// trace's, 8.9 in double and 29 in single on the box (M-SX-3).
	constexpr double geometryAmplification = 30.0;

	/// kappa for the mirror's open field lines read off the band
	/// (meq::inverseBandFamily()). B is the field's along the lines, not
	/// differenced from the band, and reads 1e-15 across warm starts
	/// (B_throat 2e-15, B_mid 2e-15); what the band's map still differences is
	/// its slopes along psi, dR_mid/dx, which amplifies the band's X
	/// (converged Newton, 5e-16 of its extent) by the differentiation
	/// matrices: 1.3e-12 across warm starts and 4.1e-12 for a second
	/// difference's departure, at 33 psi nodes by 17 sigma nodes in two
	/// domains, k = 3. 600 puts C kappa eps at 2.1e-12 (the departure's bound
	/// 8.5e-12). The amplifier is round-off's -- X does not respond to a
	/// relative 1e-13 perturbation of the flux beyond its floor -- and grows
	/// with the band's counts; it must be measured again when the resolutions
	/// are cut (TODO). At GF1's 65 by 65 nodes two warm starts' traces are
	/// 3e4 u apart, so the procedure does not isolate it there (MEASUREMENTS.md
	/// M-674), and the trace's gap does not reach the band's nodes (M-678).
	/// For the value slots only: the across-line derivative slots are below.
	constexpr double bandAmplification = 600.0;

	/*
	 * THE ACROSS-LINE DERIVATIVE SLOTS (dR_mid/dx, dV'/dx, each half's dL/dx,
	 * dR_j/dx, dB_j/dx and route A's at the nodes; d omega/dx and dn-hat/dx
	 * off the content's profiles) DIFFERENTIATE what they read, so they repeat
	 * across warm starts only to the floor of what they differentiate times
	 * the differentiation's amplification, A below -- not to C kappa eps. A
	 * band-read slot differentiates the band's nodes in psi on its CGL nodes,
	 * once (dR_mid/dx), twice (dV'/dx reads X_psipsi) or in psi and sigma
	 * (dL/dx, and the nodes' slots through the arc-length's motion); the
	 * nodes' own floor is bandNodeFloor(), white from node to node
	 * (MEASUREMENTS.md M-678). At GF1's 65 by 65 nodes that is 1e-8 for
	 * dV'/dx: far above what a difference at MaNTA's step of 1e-8 needs. SO A
	 * JACOBIAN OF THESE SLOTS IS THE RESPONSE (meq::Run::applyResponse(),
	 * G' dp), never a difference of two solves; the value slots meet
	 * C kappa eps and may be differenced.
	 *
	 * THE ONE EXCEPTION TO "THE RESPONSE IS THE DERIVATIVE": a slot read
	 * through q~'s gradient -- B_j and dB_j/dx at the nodes, B_mid, and
	 * route A's node readings, which take B -- is C0 in the inputs where a
	 * line node crosses an element face, q~ being continuous there and its
	 * gradient not. The response is the exact derivative of the discrete
	 * answer on the node's own element's side, and the discrete answer has
	 * a kink at the face: the jump in dB/dn across a face is a median 1.9e-3
	 * and at worst 5.3e-2 of the largest dB/dn on the session mirror at
	 * PlasmaSize 0.1, falling ninefold a halving of h, and a node 1e-6 m
	 * across a face read 6.8e-5 of B_j's scale against G' dT (MEASUREMENTS.md
	 * M-673). That is not noise and no format bounds it: MaNTA's Newton meets
	 * it as a kink.
	 */

	/// THE BAND'S NODES' FLOOR, of the extent: its Newton takes a step of
	/// meq::bandRoundOffSteps eps of the extent or less to be round-off, so
	/// two solves of one state end within that of each other. M-678 reads
	/// 3e-15 to 5e-15 at 65 by 65 against this 1.4e-14.
	inline double bandNodeFloor()
	{
		return meq::bandRoundOffSteps*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
	}

	/// What a band-read derivative slot applies to the nodes.
	enum class AcrossLines
	{
		Psi,        ///< D_psi: dR_mid/dx
		PsiPsi,     ///< D_psi D_psi: dV'/dx's X_psipsi
		SigmaPsi    ///< D_sigma D_psi: dL/dx, and the nodes' slots' motion
	};

	namespace detail
	{
		/// The infinity norm of an n by n row-major matrix.
		inline double infinityNorm( std::vector<double> const &a, std::size_t n )
		{
			double norm = 0.0;
			for ( std::size_t i = 0; i < n; ++i )
			{
				double row = 0.0;
				for ( std::size_t j = 0; j < n; ++j )
					row += std::abs( a[ i*n + j ] );
				norm = std::max( norm, row );
			}
			return norm;
		}
	}

	/**
	 * A FOR A BAND-READ SLOT, computed from the band: the nodes' relative noise
	 * carried to the derivative's relative noise, || Op ||_inf max| X | /
	 * max| Op X |, Op the differentiation it applies on the band's own axes
	 * (the Kronecker product's norm the product of its factors'), X both
	 * coordinates' nodes. Worst case over the noise's signs.
	 */
	inline double acrossLineAmplification( meq::InverseBandSolution const &band, AcrossLines op )
	{
		std::size_t const np = band.psiAxis.size(), ns = band.sigmaAxis.size();
		std::vector<double> const &dPsi = band.psiAxis.derivative;
		std::vector<double> const &dSigma = band.sigmaAxis.derivative;
		std::vector<double> psiPsi( np*np, 0.0 );
		for ( std::size_t i = 0; i < np; ++i )
			for ( std::size_t k = 0; k < np; ++k )
				for ( std::size_t j = 0; j < np; ++j )
					psiPsi[ i*np + j ] += dPsi[ i*np + k ]*dPsi[ k*np + j ];
		double const norm = op == AcrossLines::Psi      ? detail::infinityNorm( dPsi, np )
		                    : op == AcrossLines::PsiPsi ? detail::infinityNorm( psiPsi, np )
		                                                : detail::infinityNorm( dPsi, np )
		                                                      *detail::infinityNorm( dSigma, ns );
		double largest = 0.0, derivative = 0.0;
		for ( std::vector<double> const *x : { &band.radius, &band.z } )
		{
			std::vector<double> once( np*ns, 0.0 );
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t k = 0; k < np; ++k )
					for ( std::size_t j = 0; j < ns; ++j )
						once[ i*ns + j ] += ( op == AcrossLines::PsiPsi ? psiPsi : dPsi )[ i*np + k ]*( *x )[ k*ns + j ];
			std::vector<double> out = once;
			if ( op == AcrossLines::SigmaPsi )
			{
				std::fill( out.begin(), out.end(), 0.0 );
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t j = 0; j < ns; ++j )
						for ( std::size_t l = 0; l < ns; ++l )
							out[ i*ns + j ] += dSigma[ j*ns + l ]*once[ i*ns + l ];
			}
			for ( std::size_t m = 0; m < out.size(); ++m )
			{
				largest = std::max( largest, std::abs( ( *x )[ m ] ) );
				derivative = std::max( derivative, std::abs( out[ m ] ) );
			}
		}
		return norm*largest/derivative;
	}

	/**
	 * A FOR A SLOT READ OFF A CONTENT PROFILE (d omega/dx, dn-hat/dx): a
	 * Hermite cubic's slope from its knots' values and slopes. On a knot
	 * interval of width Delta, at t in [ 0, 1 ] along it, the two values'
	 * weights in the slope are -+6 t ( 1 - t )/Delta, summing in size to at
	 * most 3/Delta, and the two slopes' are 3t^2 - 4t + 1 and 3t^2 - 2t,
	 * summing to at most 1. So noise of each entry's relative size moves
	 * the slope by at most ( 3 max| f |/Delta_min + max| f' | ) of it, over
	 * max| f' |. f, f' and the knots in one coordinate; f the profile whose
	 * noise is bounded, a tangent's own where the slot is a tangent's.
	 */
	inline double profileSlopeAmplification( std::vector<double> const &knots, double valueScale,
	                                          double slopeScale )
	{
		double gap = std::numeric_limits<double>::infinity();
		for ( std::size_t i = 1; i < knots.size(); ++i )
			gap = std::min( gap, std::abs( knots[ i ] - knots[ i - 1 ] ) );
		return 3.0*valueScale/( gap*slopeScale ) + 1.0;
	}

	/// C': a jump sums two noisy values and a second difference three; four
	/// is the most noise either can carry.
	constexpr double jumpOverNoise = 4.0;

	/// C kappa eps.
	inline double noiseBound( double amplification )
	{
		return noiseConstant*amplification*unitRoundoff();
	}

	/// C' C kappa eps, kappa the geometry's by default.
	inline double jumpBound( double amplification = geometryAmplification )
	{
		return jumpOverNoise*noiseBound( amplification );
	}
}

#endif
