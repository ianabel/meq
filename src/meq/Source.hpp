#ifndef MEQ_SOURCE_HPP
#define MEQ_SOURCE_HPP

#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include "Profiles.hpp"

/*
 * The right hand side of the Grad-Shafranov equation.
 *
 * MEQ solves the fixed-boundary problem
 *
 *     -div_bar( ( 1/R ) grad_bar( psi ) ) = F( R, z, psi ) / R    in Omega
 *                                    psi  = 0                    on Gamma
 *
 *     F( R, z, psi ) := mu0 R^2 dp/dpsi + g dg/dpsi
 *
 * (Sanchez-Vizuet & Solano, CPC 235 (2019) 120-132, eqs (1)-(4)), where p( psi )
 * is the plasma pressure and g( psi ) the toroidal field function.
 *
 * A Source is exactly that F, and -- unlike the papers, which use an
 * Anderson-accelerated Picard iteration -- MEQ closes the nonlinearity with
 * Newton, so a Source must also supply dF/dpsi. The 1/R on the right hand side
 * belongs to the weak form, not here: F is F as written above.
 *
 * A note on the method names, since one of them is a single letter. The value is
 * f() and the derivative is dFdPsi(): F is the symbol both papers, the manual and
 * the comments in this tree use for this exact quantity, and the house rule that
 * methods start lower case demotes it to f. Spelling it value()/derivative()
 * instead would read more smoothly in isolation but would cut the one thread that
 * ties the code back to eq (2) -- and a source term that quietly disagrees with
 * eq (2) by a factor or a sign is the failure this whole file is arranged to
 * prevent. dFdPsi keeps its capital F for the same reason: it is dF/dpsi, spelled
 * the way it is written in the algorithm notes.
 *
 * As with Profiles, MFEM is deliberately absent; a mfem::Coefficient adapter
 * wraps a Source elsewhere.
 */

namespace meq
{

	/// Vacuum permeability mu0 in SI units, H/m. The conventional 4 pi x 10^-7,
	/// which since the 2019 SI redefinition is a measured rather than an exact
	/// value; the difference is 1e-10 relative and irrelevant here. Sources take
	/// it as a constructor argument so that a run in normalised units can set it
	/// to 1.
	inline constexpr double vacuumPermeability = 4.0e-7*3.14159265358979323846;

	/**
	 * The right hand side F( R, z, psi ) of the Grad-Shafranov equation, and its
	 * derivative with respect to psi.
	 *
	 * Coordinates are cylindrical ( R, z ) in metres, R > 0. z is part of the
	 * interface because a source is allowed to depend on position however it
	 * likes (a manufactured solution does); the physical MHD source does not use
	 * it.
	 */
	class CoilSet;
	class PressureSource;

	/**
	 * ONE TABLE ENTRY'S dF/d( entry ) AT A POINT: @a table indexes the list a
	 * caller handed Source::tableDerivatives(), @a entry numbers that table's
	 * entries as meq::SplineProfile::entries() does. An entry may appear more
	 * than once at a point -- a table F reads through two profiles, as a
	 * neutralising density reads every other species' -- and the shares add.
	 */
	struct TableDerivative
	{
		std::size_t table = 0;
		std::size_t entry = 0;
		double value = 0.0;
	};

	/**
	 * The share of one profile at one point: for every table in @a tables the
	 * profile reads at @a argument, appends dF/d( entry ) given dF/d( value )
	 * and dF/d( slope ) of the profile there -- the chain rule through
	 * Profile::tableWeights(), which is the one thing every source's
	 * tableDerivatives() does with its profiles. @a scratch is the caller's,
	 * so a quadrature loop allocates nothing.
	 */
	void appendTableDerivatives( Profile const &profile, double argument,
	                             double dFdValue, double dFdSlope,
	                             std::vector<SplineProfile const *> const &tables,
	                             std::vector<TableDerivative> &out,
	                             TableWeights &scratch );

	/// The same with a third level, @a dFdCurvature, through the weights of
	/// the curvature dF/dpsi reads as a level (meq::curvatureLevelWeights():
	/// Profile::curvatureWeights(), or under a meq::ContinuousCurvature the
	/// continuous curvature's): what a source's dF/dpsi appends, since it
	/// reads each profile through its curvature too
	/// (Source::tableDerivativesOfDFdPsi()).
	void appendTableDerivatives( Profile const &profile, double argument,
	                             double dFdValue, double dFdSlope, double dFdCurvature,
	                             std::vector<SplineProfile const *> const &tables,
	                             std::vector<TableDerivative> &out,
	                             TableWeights &scratch );

	class Source
	{
		public:

			/**
			 * THE CONDUCTORS THIS SOURCE CARRIES, OR NULL, AND IT EXISTS FOR
			 * ONE QUESTION: IS THIS POINT INSIDE A COIL?
			 *
			 * A magnetic axis is a maximum of `psi`, and so is the O-point of
			 * any conductor carrying current of the plasma's own sign. On a
			 * machine whose coils are meshed INSIDE `Omega` -- which is every
			 * machine MEQ can pose, since no semicircle centred on the axis both
			 * encloses a plasma and excludes the coils near it -- a search for
			 * the axis over the whole field can therefore return a COIL's
			 * O-point, correctly and uselessly. Measured on the diverted machine
			 * of examples/diverted-tokamak.toml -- freegs4e's TestTokamak,
			 * whose P1L carries +1.37e+05 A against an `I_p` of 2.0e+05 A: the
			 * located axis came back at ( 1.0103, -1.1018 ), inside that
			 * conductor, at `psi` = 1.21e-01 where the reference equilibrium's
			 * axis carries 8.3e-02. The reference code never meets this
			 * because its computational box stops at `|z| = 1.0` and its coils
			 * at `|z| = 1.1` are outside it, entering through Green's functions
			 * alone.
			 *
			 * A plasma has no magnetic axis inside a conductor, so the fix is to
			 * drop those candidates -- and that needs the geometry, which lives
			 * with the coils and not with the solver.
			 *
			 * Null is the honest answer for a source with no conductors, and is
			 * the default: a caller must then fall back to whatever it did
			 * before, which is what every fixed-boundary case in this tree does.
			 */
			virtual CoilSet const * conductors() const
			{
				return nullptr;
			}

			virtual ~Source() = default;

			/// F at ( R, z ) for the flux value psi, in the units of eq (2): the
			/// full right hand side numerator, no 1/R applied.
			virtual double f( double radius, double z, double psi ) const = 0;

			/// dF/dpsi at fixed ( R, z ). Required by the Newton solve: it is the
			/// only term the source contributes to the Jacobian, and an error here
			/// does not change the converged answer, it only wrecks (or silently
			/// slows) the convergence to it. Must be the exact derivative of f().
			virtual double dFdPsi( double radius, double z, double psi ) const = 0;

			/**
			 * d2F/dpsi2 AT FIXED ( R, z ), INTO @a out: dFdPsi()'s own exact
			 * derivative. What a reaction-following tau reads for its slope,
			 * tau following c = ( 1/R ) dF/dpsi, so Newton's face term is
			 * differentiated through it (GradShafranovSolver::
			 * setTauFollowsReaction()). Zero outside the plasma, as dFdPsi()
			 * is. Read under a meq::ContinuousCurvature, as the tau reads
			 * dFdPsi(), it is the exact derivative of the dFdPsi() read under
			 * one -- and so are the *OfDFdPsi() families below.
			 *
			 * @return false for a source that cannot answer, which is the
			 *         default; the solver then refuses, naming it, rather than
			 *         differencing dFdPsi().
			 */
			virtual bool d2FdPsi2( double radius, double z, double psi, double &out ) const
			{
				(void)radius; (void)z; (void)psi;
				out = 0.0;
				return false;
			}

			/**
			 * dF/d( entry ) AT FIXED ( R, z, psi ) AND FIXED LABELS, FOR EVERY
			 * ENTRY OF EVERY TABLE IN @a tables F READS HERE:
			 * MANTA-EQUILIBRIUM-PLAN.md section 4.2's dR/dT, at a point. @a out
			 * is cleared and filled; tables are told apart by identity
			 * (meq::SplineProfile::tableWeights()), so a table is one this
			 * source holds -- profileTables() lists them.
			 *
			 * F reads each profile through its value and slope at one argument
			 * -- doublePrime() enters dFdPsi() only -- so a source supplies
			 * dF/d( value ) and dF/d( slope ) of each profile and
			 * appendTableDerivatives() does the rest. Exact: every profile is
			 * linear in its tables, and F's dependence on the values is the
			 * source's own, differentiated analytically or by forward-mode
			 * automatic differentiation (meq::RotatingSource), never
			 * differenced.
			 *
			 * ZERO OUTSIDE THE PLASMA, as f() is: a source's support gate reads
			 * psi and the labels and not the tables, so at fixed psi it does
			 * not move with them and the derivative there is zero exactly.
			 *
			 * @return false for a source that cannot answer, which is the
			 *         default; the solver then refuses rather than differences.
			 */
			virtual bool tableDerivatives( double radius, double z, double psi,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const
			{
				(void)radius; (void)z; (void)psi; (void)tables;
				out.clear();
				return false;
			}

			/// tableDerivatives() with the support's gate not applied, where F
			/// is read inside the plasma whatever the gate says: the cut
			/// rule's inside points. False by default, as tableDerivatives().
			virtual bool tableDerivativesInsidePlasma( double radius, double z, double psi,
			                                           std::vector<SplineProfile const *> const &tables,
			                                           std::vector<TableDerivative> &out ) const
			{
				(void)radius; (void)z; (void)psi; (void)tables;
				out.clear();
				return false;
			}

			/**
			 * tableDerivatives() OF dFdPsi(): d( dF/dpsi )/d( entry ) at fixed
			 * ( R, z, psi ) and fixed labels, laid out as tableDerivatives()'s.
			 * By the symmetry of the mixed derivative it is also the
			 * psi-derivative of tableDerivatives()' own entries, which is what
			 * a reaction-following tau's face term reads of dR/dT
			 * (GradShafranovSolver::addReactionFaceColumns()). dF/dpsi reads
			 * each profile through its value, slope and curvature, so the
			 * chain rule runs through Profile::curvatureWeights() too.
			 * Exact, as tableDerivatives() is; zero outside the plasma.
			 *
			 * @return false for a source that cannot answer, the default.
			 */
			virtual bool tableDerivativesOfDFdPsi( double radius, double z, double psi,
			                                       std::vector<SplineProfile const *> const &tables,
			                                       std::vector<TableDerivative> &out ) const
			{
				(void)radius; (void)z; (void)psi; (void)tables;
				out.clear();
				return false;
			}

			/// tableDerivativesOfDFdPsi() with the support's gate not applied:
			/// the cut rule's inside points. False by default.
			virtual bool tableDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
			                                                   std::vector<SplineProfile const *> const &tables,
			                                                   std::vector<TableDerivative> &out ) const
			{
				(void)radius; (void)z; (void)psi; (void)tables;
				out.clear();
				return false;
			}

			/// Every meq::SplineProfile F reads, appended to @a out, in the
			/// source's own profile order; a table read twice may be listed
			/// twice. The default reads none.
			virtual void profileTables( std::vector<SplineProfile const *> &out ) const
			{
				(void)out;
			}

			/**
			 * Widens @a out by how far reading every profile F reads, for psi
			 * over [ psiLow, psiHigh ] at the labels as they stand, goes past
			 * the profiles' tables -- in each table's own argument. What
			 * GradShafranovSolver::sourceTableReach() asks after a solve.
			 * The default reads no table.
			 */
			virtual void tableReach( double psiLow, double psiHigh, TableReach &out ) const
			{
				(void)psiLow; (void)psiHigh; (void)out;
			}

		protected:
			Source() = default;
			Source( Source const & ) = default;
			Source( Source && ) = default;
			Source & operator=( Source const & ) = default;
			Source & operator=( Source && ) = default;
	};

	/**
	 * The physical MHD source built from a pair of user-supplied profiles:
	 *
	 *     F( R, z, psi ) = mu0 R^2 p'( psi ) + ( g g' )( psi )
	 *
	 * Convention -- read this before wiring up a configuration file, because a
	 * factor or sign error here produces a converged but wrong equilibrium:
	 *
	 *   * The profiles handed in are the *derivative* quantities appearing in F,
	 *     not p and g themselves.
	 *       - pPrime  is dp/dpsi, the pressure gradient with respect to flux, in
	 *         Pa per Wb/rad. Multiplied by mu0 R^2 inside f().
	 *       - ggPrime is the single product g dg/dpsi, in T^2 m^2 per Wb/rad.
	 *         This is what equilibrium files tabulate ("FF'" in EQDSK, where that
	 *         F is this g); it is *not* multiplied by mu0.
	 *   * Storing the products rather than p and g is what keeps the Newton
	 *     derivative honest: no chain rule is needed anywhere, and
	 *
	 *         dF/dpsi = mu0 R^2 p''( psi ) + ( g g' )'( psi )
	 *
	 *     is just prime() of each profile. Had this class stored p and g it would
	 *     have to differentiate a product of interpolants and their derivatives,
	 *     and the Jacobian would stop matching the residual the moment either
	 *     profile's prime() disagreed with a difference of its own values.
	 *   * No sign is applied here. F is the right hand side exactly as written in
	 *     eq (2); with the Solov'ev profiles mu0 p' = -C and g g' = -A, both
	 *     negative, F comes out negative, and that is correct.
	 *   * The profiles are evaluated at the psi passed to f(), unaltered. Profiles
	 *     are tabulated against normalised flux on [ 0, 1 ] (see meq::Profile), so
	 *     whoever builds the Coefficient that feeds this class is responsible for
	 *     normalising the solver's psi the same way the table was built. This
	 *     class does not, because the normalisation moves between Newton iterates
	 *     -- psi on the magnetic axis is part of the solution -- and an MHDSource
	 *     is a fixed function of its arguments. **NormalisedMHDSource below is
	 *     the one to use when the profiles really are in normalised flux**, and it
	 *     is a different object rather than a flag on this one because psi_ax
	 *     becomes an unknown of the non-linear system rather than an input to it.
	 *
	 * Ownership: shared_ptr, so one profile can back several sources and a Source
	 * can outlive the Configuration that parsed it. Neither profile may be null.
	 */
	class MHDSource : public Source
	{
		public:
			/// Build from dp/dpsi and ( g dg/dpsi ). mu0 defaults to the SI value;
			/// pass 1 to work in normalised units. Throws std::invalid_argument if
			/// either profile is null or mu0 is not finite.
			MHDSource( std::shared_ptr<Profile const> pPrime, std::shared_ptr<Profile const> ggPrime, double mu0 = vacuumPermeability );

			/// mu0 R^2 p'( psi ) + ( g g' )( psi ). Independent of z.
			double f( double radius, double z, double psi ) const override;

			/// mu0 R^2 p''( psi ) + ( g g' )'( psi ), i.e. mu0 R^2 times the
			/// pressure profile's prime() plus the g g' profile's prime().
			double dFdPsi( double radius, double z, double psi ) const override;
			/// mu0 R^2 p'''( psi ) + ( g g' )''( psi ): the profiles' doublePrime().
			bool d2FdPsi2( double radius, double z, double psi, double &out ) const override;
			void tableReach( double psiLow, double psiHigh, TableReach &out ) const override;

			/// mu0 R^2 through p', one through g g', both at psi.
			bool tableDerivatives( double radius, double z, double psi,
			                       std::vector<SplineProfile const *> const &tables,
			                       std::vector<TableDerivative> &out ) const override;
			/// The same through each profile's slope.
			bool tableDerivativesOfDFdPsi( double radius, double z, double psi,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const override;
			void profileTables( std::vector<SplineProfile const *> &out ) const override;

			/// The dp/dpsi profile.
			Profile const & pPrime() const;

			/// The g dg/dpsi profile.
			Profile const & ggPrime() const;

			/// The permeability this source multiplies R^2 p' by.
			double mu0() const;

		private:
			std::shared_ptr<Profile const> pPrimeProfile;
			std::shared_ptr<Profile const> ggPrimeProfile;
			double permeability;
	};

	/**
	 * THE SHAPE OF THE PLASMA SUPPORT, which NormalisedSource::insidePlasma()
	 * tests a point against once setPlasmaSupport() is on.
	 *
	 * **A TOKAMAK NEEDS ONE BOUND AND A MIRROR NEEDS THREE**, and that is the
	 * whole reason this is an enumeration rather than an extra test applied to
	 * everyone.
	 *
	 *   - In a tokamak `psi_ax` is the EXTREMUM of `psi`, so `Psi <= 1` holds
	 *     everywhere by construction and the support is `Psi > 0` alone. It
	 *     must STAY alone: `psi_h` can overshoot the located `psi_ax` by a
	 *     discretisation error, and a `Psi <= 1` imposed there would switch the
	 *     source off in a ring around the magnetic axis.
	 *
	 *   - A mirror has no axis. Its plasma is an ANNULUS between two prescribed
	 *     flux surfaces, `psi_ax` the inner label and `psi_bnd` the outer, so
	 *     `Psi > 0` alone admits everything inside the inner surface down to
	 *     `R = 0` -- and the profiles EXTEND (meq::SplineProfile's
	 *     continuation, flat within a tenth of the span), so the source there
	 *     sits near its inner-edge value rather than vanishing. And flux is not a function of
	 *     `z` along a tube: beyond the throat the same `Psi` recurs in the
	 *     expander, where the centrifugal potential no longer confines and the
	 *     density is, within this model, zero. M-168 measured geq's flux-only
	 *     mask putting the end-plane current five orders above the midplane's.
	 *
	 * The `|z|` bound is a PRESCRIBED modelling approximation, not a solved
	 * one, and a cutoff through a region still carrying current is a jump in
	 * `F`. GradShafranovSolver::checkAxialCutoff() reports the current density
	 * reached there so that the approximation is visible on every answer.
	 */
	enum class PlasmaSupportShape
	{
		/// `Psi > 0`. A tokamak's, and the default.
		OneSided,
		/// `0 < Psi <= 1` and `|z| <= axialEdge`. A mirror's. Pointwise and
		/// bounded on every side, so it needs no connectivity test -- see
		/// GradShafranovSolver::PlasmaConnectivity for why XP-1's fill is off.
		Box
	};

	/**
	 * THE FIELD ALONG THE MIDPLANE, `z = 0`, AT THE SOLVER'S CURRENT ITERATE:
	 * `psi( R, 0 )` and `dpsi/dR` there, both PHYSICAL flux and TOTAL flux --
	 * the remainder plus any subtracted conductor field.
	 *
	 * What a source in meq::RotatingSource::Gauge::Midplane reads to find each
	 * flux surface's midplane crossing.
	 *
	 * **`dpsi/dR` IS READ OFF THE SOLVED `q`, NOT DIFFERENCED**, as
	 * `R q_R( R, 0 )` since `grad_bar( psi ) = R q`: `q` is an unknown at the
	 * same order as `psi`, so the slope costs no accuracy the value has.
	 *
	 * @return false where `( R, 0 )` is not in the domain; the outputs are then
	 *         unread.
	 */
	using MidplaneField = std::function<bool( double radius, double &psi,
	                                          double &dPsiDR )>;

	/**
	 * A source whose profiles are functions of NORMALISED flux,
	 *
	 *     Psi = ( psi - psi_bnd ) / ( psi_ax - psi_bnd )
	 *
	 * which is how refs/GourdainContour.pdf section V eq (39) poses them, how
	 * meq::Profile is tabulated, and how every equilibrium code specifies an
	 * equilibrium. MEQ solves the fixed-boundary problem with psi = 0 on Gamma,
	 * so psi_bnd is zero and Psi = psi / psi_ax throughout; free boundary makes
	 * psi_bnd an unknown too, and this interface is where that will go.
	 *
	 * WHY THIS IS NOT JUST AN MHDSource WITH A SCALED ARGUMENT, which is the
	 * whole reason it needs a class of its own. psi_ax is psi on the magnetic
	 * axis, which is to say max psi over the domain -- a GLOBAL FUNCTIONAL OF THE
	 * SOLUTION, not data. Three consequences, each of which was measured before
	 * it was believed:
	 *
	 *   * FIXING psi_ax DOES NOT APPROXIMATE THE PROBLEM, IT REPLACES IT. Hand
	 *     the solver a psi_ax the solution does not reach and the profile is
	 *     never sampled: with psi_ax = 1 on the standard box a peaked pressure
	 *     drove solutions that agreed to every digit at amplitudes 1 and 512,
	 *     because Psi never exceeded 0.0013 and a Psi^(nu-1) gradient is then
	 *     1e-9 of itself.
	 *
	 *   * THE SELF-CONSISTENT PROBLEM IS NOT THE psi_ax-PARAMETERISED ONE. With
	 *     psi_ax held fixed the equation has a small solution that Newton finds
	 *     from zero and a large one that is the equilibrium; only the large one
	 *     satisfies max psi = psi_ax. Closing the loop with an outer iteration on
	 *     psi_ax does not fix that -- the outer map has a pole beside its own
	 *     fixed point, and it falls off the branch.
	 *
	 *   * SO psi_ax BELONGS INSIDE THE RESIDUAL, as an unknown of the non-linear
	 *     system, where the Jacobian can see the non-local terms it contributes.
	 *     GradShafranovSolver::setSource( NormalisedSource &, double ) is what
	 *     does that, and the solver -- not the caller -- owns the value from then
	 *     on: it calls setNormalisation() before every residual evaluation.
	 *
	 * A source of this kind necessarily has the form F( R, z, psi ) =
	 * H( R, z, psi/psi_ax )/psi_ax, and the solver relies on nothing beyond
	 * f() and dFdPsi() answering for whatever normalisation was last set.
	 */
	class NormalisedSource : public Source
	{
		public:
			/// Set psi on the magnetic axis. The next calls to f() and dFdPsi()
			/// must answer for this value. Called by the solver once per residual
			/// evaluation, so it has to be cheap and must not allocate.
			///
			/// @throws std::invalid_argument if @a psiAxis is not finite or is
			///         zero: Psi = psi/psi_ax is undefined there, and a solver
			///         that has wandered onto psi_ax = 0 should say so rather than
			///         return infinities.
			/// **THE BOUNDARY FLUX IS A SECOND NORMALISATION AND IT USED TO BE
			/// ASSUMED ZERO.** The profiles are functions of
			///
			///     Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd )
			///
			/// and MEQ's fixed-boundary problem has psi = 0 on Gamma, so
			/// psi_bnd vanished and this class was written as Psi = psi/psi_ax.
			/// Free boundary makes it an unknown as well -- the flux at the
			/// limiter contact or the X-point -- and FB-3 is a SECOND border
			/// row of the same shape as psi_ax's.
			///
			/// The one-argument form below keeps psi_bnd = 0 and is what every
			/// fixed-boundary caller wants.
			///
			/// @throws std::invalid_argument if either is not finite, or if the
			///         SPAN psi_ax - psi_bnd is zero: Psi is undefined there,
			///         and a solver that has wandered onto it should say so
			///         rather than return infinities.
			virtual void setNormalisation( double psiAxis,
			                               double psiBoundary ) = 0;

			/// psi_bnd = 0, the fixed-boundary case.
			void setNormalisation( double psiAxis )
			{
				setNormalisation( psiAxis, 0.0 );
			}

			/// The axis value the next f() and dFdPsi() will use.
			virtual double normalisation() const = 0;

			/**
			 * CONFINE THE SOURCE TO THE PLASMA, which is what makes the support
			 * MOVE with the solution and is the whole of FB-4's
			 * `chi_{Omega_p( psi )}`.
			 *
			 * The plasma is where the normalised flux is positive,
			 * `Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd ) > 0`, and outside it
			 * `F` and `dF/dpsi` are ZERO. That is all the moving support needs
			 * from a source: nothing here knows where the boundary is, and the
			 * boundary is not an input -- it is wherever `psi` currently puts
			 * it, so it moves as Newton moves and converges as `psi` converges.
			 * That is the default PlasmaSupportShape::OneSided; a mirror's
			 * support is a box, and setPlasmaSupportShape() is how it is asked
			 * for.
			 *
			 * **OFF BY DEFAULT**, so every fixed-boundary caller is untouched.
			 * There the domain IS the plasma, `Psi > 0` throughout by
			 * construction, and switching this on would change nothing except
			 * to put a branch in the inner loop.
			 *
			 * **AND IT IS THE POINTWISE TEST, NOT A CONNECTIVITY ONE.**
			 * `{ Psi > 0 }` can pick up private-flux regions beyond an X-point
			 * and pockets near the coils, which are not the plasma; CEDRES++
			 * needs a connectivity test for exactly this, and
			 * meq::PlasmaComponent is MEQ's, applied by the solver on top of
			 * this one. On its own this is a limiter plasma's support, and a
			 * diverted one's only while the search region excludes the private
			 * flux.
			 *
			 * The DIRECTION this is wrong in is specific: the private
			 * flux region is the sector OPPOSITE the plasma across the saddle,
			 * so it carries Psi > 0 by value and this test switches the source
			 * ON there. A diverted run would converge and would describe a
			 * machine with a second current channel under the divertor.
			 *
			 * **A PRECONDITION ON THE FIXED RULE, MEASURED RATHER THAN
			 * ASSUMED.** The profiles must vanish at the plasma edge --
			 * `p'( 0 ) = 0` -- or Newton does not converge at all. With
			 * `p'( 0 ) != 0` the source JUMPS across the edge, so the assembled
			 * residual is discontinuous in the unknowns and there is no Jacobian
			 * to iterate with: measured, it fails at every degree and every
			 * mesh, from the exact solution, and under PicardThenNewton. The
			 * exact cut rule (GradShafranovSolver::setCutPlasmaEdge(), library
			 * only until EDGE-NEWTON-PLAN.md CE-5) integrates the jump and
			 * carries its derivative, and solves it. See CLAUDE_FB.md's *At
			 * j = 0 the question does not arise*.
			 */
			/// **VIRTUAL, AND THAT IS NOT DECORATION.** A source that WRAPS
			/// another -- meq::CoilAugmentedNormalisedSource is the one in
			/// this tree -- evaluates the plasma term through the source it
			/// holds, so it is the HELD source's flag that insidePlasma()
			/// consults. Non-virtual, a caller holding a NormalisedSource &
			/// would set the wrapper's flag, the wrapper's f() would delegate
			/// to a plasma source still unconfined, and the moving support
			/// would silently do nothing. An override forwards; this base is
			/// what an override calls to keep plasmaSupport() honest.
			virtual void setPlasmaSupport( bool confined )
			{
				confinedToPlasma = confined;
			}

			/// Whether setPlasmaSupport() is on.
			bool plasmaSupport() const
			{
				return confinedToPlasma;
			}

			/**
			 * **CONFINE THE SOURCE TO A BOX IN `( Psi, z )`, WHICH IS A
			 * MIRROR'S SUPPORT**: `0 < Psi <= 1` and `|z| <= axialEdge`.
			 * meq::PlasmaSupportShape says why a tokamak must not get it.
			 *
			 * **IT SWITCHES THE SUPPORT ON AS WELL, AND THAT IS DELIBERATE.**
			 * A box is a confinement; one that waited for a separate
			 * setPlasmaSupport( true ) would be a flag that happens to be false
			 * the day a caller forgets it, and the source would then fill
			 * `R = 0` and the expander with no message -- the defect shape
			 * CLAUDE_FLOW.md records for ConfineToPlasma on this same source.
			 * setPlasmaSupport( false ) afterwards still switches the gate off
			 * entirely, which is how a test runs the same source unconfined.
			 *
			 * PlasmaSupportShape::OneSided puts the tokamak's support back and
			 * leaves setPlasmaSupport() as it was; @a axialEdge is not read.
			 *
			 * **VIRTUAL, FOR THE REASON setPlasmaSupport() IS.** A wrapper
			 * evaluates the profiles through the source it holds, so it is the
			 * HELD source's shape that insidePlasma() consults, and
			 * meq::CoilAugmentedNormalisedSource forwards.
			 *
			 * @param axialEdge the throat, in metres, measured from `z = 0`.
			 * @throws std::invalid_argument for PlasmaSupportShape::Box with an
			 *         @a axialEdge that is not finite and positive. **An
			 *         infinite edge is refused rather than read as "no axial
			 *         bound"**: a mirror support without one is geq's
			 *         flux-only mask, which is what M-168 measured going wrong,
			 *         so asking for it should take more than a default.
			 */
			virtual void setPlasmaSupportShape( PlasmaSupportShape shape,
			                                    double axialEdge = 0.0 );

			/// The shape insidePlasma() tests against. OneSided unless
			/// setPlasmaSupportShape() said otherwise.
			PlasmaSupportShape plasmaSupportShape() const
			{
				return supportShape;
			}

			/// The `|z|` bound of a PlasmaSupportShape::Box support. Infinite
			/// under OneSided, where nothing reads it.
			double plasmaSupportAxialEdge() const
			{
				return axialEdgeValue;
			}

			/**
			 * A BOX WHOSE ENDS ARE THE MESH'S, NOT THE POINTWISE TEST
			 * `|z| <= z_edge` (EDGE-NEWTON-PLAN.md section 1.9, assumption 2).
			 * The generator meshes each end, the plane `|z| = z_edge` from the
			 * axis to the arc (meq::throatPlane()), and tags the elements beyond
			 * it, and the solver keeps the source off them by element
			 * (GradShafranovSolver::setPlasmaExclusion()); this switches the
			 * pointwise test off, so the two cannot disagree on a point of an
			 * element the end's faces bound.
			 * Off by default. Virtual for the reason setPlasmaSupport() is.
			 */
			virtual void setAxialBoundByElement( bool byElement )
			{
				axialByElement = byElement;
			}

			/// @see setAxialBoundByElement
			bool axialBoundByElement() const
			{
				return axialByElement;
			}

			/**
			 * True where the plasma is, with `Psi` built from the normalisation
			 * the source currently carries: `Psi > 0` under the default
			 * PlasmaSupportShape::OneSided, and `0 < Psi <= 1` with
			 * `|z| <= axialEdge` under PlasmaSupportShape::Box.
			 *
			 * Always true when setPlasmaSupport() is off, so a subclass may call
			 * it unconditionally and a fixed-boundary solve pays one comparison.
			 *
			 * **IT TAKES f()'s ARGUMENTS, IN f()'s ORDER, AND THERE IS NO
			 * FLUX-ONLY FORM.** The box needs `z`, and a one-argument overload
			 * would be a gate that silently skips the axial bound for whichever
			 * caller still used it. `radius` is unused today and is there so
			 * that a call site reads as the f() it guards -- two adjacent
			 * doubles transposed would compile.
			 *
			 * THE SIGN OF THE SPAN IS NOT ASSUMED. `psi_ax - psi_bnd` is
			 * negative wherever `F` is single-signed negative -- every Solov'ev
			 * fixture in this tree has its magnetic axis at an interior MINIMUM,
			 * which CriticalPoints.hpp records as the reason findAxis() seeds
			 * from both nodal extremes -- and on EVERY mirror, where the inner
			 * label is the smaller flux. So the one-sided test is on the PRODUCT
			 * rather than on the difference, and the box's upper bound is
			 * written in `Psi` itself rather than as an inequality on `psi`,
			 * which would have to know which way round the span is.
			 */
			bool insidePlasma( double radius, double z, double psi ) const
			{
				(void)radius;
				if ( !confinedToPlasma )
					return true;
				return supportAdmits( z, psi, supportAxis(), supportBoundary() );
			}

			/**
			 * **THE SHAPE'S TEST ITSELF, AT LABELS THE CALLER NAMES**, whether
			 * or not setPlasmaSupport() is on: `Psi > 0` under
			 * PlasmaSupportShape::OneSided, `0 < Psi <= 1` with
			 * `|z| <= axialEdge` under PlasmaSupportShape::Box.
			 *
			 * insidePlasma() is this at the support's own edge behind the
			 * confinement switch, and it exists separately for a diagnostic
			 * that asks where the plasma WOULD be at the solver's converged
			 * labels -- GradShafranovSolver::checkAxisSource() -- which must
			 * read the same rule as the gate and not a copy of half of it. A
			 * one-sided copy reports a mirror's axis inside a plasma the box
			 * excludes.
			 */
			bool supportAdmits( double z, double psi, double axis,
			                    double boundary ) const
			{
				double const span = axis - boundary;
				if ( supportShape == PlasmaSupportShape::OneSided )
					return ( psi - boundary )*span > 0.0;

				// PlasmaSupportShape::Box. A NaN z or Psi fails every
				// comparison below and is outside, which is the safe side.
				if ( !axialByElement && !( std::abs( z ) <= axialEdgeValue ) )
					return false;
				double const normalised = ( psi - boundary )/span;
				return normalised > supportLowerValue && normalised <= supportUpperValue;
			}

			/**
			 * A BOX'S RANGE IN `Psi`, ( lower, upper ], in place of ( 0, 1 ]:
			 * where a smooth extension past the labels
			 * (SMOOTH-LABEL-EXTENSION-PLAN.md, meq::LabelExtensionProfile) puts
			 * the profiles' zeros. The labels are unchanged; only where F is
			 * allowed to be nonzero moves, to where it vanishes to the
			 * extension's order. Virtual for the reason setPlasmaSupport() is.
			 *
			 * @throws std::invalid_argument unless lower <= 0 < 1 <= upper,
			 *         both finite.
			 */
			virtual void setPlasmaSupportRange( double lower, double upper );

			/// @see setPlasmaSupportRange
			double plasmaSupportLower() const
			{
				return supportLowerValue;
			}

			/// @see setPlasmaSupportRange
			double plasmaSupportUpper() const
			{
				return supportUpperValue;
			}

			/**
			 * **HOLD THE EDGE THE SUPPORT TEST USES, SO THE SUPPORT STOPS
			 * MOVING WITHIN A NEWTON WHILE `psi_ax` AND `psi_bnd` STAY UNKNOWNS
			 * OF IT.** XP-2; CLAUDE_FB.md's stage table.
			 *
			 * With the support live, `F`'s on/off region is a functional of the
			 * iterate through this class's own pointwise test -- so it moves
			 * every residual, and its derivative is a surface term the Jacobian
			 * does not carry. The answer is the one this tree already
			 * applies to the bounding POINT: fix the topology within a solve and
			 * re-decide between solves.
			 *
			 * **MEASURED, THAT IS THE LIVE HAZARD AND THE OTHER ONE IS NOT.**
			 * On the diverted machine, one key changed and nothing else: with
			 * the support moving the bootstrap solve stalls at the 200 cap, and
			 * with `setPlasmaSupport()` off -- at the IDENTICAL pin -- it
			 * converges in 21 steps. `MEASUREMENTS.md` M-82.
			 *
			 * This freezes the THRESHOLD and not the region: `psi` still moves,
			 * so `{ Psi > 0 }` still moves with it. Freezing the region as well
			 * is the solver's half, since the connected component is the
			 * solver's -- `meq::GradShafranovSolver::setPlasmaSupportFrozen`.
			 *
			 * **VIRTUAL, AND FOR THE REASON setPlasmaSupport() IS.** A source
			 * that WRAPS another evaluates the profiles through the source it
			 * holds, so it is the HELD source's frozen edge that its
			 * insidePlasma() consults. Non-virtual, a caller holding a
			 * `NormalisedSource &` would freeze the wrapper and the wrapped
			 * source would go on moving -- silently, which is the whole shape of
			 * the defect this exists to remove. An override forwards; this base
			 * is what an override calls to keep plasmaEdgeIsFrozen() honest.
			 *
			 * **INERT UNLESS setPlasmaSupport() IS ON**, since insidePlasma()
			 * returns true before it reaches either value.
			 */
			virtual void freezePlasmaEdge( double axis, double boundary )
			{
				frozenAxis = axis;
				frozenBoundary = boundary;
				edgeIsFrozen = true;
			}

			/// Put the support test back on the normalisation the source
			/// carries. @see freezePlasmaEdge
			virtual void thawPlasmaEdge()
			{
				edgeIsFrozen = false;
			}

			/// Whether freezePlasmaEdge() is in force.
			bool plasmaEdgeIsFrozen() const
			{
				return edgeIsFrozen;
			}

			/// The axis value the support test uses: the frozen one where
			/// freezePlasmaEdge() is in force and the live normalisation
			/// otherwise.
			///
			/// **ASK THIS RATHER THAN normalisation() WHEREVER THE QUESTION IS
			/// WHERE THE PLASMA IS**, which is not the same question as what the
			/// profiles are scaled by. The connected-component fill reads the
			/// same field, and a fill taken at the live edge under a frozen
			/// pointwise test would disagree with it element by element.
			double supportAxis() const
			{
				return edgeIsFrozen ? frozenAxis : normalisation();
			}

			/// @see supportAxis
			double supportBoundary() const
			{
				return edgeIsFrozen ? frozenBoundary : boundaryNormalisation();
			}

			/**
			 * `F` WITH THE PLASMA TERM SWITCHED OFF: what this source is worth
			 * on a mesh element the plasma's connected component does not
			 * reach.
			 *
			 * WHY IT EXISTS. insidePlasma() is a POINTWISE test on the value and
			 * carries no connectivity, so `{ Psi > 0 }` is a level set and not
			 * the plasma -- across an X-point the private flux region carries
			 * Psi > 0 too, and even on a LIMITER case the level psi = psi_bnd
			 * cuts the domain into as many lobes as it likes. XP-1's answer is a
			 * face-neighbour flood fill from the element holding psi_ax, and a
			 * fill needs a mesh, so it is computed SOLVER-side and applied
			 * element by element by meq::SourceIntegrator.
			 *
			 * THE ELEMENT-LEVEL TEST CANNOT SIMPLY ZERO f(), AND THAT IS WHAT
			 * THIS METHOD IS FOR. A coil sits in the vacuum region by
			 * construction, so a wrapped source's `f()` is a SUM of which only
			 * the plasma half is confined -- CLAUDE.md records that "the order
			 * the sum is taken in is what puts the coil outside the support",
			 * and zeroing the sum would switch off every conductor in the
			 * machine wherever the fill did not reach. So the solver asks for
			 * this instead of assuming zero.
			 *
			 * The default is zero, which is right for every source whose f() is
			 * the plasma term alone. A source that adds anything NOT confined to
			 * the plasma must override -- meq::CoilAugmentedNormalisedSource
			 * does, returning the coil term -- and that is the same forwarding
			 * obligation setPlasmaSupport() and normalisationDerivatives()
			 * carry, met from the same direction and for the same reason.
			 *
			 * The other four quantities need no equivalent: dFdPsi(),
			 * scaledF(), scaledDFdPsi() and normalisationDerivatives() are all
			 * about the plasma alone -- a coil current is amperes and depends on
			 * no flux -- so outside the component they are zero and the solver
			 * simply skips the element.
			 *
			 * @param R,z the point. There is no psi argument on purpose: what
			 *        survives out here does not depend on the solution, and one
			 *        that did would be a plasma term by another name.
			 */
			virtual double fOutsidePlasma( double radius, double z ) const
			{
				(void)radius; (void)z;
				return 0.0;
			}

			/**
			 * WHETHER fInsidePlasma(), dFdPsiInsidePlasma() AND edgeJump() ARE
			 * IMPLEMENTED: what an exact cut rule at the plasma edge needs from
			 * a source (EDGE-NEWTON-PLAN.md section 5.1). False here; true for
			 * meq::NormalisedMHDSource, and forwarded by
			 * meq::CoilAugmentedNormalisedSource. A solver asked for the cut
			 * rule refuses a source that answers false.
			 */
			virtual bool admitsCutEdge() const
			{
				return false;
			}

			/**
			 * `F` AND `dF/dpsi` AS IF THE POINT WERE INSIDE THE PLASMA: the
			 * support's pointwise gate is not applied.
			 *
			 * A cut rule's inside points are inside by construction, and the
			 * gate at a point within round-off of the edge could flip, which
			 * is a jump of the size the rule exists to remove. So the cut
			 * rule's caller asks for the inside value, and nothing reads the
			 * gate at those points. Anything this source adds that is not
			 * confined -- a coil term -- is in the sum, as in f().
			 *
			 * @throws std::logic_error unless admitsCutEdge().
			 */
			virtual double fInsidePlasma( double radius, double z, double psi ) const;

			/// @see fInsidePlasma
			virtual double dFdPsiInsidePlasma( double radius, double z, double psi ) const;

			/// Source::d2FdPsi2() with the support's gate not applied: the
			/// slope of the reaction a following tau reads where the cut rule
			/// classifies a face point inside. False by default.
			virtual bool d2FdPsi2InsidePlasma( double radius, double z, double psi, double &out ) const
			{
				(void)radius; (void)z; (void)psi;
				out = 0.0;
				return false;
			}

			/**
			 * `[F]`, THE JUMP ACROSS THE PLASMA EDGE: `F` from inside at the
			 * edge's own flux, less fOutsidePlasma(). EDGE-NEWTON-PLAN.md
			 * section 1.4's edge term is this, over `|grad psi|`, on the
			 * surface rule.
			 *
			 * The edge is where the support test changes sign, the flux
			 * supportBoundary(), so this is `lambda P( R, 0 )/sigma` on a live
			 * support. It is a function of position -- `mu0 R^2 p'( 0 )` varies
			 * along the edge -- and zero exactly where the profiles vanish
			 * there, which is every `j >= 1`. A coil term cancels out of it, so
			 * a wrapper forwards rather than differencing its sum.
			 *
			 * @throws std::logic_error unless admitsCutEdge().
			 */
			virtual double edgeJump( double radius, double z ) const
			{
				return fInsidePlasma( radius, z, supportBoundary() ) - fOutsidePlasma( radius, z );
			}

			/**
			 * `[F]` AT A BOX'S INNER LABEL, `Psi = 1` (PlasmaSupportShape::
			 * Box): `F` from inside at the inner label's own flux,
			 * supportAxis(), less fOutsidePlasma(). EDGE-NEWTON-PLAN.md
			 * section 1.9: the box's plasma lies between two labels, and at
			 * `j = 0` the source jumps at both, so each is an edge with its
			 * own jump. Zero where the profiles vanish at `Psi = 1`. A coil
			 * term cancels out of it, so a wrapper forwards.
			 *
			 * @throws std::logic_error unless admitsCutEdge().
			 */
			virtual double innerEdgeJump( double radius, double z ) const
			{
				return fInsidePlasma( radius, z, supportAxis() ) - fOutsidePlasma( radius, z );
			}

			/**
			 * THE BORDERS' INTEGRANDS AS IF THE POINT WERE INSIDE THE PLASMA,
			 * for the cut rule's inside points as fInsidePlasma() is for the
			 * residual's (EDGE-NEWTON-PLAN.md section 1.5): scaledF() and
			 * scaledDFdPsi(), the plasma term alone, and
			 * normalisationDerivatives(), with the support's gate not applied.
			 * The edge's jump of the plasma term is edgeJump(), a coil term
			 * cancelling out of it.
			 *
			 * @throws std::logic_error unless admitsCutEdge().
			 */
			virtual double scaledFInsidePlasma( double radius, double z, double psi ) const
			{
				return fInsidePlasma( radius, z, psi );
			}

			/// @see scaledFInsidePlasma
			virtual double scaledDFdPsiInsidePlasma( double radius, double z, double psi ) const
			{
				return dFdPsiInsidePlasma( radius, z, psi );
			}

			/// @see scaledFInsidePlasma
			virtual void normalisationDerivativesInsidePlasma( double radius, double z, double psi,
			                                                   double &dFdAxis, double &dFdBoundary ) const;

			/**
			 * F's DERIVATIVES IN R AND IN z AT FIXED psi, as fInsidePlasma()
			 * reads F, exactly: what the cut rule's own derivative reads at its
			 * moving points (meq::SourceIntegrator::ruleMotion(),
			 * EDGE-NEWTON-PLAN.md section 1.4). Exact because that sum
			 * cancels down to an interface flux, so an error in them returns
			 * amplified, about 4e6 times on the three-species mirror
			 * (MEASUREMENTS.md M-574); every source MEQ ships is a closed form
			 * or a table with its own derivatives, and SourceTests,
			 * RotatingSourceTests and CoilsTests hold each against a ladder of
			 * fourth-order differences.
			 *
			 * @throws std::logic_error unless admitsCutEdge().
			 */
			virtual void fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
			                                  double &dFdZ ) const;

			/// scaledFInsidePlasma()'s, the plasma term's alone.
			/// @see fInsidePlasmaSlopes
			virtual void scaledFInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
			                                        double &dFdZ ) const
			{
				fInsidePlasmaSlopes( radius, z, psi, dFdR, dFdZ );
			}

			/// fOutsidePlasma()'s: zero, as it is, where nothing survives
			/// outside the plasma.
			virtual void fOutsidePlasmaSlopes( double radius, double z, double &dFdR, double &dFdZ ) const
			{
				(void)radius; (void)z;
				dFdR = 0.0;
				dFdZ = 0.0;
			}

			/// What evaluateInsidePlasma() answers; the parts not asked for
			/// are left as they were.
			struct InsideEvaluation
			{
				double f = 0.0;
				double dFdPsi = 0.0;
				double dFdR = 0.0;
				double dFdZ = 0.0;
				double dFdAxis = 0.0;
				double dFdBoundary = 0.0;
			};

			/// Which parts evaluateInsidePlasma() is asked for, or-ed.
			enum InsidePart : unsigned
			{
				InsideValue = 1u,        ///< f
				InsideReaction = 2u,     ///< dFdPsi
				InsideSlopes = 4u,       ///< dFdR, dFdZ
				InsideLabels = 8u        ///< dFdAxis, dFdBoundary
			};

			/**
			 * fInsidePlasma(), dFdPsiInsidePlasma(), fInsidePlasmaSlopes() AND
			 * normalisationDerivativesInsidePlasma() AT ONE POINT, those of
			 * @a parts, each equal to the separate call's to the bit: what the
			 * cut rule reads at each of its inside points. The default makes
			 * the separate calls; a source whose quantities share one closure
			 * answers from one evaluation of it
			 * (meq::NormalisedRotatingSource), and a class deriving from one
			 * that overrides any of the four separate calls must override
			 * this too, or the cut rule reads the base's.
			 *
			 * @throws std::logic_error unless admitsCutEdge().
			 */
			virtual void evaluateInsidePlasma( double radius, double z, double psi, unsigned parts,
			                                   InsideEvaluation &out ) const
			{
				if ( parts & InsideValue )
					out.f = fInsidePlasma( radius, z, psi );
				if ( parts & InsideReaction )
					out.dFdPsi = dFdPsiInsidePlasma( radius, z, psi );
				if ( parts & InsideSlopes )
					fInsidePlasmaSlopes( radius, z, psi, out.dFdR, out.dFdZ );
				if ( parts & InsideLabels )
					normalisationDerivativesInsidePlasma( radius, z, psi, out.dFdAxis, out.dFdBoundary );
			}

			/**
			 * dF/d(psi_ax) and dF/d(psi_bnd) AT FIXED psi, analytically.
			 *
			 * WHY THIS EXISTS. The bordered Newton's COLUMN is dR/ds, the
			 * derivative of the residual with respect to a normalisation, and
			 * solveWithNormalisation() obtains it by a CENTRAL DIFFERENCE of two
			 * full residual evaluations. The row is exact under NPC -- psi_ax's
			 * is -e_j and psi_bnd's is too -- so the column is the only
			 * differenced thing left, and it is what floors the iteration:
			 * measured on the half-disc, a coupled solve descends to about 3e-09
			 * and then sits there for as many iterations as it is given, which
			 * is the difference's own accuracy and not the discretisation's.
			 *
			 * AND IT IS WORSE THAN A FLOOR WHEN THE SUPPORT MOVES.
			 * setPlasmaSupport() makes the edge a function of the normalisation,
			 * so perturbing s by a step moves the edge across quadrature points,
			 * and a central difference then STRADDLES a kink rather than
			 * measuring a derivative. An analytic value straddles nothing: it is
			 * evaluated pointwise at the current state, and outside the plasma
			 * it is zero for the same reason f() is.
			 *
			 * @return false if the source cannot supply these, in which case the
			 *         solver differences the column as before. Deliberately NOT
			 *         pure: this is an optimisation of the Jacobian and never of
			 *         the answer, so a source that has not implemented it must
			 *         keep working rather than fail to compile.
			 *
			 * PRECONDITION, AND IT IS THE SAME ONE dFdPsi() CARRIES. With a
			 * moving support the true derivative of the assembled residual picks
			 * up a SURFACE term where the edge sweeps, and that term vanishes
			 * exactly when the profiles vanish at the edge. So this is the
			 * derivative of the assembled residual when p'( 0 ) = 0 and is
			 * missing a term when it is not -- which is the condition
			 * setPlasmaSupport() already documents as its precondition.
			 */
			virtual bool normalisationDerivatives( double radius, double z, double psi,
			                                       double &dFdAxis,
			                                       double &dFdBoundary ) const
			{
				(void)radius; (void)z; (void)psi;
				(void)dFdAxis; (void)dFdBoundary;
				return false;
			}

			/**
			 * normalisationDerivatives() OF dFdPsi(): d( dF/dpsi )/d( psi_ax )
			 * and d( dF/dpsi )/d( psi_bnd ) at fixed psi, which by the symmetry
			 * of the mixed derivative are normalisationDerivatives()' own
			 * psi-derivatives: what a reaction-following tau's face term
			 * reads of the label columns. The labels move the profiles'
			 * argument, so this reads one level past dFdPsi() -- d2FdPsi2()'s.
			 * Zero outside the plasma.
			 *
			 * @return false for a source that cannot answer, the default; the
			 *         solver then refuses, naming it.
			 */
			virtual bool normalisationDerivativesOfDFdPsi( double radius, double z, double psi,
			                                               double &dAxis, double &dBoundary ) const
			{
				(void)radius; (void)z; (void)psi;
				dAxis = 0.0;
				dBoundary = 0.0;
				return false;
			}

			/// normalisationDerivativesOfDFdPsi() with the support's gate not
			/// applied: the cut rule's inside points. False by default.
			virtual bool normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
			                                                           double &dAxis, double &dBoundary ) const
			{
				(void)radius; (void)z; (void)psi;
				dAxis = 0.0;
				dBoundary = 0.0;
				return false;
			}

			/**
			 * SCALE THE PLASMA TERM, so that the TOTAL PLASMA CURRENT can be
			 * prescribed instead of the profile amplitude.
			 *
			 * WHY THIS EXISTS, AND IT IS NOT A CONVENIENCE. With the amplitude
			 * fixed, a confined equilibrium is a non-linear EIGENVALUE problem:
			 * writing `p' ~ A Psi^j`, the equation reduces to
			 * `Delta* u = -Lambda u^j (...)` with `Lambda = A/span^2`, so
			 * `Lambda` has to be an eigenvalue of the linearised operator ON THE
			 * PLASMA REGION -- and the region is itself unknown. Scaling `A`
			 * therefore changes nothing, because `span` moves with `sqrt( A )`
			 * and the reaction ratio is amplitude-independent; measured, and the
			 * same statement CLAUDE.md records for the high-beta source.
			 *
			 * Prescribing `I_p` and solving for this scale turns that balance
			 * into an ordinary unknown of the same bordered Newton. It is what
			 * CEDRES++ and FreeGS both do -- `ConstrainBetapIp` is FB-6's
			 * reference model (CLAUDE_FB.md, *FB-6's test problem*) -- and it is
			 * why every production free-boundary code asks for a current rather
			 * than for an amplitude.
			 *
			 * VIRTUAL FOR THE REASON setPlasmaSupport() IS: a wrapper must
			 * forward it to the source that evaluates the profiles, and
			 * meq::CoilAugmentedNormalisedSource does. **A coil is not scaled**
			 * -- its current is amperes and is prescribed input, so the scale
			 * multiplies the plasma term alone.
			 */
			virtual void setCurrentScale( double scale )
			{
				currentScaleValue = scale;
			}

			/// The scale in force. One unless it has been set.
			virtual double currentScale() const
			{
				return currentScaleValue;
			}

			/**
			 * The part of `f()` that carries setCurrentScale()'s factor, and its
			 * `psi`-derivative.
			 *
			 * These are `f()` and `dFdPsi()` for an ordinary plasma source and
			 * are NOT for a wrapped one: a coil-augmented source's `f()` is the
			 * sum, and the current constraint is about the plasma alone. So a
			 * wrapper overrides these to forward to what it holds, exactly as it
			 * forwards setCurrentScale().
			 */
			virtual double scaledF( double radius, double z, double psi ) const
			{
				return f( radius, z, psi );
			}

			/// @see scaledF
			virtual double scaledDFdPsi( double radius, double z, double psi ) const
			{
				return dFdPsi( radius, z, psi );
			}

			/// And the boundary value; zero unless it has been set.
			virtual double boundaryNormalisation() const = 0;

			/**
			 * THE meq::PressureSource THIS SOURCE IS, where F reads B and the
			 * flux law carries its Delta, or null: what the solver asks to know
			 * that f() has no answer. A wrapper forwards, for the reason
			 * setPlasmaSupport() is virtual.
			 */
			virtual PressureSource const *pressureSource() const
			{
				return nullptr;
			}

			/**
			 * WHETHER THIS SOURCE READS THE MIDPLANE, so that the solver makes
			 * its crossings border unknowns -- GradShafranovSolver::
			 * setMidplaneGaugeKnots() -- and hands it their interpolant through
			 * setMidplaneCrossing() at every residual. False here, and for
			 * every source but a meq::RotatingSource in Gauge::Midplane.
			 *
			 * VIRTUAL FOR THE REASON setPlasmaSupport() IS: a wrapper answers
			 * for the source that evaluates the profiles.
			 */
			virtual bool readsMidplane() const
			{
				return false;
			}

			/**
			 * WHETHER THIS SOURCE WANTS THE VACUUM'S MIDPLANE, ONCE: a
			 * meq::RotatingSource in Gauge::FixedCurve that has no curve yet.
			 * The solver then hands it setVacuumMidplaneField() before its
			 * first residual and never again -- not per iteration, not per
			 * adaptive cycle -- so the curve the profiles are stated on is
			 * fixed for the run. False here and once the curve is in.
			 * [M-281](MEASUREMENTS.md#m-281).
			 */
			virtual bool readsVacuumMidplane() const
			{
				return false;
			}

			/**
			 * THE VACUUM FIELD ALONG `z = 0`, with the vacuum's own flux at the
			 * two label points, so that the source tabulates its gauge curve
			 * `R_g( Psi )` against the VACUUM's normalisation rather than the
			 * solve's starting one -- which is a guess and must not decide what
			 * the profiles mean.
			 *
			 * @param labelEdgeTerms whether the solve integrates a jump of `F`
			 *         at a label exactly and its Jacobian carries the label's
			 *         edge term: the exact cut rule ([discretisation] CutRule).
			 * @throws std::invalid_argument if the profiles cannot be posed on
			 *         that curve: for the box without @a labelEdgeTerms, `F`
			 *         not vanishing at both labels, where the Jacobian would
			 *         miss the edge term -- which a fixed curve makes checkable
			 *         before the solve. The base does nothing and is never
			 *         called, since readsVacuumMidplane() is false.
			 */
			virtual void setVacuumMidplaneField( MidplaneField const &field,
			                                     double rMin, double rMax,
			                                     double psiAxis, double psiBoundary,
			                                     bool labelEdgeTerms )
			{
				(void)field; (void)rMin; (void)rMax; (void)psiAxis; (void)psiBoundary; (void)labelEdgeTerms;
			}

			/**
			 * THE CROSSINGS R_0( Psi ) GIVEN RATHER THAN READ: the table the
			 * source evaluates until the next call, in Psi. What the BORDERED
			 * midplane gauge hands down -- GradShafranovSolver::
			 * setMidplaneGaugeKnots(), where R_0 at a set of knots are unknowns
			 * of the Newton and the interpolant through them is the table at
			 * every residual, line-search trials included.
			 *
			 * @throws std::logic_error here, and for every source whose
			 *         readsMidplane() is false: a crossing it does not read
			 *         would be a promise it does not keep.
			 */
			virtual void setMidplaneCrossing( std::shared_ptr<Profile const> crossing )
			{
				(void)crossing;
				throw std::logic_error( "meq::NormalisedSource::setMidplaneCrossing: this source reads no midplane crossing" );
			}

			/**
			 * dF/dW AND dF/dW' AT FIXED ( R, z, psi ), W( Psi ) = R_0( Psi )^2/2
			 * the half squared crossing and W' = dW/dPsi, both at this point's
			 * Psi: the bordered midplane gauge's COLUMNS, as
			 * normalisationDerivatives() gives psi_ax's. F reads the table
			 * through W and W' alone -- R_0'' enters dFdPsi() only -- so with
			 * W = sum_k W_k phi_k( Psi ) the column of knot k is
			 * dF/dW phi_k + dF/dW' phi_k', and the interpolant is the solver's.
			 *
			 * Zero outside the plasma, as f() is.
			 *
			 * @return false here, and for every source whose readsMidplane() is
			 *         false. Not differenced as a fallback: the bordered gauge
			 *         refuses a source that cannot answer.
			 */
			virtual bool crossingDerivatives( double radius, double z, double psi,
			                                  double &dFdW, double &dFdWPrime ) const
			{
				(void)radius; (void)z; (void)psi;
				(void)dFdW; (void)dFdWPrime;
				return false;
			}

			/// crossingDerivatives() with the support's gate not applied: the
			/// cut rule's inside points (EDGE-NEWTON-PLAN.md section 5.1). The
			/// knots move no edge, so the gauge's columns have no edge part.
			/// @return false where crossingDerivatives() would.
			virtual bool crossingDerivativesInsidePlasma( double radius, double z, double psi,
			                                              double &dFdW, double &dFdWPrime ) const
			{
				(void)radius; (void)z; (void)psi;
				(void)dFdW; (void)dFdWPrime;
				return false;
			}

			/**
			 * crossingDerivatives() OF dFdPsi(): d( dF/dpsi )/dW,
			 * d( dF/dpsi )/dW' and d( dF/dpsi )/dW'' at fixed ( R, z, psi ),
			 * W and its Psi-derivatives at this point's Psi. dF/dpsi reads the
			 * table through W'' too, so the column of knot k's face term is
			 * these against phi_k, phi_k' and phi_k'' -- by the symmetry of the
			 * mixed derivative, the psi-derivative of crossingDerivatives()'
			 * own column. Zero outside the plasma.
			 *
			 * @return false here and wherever crossingDerivatives() would be.
			 */
			virtual bool crossingDerivativesOfDFdPsi( double radius, double z, double psi, double &dW,
			                                          double &dWPrime, double &dWDoublePrime ) const
			{
				(void)radius; (void)z; (void)psi;
				dW = 0.0;
				dWPrime = 0.0;
				dWDoublePrime = 0.0;
				return false;
			}

			/// crossingDerivativesOfDFdPsi() with the support's gate not
			/// applied: the cut rule's inside points.
			virtual bool crossingDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi, double &dW,
			                                                      double &dWPrime, double &dWDoublePrime ) const
			{
				(void)radius; (void)z; (void)psi;
				dW = 0.0;
				dWPrime = 0.0;
				dWDoublePrime = 0.0;
				return false;
			}

		private:
			/// setPlasmaSupport(). Off by default; see it for why.
			bool confinedToPlasma = false;
			double supportLowerValue = 0.0;
			double supportUpperValue = 1.0;

			/// setPlasmaSupportShape(). The tokamak's unless asked, so every
			/// existing caller takes the branch it always took.
			PlasmaSupportShape supportShape = PlasmaSupportShape::OneSided;
			double axialEdgeValue = std::numeric_limits<double>::infinity();
			/// setAxialBoundByElement().
			bool axialByElement = false;

			/// freezePlasmaEdge(). Off by default, so every existing solve is
			/// bit-unchanged.
			bool edgeIsFrozen = false;
			double frozenAxis = 0.0;
			double frozenBoundary = 0.0;

			/// setCurrentScale(). One unless a current is prescribed.
			double currentScaleValue = 1.0;

		public:

		protected:
			NormalisedSource() = default;
			NormalisedSource( NormalisedSource const & ) = default;
			NormalisedSource( NormalisedSource && ) = default;
			NormalisedSource & operator=( NormalisedSource const & ) = default;
			NormalisedSource & operator=( NormalisedSource && ) = default;
	};

	/**
	 * The physical MHD source with both profiles tabulated against normalised
	 * flux, which is the form meq::Profile documents and the form an equilibrium
	 * file carries:
	 *
	 *     F( R, z, psi ) = [ mu0 R^2 ( dp/dPsi )( Psi ) + ( g dg/dPsi )( Psi ) ]
	 *                      / psi_ax,          Psi = psi / psi_ax
	 *
	 * The single factor of 1/psi_ax is the chain rule and it is the whole
	 * difference between this class and MHDSource: dp/dpsi = ( dp/dPsi )/psi_ax.
	 * dF/dpsi picks up a second factor for the same reason, which is exactly
	 * where a normalisation goes missing, and SourceTests checks it against a
	 * finite difference.
	 *
	 * The profiles handed in are the DERIVATIVE quantities with respect to Psi --
	 * dp/dPsi and ( g dg/dPsi ) -- for the reason MHDSource records: storing the
	 * products rather than p and g is what keeps the Newton derivative free of a
	 * chain rule through an interpolant.
	 */
	class NormalisedMHDSource : public NormalisedSource
	{
		public:
			/// @param psiAxis  the initial normalisation. It is a starting value
			///                 and nothing more: the solver overwrites it at every
			///                 residual evaluation.
			/// @throws std::invalid_argument if either profile is null, if mu0 is
			///         not finite, or if psiAxis is not a usable normalisation.
			NormalisedMHDSource( std::shared_ptr<Profile const> pPrime,
			                     std::shared_ptr<Profile const> ggPrime,
			                     double psiAxis,
			                     double mu0 = vacuumPermeability );

			double f( double radius, double z, double psi ) const override;
			double dFdPsi( double radius, double z, double psi ) const override;

			/// The cut rule's three: f() and dFdPsi() are these behind the
			/// support's gate, so the inside values are those, bit for bit.
			bool admitsCutEdge() const override;
			double fInsidePlasma( double radius, double z, double psi ) const override;
			double dFdPsiInsidePlasma( double radius, double z, double psi ) const override;
			/// S ( mu0 R^2 p'' + ( g g' )'' )/span^3 at Psi, the profiles'
			/// doublePrime(); zero outside the plasma.
			bool d2FdPsi2( double radius, double z, double psi, double &out ) const override;
			bool d2FdPsi2InsidePlasma( double radius, double z, double psi, double &out ) const override;
			/// 2 lambda mu0 R dp/dPsi/span in R, and nothing in z.
			void fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
			                          double &dFdZ ) const override;

			/// Analytic, so the bordered Newton need not difference its columns.
			bool normalisationDerivatives( double radius, double z, double psi,
			                               double &dFdAxis,
			                               double &dFdBoundary ) const override;
			/// normalisationDerivatives() behind the gate, so this, bit for bit.
			void normalisationDerivativesInsidePlasma( double radius, double z, double psi,
			                                           double &dFdAxis, double &dFdBoundary ) const override;
			/// With g( Psi ) = mu0 R^2 p'( Psi ) + ( g g' )( Psi ), dF/dpsi =
			/// S g'/span^2, so -S ( g'' Psi + 2 g' )/span^3 and
			/// S ( g'' ( Psi - 1 ) + 2 g' )/span^3; zero outside the plasma.
			bool normalisationDerivativesOfDFdPsi( double radius, double z, double psi, double &dAxis,
			                                       double &dBoundary ) const override;
			bool normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi, double &dAxis,
			                                                   double &dBoundary ) const override;
			/// The profiles', over the Psi of [ psiLow, psiHigh ].
			void tableReach( double psiLow, double psiHigh, TableReach &out ) const override;

			/// S mu0 R^2/span through dp/dPsi, S/span through g g', both at
			/// Psi; zero outside the plasma.
			bool tableDerivatives( double radius, double z, double psi,
			                       std::vector<SplineProfile const *> const &tables,
			                       std::vector<TableDerivative> &out ) const override;
			/// tableDerivatives() with the support's gate not applied: the
			/// cut rule's inside points (EDGE-NEWTON-PLAN.md section 5.1),
			/// where F is fInsidePlasma(). At fixed psi a table moves no edge,
			/// so dR/dT on the cut rule reads these and no edge term.
			bool tableDerivativesInsidePlasma( double radius, double z, double psi,
			                                   std::vector<SplineProfile const *> const &tables,
			                                   std::vector<TableDerivative> &out ) const override;
			/// dF/dpsi is linear in the profiles' slopes alone: S mu0 R^2/span^2
			/// through dp/dPsi's slope, S/span^2 through g g''s, at Psi.
			bool tableDerivativesOfDFdPsi( double radius, double z, double psi,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const override;
			bool tableDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
			                                           std::vector<SplineProfile const *> const &tables,
			                                           std::vector<TableDerivative> &out ) const override;
			void profileTables( std::vector<SplineProfile const *> &out ) const override;

			void setNormalisation( double psiAxis, double psiBoundary ) override;
			using NormalisedSource::setNormalisation;
			double normalisation() const override;
			double boundaryNormalisation() const override;

			/// The dp/dPsi profile.
			Profile const & pPrime() const;

			/// The g dg/dPsi profile.
			Profile const & ggPrime() const;

			double mu0() const;

			/**
			 * REPLACE g g' IN PLACE, which is what a q-DRIVEN run needs.
			 *
			 * `ROADMAP.md` item 10 makes the toroidal field an OUTPUT: an outer
			 * Newton on the coefficients of `g^2` re-solves the equilibrium
			 * once per map evaluation, each time with a different `gg'`. Every
			 * other input is unchanged, so rebuilding the source -- and with it
			 * the solver, its spaces and its forms -- would throw away what the
			 * solve is entitled to keep. The trace solver is not among them: it
			 * is built inside each solve(), so its symbolic analysis is reused
			 * across that solve's Newton steps and redone by the next solve.
			 *
			 * The **normalisation is deliberately untouched**: `psi_ax` and
			 * `psi_bnd` are unknowns of the bordered Newton and belong to the
			 * solve rather than to the profile, so resetting them here would
			 * discard the warm start that makes the loop affordable.
			 *
			 * @throws std::invalid_argument on a null profile.
			 */
			void setGGPrime( std::shared_ptr<Profile const> ggPrime );

			/**
			 * `dF` FOR A CHANGE OF `g g'` BY @a direction AT FIXED psi AND
			 * LABELS: F is linear in the profile, so this is f() with
			 * @a direction in its place and no pressure -- zero outside the
			 * plasma, the current scale and the span's `1/span` as f() has
			 * them. What the q-driven Jacobian's `dR/du_j` is assembled from,
			 * @a direction a knot's cardinal `g g'`.
			 */
			double ggPrimeDerivative( double radius, double z, double psi,
			                          Profile const &direction ) const;

			/// ggPrimeDerivative() with the support's gate not applied, for
			/// the cut rule's inside points.
			double ggPrimeDerivativeInsidePlasma( double radius, double z, double psi,
			                                      Profile const &direction ) const;

			/// ggPrimeDerivative()'s psi-derivative, S direction'( Psi )/span^2:
			/// the face term's under a reaction-following tau. Zero outside the
			/// plasma.
			double ggPrimeDerivativeOfDFdPsi( double radius, double z, double psi,
			                                  Profile const &direction ) const;

			/// ggPrimeDerivativeOfDFdPsi() with the support's gate not applied.
			double ggPrimeDerivativeOfDFdPsiInsidePlasma( double radius, double z, double psi,
			                                              Profile const &direction ) const;

		private:
			std::shared_ptr<Profile const> pPrimeProfile;
			std::shared_ptr<Profile const> ggPrimeProfile;
			double psiAxisValue;
			double psiBoundaryValue = 0.0;
			double permeability;
	};

	/**
	 * The Solov'ev source, HDG-GS-1 eq (10):
	 *
	 *     mu0 dp/dpsi = -C,   g dg/dpsi = -A,   A + C = 1
	 *  => F( R, z, psi ) = -( ( 1 - A ) R^2 + A )
	 *
	 * The flux normalisation A + C = 1 is baked in: only A is a parameter, and
	 * C = 1 - A. Being independent of psi, F is linear in the unknown and
	 * dFdPsi() is identically zero -- Newton converges in a single step on this
	 * problem, which is precisely what makes it the first test to run.
	 *
	 * Equivalent to an MHDSource with ConstantProfile( -( 1 - A )/mu0 ) and
	 * ConstantProfile( -A ); it exists as its own class because it is the
	 * benchmark the analytic solutions in tests/analytic are built on, and
	 * because writing it out leaves nothing to get wrong.
	 */
	class SolovievSource : public Source
	{
		public:
			/// `a` is the paper's A: the coefficient of the g g' term. The pressure
			/// term then carries C = 1 - A. Throws std::invalid_argument if it is
			/// not finite.
			explicit SolovievSource( double a );

			/// -( ( 1 - A ) R^2 + A ). Independent of z and of psi.
			double f( double radius, double z, double psi ) const override;

			/// Zero, exactly, for every argument: this source is linear in psi.
			double dFdPsi( double radius, double z, double psi ) const override;

			/// Zero exactly.
			bool d2FdPsi2( double radius, double z, double psi, double &out ) const override;

			/// The A this source was built with.
			double a() const;

			/// C = 1 - A, the pressure coefficient implied by the normalisation.
			double c() const;

		private:
			double aValue;
	};

}

#endif // MEQ_SOURCE_HPP
