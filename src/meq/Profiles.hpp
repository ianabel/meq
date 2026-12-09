#ifndef MEQ_PROFILES_HPP
#define MEQ_PROFILES_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <iosfwd>
#include <map>
#include <string>
#include <utility>
#include <limits>
#include <vector>

/*
 * Profile functions for MEQ.
 *
 * MEQ solves the fixed-boundary Grad-Shafranov equation
 *
 *     -div_bar( ( 1/R ) grad_bar( psi ) ) = F( R, z, psi ) / R    in Omega
 *                                    psi  = 0                    on Gamma
 *
 * with  F( R, z, psi ) := mu0 R^2 dp/dpsi + g dg/dpsi  (Sanchez-Vizuet & Solano,
 * CPC 235 (2019) 120-132, eqs (1)-(4)). Everything in F that is not geometry is
 * a user-supplied function of the flux alone: the pressure p( psi ) and the
 * toroidal field function g( psi ). Those are the Profiles defined here.
 *
 * Nothing in this file knows about MFEM: profiles are plain functions of a
 * double, so they can be unit tested on their own. The mfem::Coefficient
 * adapter lives elsewhere.
 */

namespace meq
{

	class SplineProfile;

	/**
	 * ONE TABLE ENTRY'S SHARE OF A PROFILE AT A POINT: the derivative of the
	 * profile's value, and of its slope, with respect to that entry, each
	 * already multiplied by the scale the caller asked for (Profile::
	 * tableWeights()). A table's entries are numbered as SplineProfile::
	 * entries() lays them out: 2i the value at knot i, 2i + 1 its slope.
	 */
	struct TableWeight
	{
		std::size_t entry = 0;
		double value = 0.0;
		double slope = 0.0;
	};

	/**
	 * THE ENTRIES ONE TABLE CONTRIBUTES TO A PROFILE AT ONE POINT, ON THE
	 * STACK: a Hermite table reaches a point through the four entries of one
	 * interval, so a profile that reads the same table a few times over -- a
	 * neutralising density is a combination of the others -- stays well
	 * inside the capacity, and the per-quadrature-point work allocates
	 * nothing. An entry may appear more than once; the shares add.
	 */
	class TableWeights
	{
		public:
			static constexpr std::size_t capacity = 32;

			void clear()
			{
				count = 0;
			}

			/// @throws std::length_error past the capacity, which no profile
			///         in this tree reaches.
			void add( std::size_t entry, double value, double slope );

			std::size_t size() const
			{
				return count;
			}

			TableWeight const &operator[]( std::size_t i ) const
			{
				return data[ i ];
			}

		private:
			std::array<TableWeight, capacity> data{};
			std::size_t count = 0;
	};

	/**
	 * HOW FAR A READ OF A PROFILE WENT PAST ITS TABLES' ENDS, in each table's
	 * own argument: the largest distance below a first knot and above a last
	 * one, and the largest of either over that table's span. Zero when every
	 * read was inside. Profile::tableReach() fills it; a SplineProfile is
	 * continued linearly out there, so a read past it is answered, and this
	 * is how a caller learns that it was.
	 */
	struct TableReach
	{
		double below = 0.0;
		double above = 0.0;
		double relative = 0.0;
	};

	/**
	 * HOW FAR PAST ITS ENDS A TABLE'S CONTINUATION RUNS BEFORE IT IS FLAT, as
	 * a fraction of the table's span (meq::SplineProfile). Measured, not
	 * chosen: a purely linear continuation turned examples/machine-c-mast.toml
	 * from converging in 3 of 4 perturbed draws to 0 of 4, as did widths of
	 * 0.2, 0.3, 0.5 and 1; 0.1 converges in 4 of 4 to the clamp's answer. The
	 * widest that does, and so the most of the derivative's order a shipped
	 * case allows (M-360).
	 */
	inline constexpr double tableContinuationWidth = 0.1;

	/// The share of a table's span a solve may read past its ends before the
	/// driver says so: past round-off and an axis overshoot, short of a
	/// read that the continuation answers rather than the table.
	inline constexpr double tableReachWarning = 1.0e-3;

	/**
	 * A scalar function of the poloidal flux psi, together with its derivative.
	 *
	 * The Grad-Shafranov solve is nonlinear in psi and MEQ closes it with Newton,
	 * so every profile has to be able to report its own derivative: prime() is not
	 * an optional extra, it is half the interface.
	 *
	 * Normalisation convention: profiles are functions of the *normalised* flux,
	 * which by convention runs over [ 0, 1 ]. This class does not enforce that --
	 * SplineProfile is defined on whatever knot range it was handed -- but the
	 * whole library assumes it, and a table given on [ 0, 1 ] is what the
	 * configuration file is expected to supply. Mapping the solver's psi onto the
	 * profile's normalised flux is the caller's job (see meq::Source), because the
	 * map changes from one Newton iterate to the next and a profile is a fixed
	 * function.
	 *
	 * Out-of-range convention: implementations must not throw when handed a psi
	 * outside their natural range. A Newton iterate routinely overshoots, and an
	 * exception thrown out of a quadrature loop would kill a solve that would
	 * otherwise have converged. Implementations extend instead; see SplineProfile
	 * for the exact policy.
	 */
	class Profile
	{
		public:
			virtual ~Profile() = default;

			/// The value of the profile at flux psi. Units are the profile's own
			/// (e.g. Pa/(Wb/rad) for a dp/dpsi profile); psi is dimensionless if
			/// the caller normalises it as described above.
			virtual double operator()( double psi ) const = 0;

			/// d/dpsi of the profile at psi, in the profile's units per unit psi.
			/// Required by the Newton solve; must be the exact derivative of
			/// operator(), not a finite difference of it.
			virtual double prime( double psi ) const = 0;

			/// d2/dpsi2 of the profile at psi. Must be the exact derivative of
			/// prime(), for the same reason prime() must be the exact derivative
			/// of operator().
			///
			/// WHY THIS EXISTS, because it is not needed by every source and its
			/// absence was not felt for a long time. meq::MHDSource stores the
			/// *products* mu0-free p' and g g', so F is one profile evaluation and
			/// dF/dpsi is one prime() -- two levels, and Profile supplied both. A
			/// source whose F is itself a psi-derivative of something built from
			/// profiles needs three: meq::RotatingSource has
			/// F = mu0 R^2 dp/dpsi with p = P0( psi ) exp( C( psi ) ( R^2 - R_ref^2 )/2 ),
			/// so F already spends one derivative of P0 and C and the Jacobian
			/// spends a second. There is no reparametrisation that avoids it --
			/// p is not a flux function, so there is no product to pre-store.
			///
			/// TABULATED PROFILES JUMP HERE. A piecewise Hermite cubic is C^1 and
			/// no more, so its second derivative is piecewise linear and jumps at
			/// every knot. F and its Jacobian read it as it is: the jump is in
			/// dF/dpsi's own derivative, which the Newton's Jacobian is. What may
			/// not read it is a term of the RESIDUAL that takes dF/dpsi as a
			/// value -- a reaction-following tau's c -- since the residual then
			/// jumps wherever a face point crosses a knot, and the discrete
			/// problem has no root beside the jump: on MaNTA's GF1 mirror a
			/// content knot held every Newton stage at 4.4e-6 of its first
			/// residual. That term reads continuousCurvature() instead
			/// (meq::ContinuousCurvature; MEASUREMENTS.md M-634).
			virtual double doublePrime( double psi ) const = 0;

			/**
			 * d3/dpsi3 OF THE PROFILE AT psi, the exact derivative of
			 * doublePrime(): the level a source that spends two derivatives of
			 * its profiles in dFdPsi() spends a third of when that is
			 * differentiated again -- meq::RotatingSource's d2FdPsi2(), the
			 * slope of the reaction a following tau reads, and its labels'
			 * columns' face term. Piecewise constant for a Hermite cubic.
			 *
			 * @throws std::logic_error by default, naming what reads it: a
			 *         profile that does not give it is refused where it is
			 *         read, never differenced.
			 */
			virtual double thirdPrime( double psi ) const;

			/**
			 * A CONTINUOUS STAND-IN FOR doublePrime() AT psi, AND ITS EXACT
			 * DERIVATIVE: what a source reads in place of the curvature, where
			 * its dF/dpsi takes the curvature as a level, while a
			 * meq::ContinuousCurvature is in scope -- a reaction-following
			 * tau's c (GradShafranovSolver::setTauFollowsReaction()). Equal to
			 * doublePrime() wherever that is continuous, and continuous where
			 * it is not; @a slope is the exact psi-derivative of @a curvature,
			 * so the tau it makes keeps an exact Jacobian.
			 *
			 * The default is doublePrime() and thirdPrime(): right for a
			 * profile whose curvature is continuous -- a constant, an analytic
			 * profile, meq::CardinalSplineProfile's C^2 spline. A profile whose
			 * curvature jumps overrides it (meq::SplineProfile), and a wrapper
			 * makes its own from what it wraps.
			 */
			virtual void continuousCurvature( double psi, double &curvature, double &slope ) const;

			/**
			 * continuousCurvature()'s weights in @a table's entries, as
			 * curvatureWeights() is doublePrime()'s: each appended weight's
			 * value + slope is @a scale d( continuousCurvature )/d( e ).
			 * The default is curvatureWeights(), right where the default
			 * continuousCurvature() is.
			 */
			virtual void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                         TableWeights &out ) const;

			/**
			 * THE PROFILE AS A LINEAR FUNCTION OF ONE TABLE'S ENTRIES, at psi:
			 * appends to @a out, for every entry e of @a table this profile
			 * reads there, ( e, valueScale d(this)/d(e), slopeScale
			 * d(prime)/d(e) ). Every profile in this tree is linear in the
			 * entries of the tables it is built from -- a Hermite cubic is
			 * linear in its knot values and slopes, and every wrapper here is
			 * a linear map of what it wraps -- so these are the profile's
			 * exact derivatives in its table, at any table.
			 *
			 * THE SCALES ARE THE CALLER'S CHAIN RULE. A source that knows
			 * dF/d(value) and dF/d(slope) of this profile at a point passes
			 * them, and each appended entry's value + slope is then dF/d(e):
			 * MANTA-EQUILIBRIUM-PLAN.md section 4.2, the residual's derivative
			 * in the tables. A wrapper passes its own factors on: a scaled
			 * profile multiplies both, a profile of a mapped argument
			 * multiplies the slope's by the map's slope.
			 *
			 * The default reads no table: a constant, or a profile built from
			 * something other than a meq::SplineProfile.
			 */
			virtual void tableWeights( double psi, SplineProfile const &table,
			                           double valueScale, double slopeScale,
			                           TableWeights &out ) const
			{
				(void)psi; (void)table; (void)valueScale; (void)slopeScale; (void)out;
			}

			/**
			 * tableWeights()' THIRD LEVEL: for every entry e of @a table this
			 * profile reads at psi, appends a weight whose value + slope is
			 * @a scale d( doublePrime )/d( e ). What a source's dF/dpsi reads
			 * of a profile it reads through its value and slope
			 * (Source::tableDerivativesOfDFdPsi()). A wrapper may put a share
			 * in either field, so a caller reads their sum, as
			 * appendTableDerivatives() reads tableWeights()'.
			 *
			 * @throws std::logic_error by default when tables() lists
			 *         @a table: a profile that reads the table and does not
			 *         give its curvature's weights is refused, not read as
			 *         zero. One that reads no table appends nothing.
			 */
			virtual void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                               TableWeights &out ) const;

			/// Every meq::SplineProfile this profile reads, appended to @a out
			/// -- what tableWeights() can be asked about. A table read twice
			/// may be listed twice. The default reads none.
			virtual void tables( std::vector<SplineProfile const *> &out ) const
			{
				(void)out;
			}

			/**
			 * operator(), prime() AND doublePrime() AT ONE psi, EACH EQUAL TO
			 * THE SEPARATE CALL'S TO THE BIT. What a source that reads all three
			 * levels at every quadrature point calls (meq::RotatingSource):
			 * a table answers them from one interval search, where three calls
			 * search three times. The default makes the three calls; a profile
			 * that overrides it must keep the bit-for-bit agreement, which
			 * ProfilesTests holds every override to.
			 */
			virtual void valueAndDerivatives( double psi, double &value, double &slope,
			                                  double &curvature ) const
			{
				value = ( *this )( psi );
				slope = prime( psi );
				curvature = doublePrime( psi );
			}

			/// Widens @a out by how far reading this profile over
			/// [ low, high ] of its argument goes past its tables' ends. The
			/// default reads no table.
			virtual void tableReach( double low, double high, TableReach &out ) const
			{
				(void)low; (void)high; (void)out;
			}

		protected:
			// Copying through a Profile& would slice; derived classes are free to be
			// copyable, and are.
			Profile() = default;
			Profile( Profile const & ) = default;
			Profile( Profile && ) = default;
			Profile & operator=( Profile const & ) = default;
			Profile & operator=( Profile && ) = default;
	};

	/**
	 * WHILE ONE IS IN SCOPE ON A THREAD, A SOURCE READS EACH PROFILE'S
	 * CURVATURE, WHERE ITS dF/dpsi TAKES IT AS A LEVEL, THROUGH
	 * Profile::continuousCurvature() (curvatureLevel()). What a
	 * reaction-following tau's c = ( 1/R ) dF/dpsi is read under, on every
	 * path it is read on, and nothing else: F and its Jacobian read the
	 * tables' own curvature. A source whose dF/dpsi reads its profiles
	 * through their slopes alone -- meq::MHDSource, whose tables are p' and
	 * g g' -- is unchanged by it; meq::RotatingSource's, which spends two
	 * derivatives of its profiles, is continuous under it.
	 *
	 * THREAD-LOCAL, so each OpenMP thread of a face loop opens its own around
	 * the reads it makes; scopes nest, and each restores the state it found.
	 * Not copyable.
	 */
	class ContinuousCurvature
	{
		public:
			ContinuousCurvature();
			~ContinuousCurvature();
			ContinuousCurvature( ContinuousCurvature const & ) = delete;
			ContinuousCurvature & operator=( ContinuousCurvature const & ) = delete;

			/// Whether one is in scope on this thread.
			static bool inForce();

		private:
			bool previous;
	};

	/**
	 * THE CURVATURE A SOURCE'S dF/dpsi READS OF @a profile AS A LEVEL, and that
	 * level's psi-derivative: doublePrime() and thirdPrime(), or under a
	 * meq::ContinuousCurvature continuousCurvature()'s pair. The derivative of
	 * a SLOPE level is still doublePrime(), which a caller reads itself.
	 */
	void curvatureLevel( Profile const &profile, double psi, double &curvature, double &slope );
	/// curvatureLevel()'s curvature alone.
	double curvatureLevel( Profile const &profile, double psi );
	/// curvatureLevel()'s weights in @a table: curvatureWeights(), or under a
	/// meq::ContinuousCurvature continuousCurvatureWeights().
	void curvatureLevelWeights( Profile const &profile, double psi, SplineProfile const &table, double scale,
	                            TableWeights &out );

	/**
	 * A profile that does not depend on psi at all.
	 *
	 * This is the Solov'ev case of a general profile: p' and g g' constant. Its
	 * prime() is identically zero, so a Source built from ConstantProfiles
	 * contributes nothing to the Newton Jacobian -- which is correct, the equation
	 * is then linear in psi.
	 */
	class ConstantProfile : public Profile
	{
		public:
			/// A profile equal to `value` everywhere.
			explicit ConstantProfile( double value );

			/// Returns the constant, for any psi.
			double operator()( double psi ) const override;

			/// Returns 0 exactly, for any psi.
			double prime( double psi ) const override;

			/// Returns 0 exactly, for any psi.
			double doublePrime( double psi ) const override;

			/// Returns 0 exactly, for any psi.
			double thirdPrime( double psi ) const override;

			/// The constant this profile was built with.
			double value() const;

		private:
			double constantValue;
	};

	/// One tabulated point of a profile: the flux, the value there, and the
	/// derivative there. A Hermite spline interpolates value *and* slope, so the
	/// slope is data, not something inferred from the neighbours.
	struct Knot
	{
		double psi;         ///< abscissa, normalised flux
		double value;       ///< f( psi )
		double derivative;  ///< f'( psi )
	};

	/**
	 * The Hermite cubic on a single interval [ lower, upper ].
	 *
	 * The unique cubic matching a value and a derivative at each end. It therefore
	 * reproduces any cubic exactly, and a chain of them is C^1 across the shared
	 * knots by construction.
	 *
	 * Out-of-range: an argument below lower or above upper is clamped -- the value
	 * is that of the nearer endpoint, the derivative is zero, which is the exact
	 * derivative of that constant extension. (The old code returned a function
	 * *value* from prime() here, which is a units error as well as a wrong answer.)
	 */
	class HermiteCubicSpline
	{
		public:
			/// Build from the two endpoints and the value/derivative data at each.
			/// Throws std::invalid_argument unless lower < upper.
			HermiteCubicSpline( double lower, double upper, double fLower, double fUpper, double fPrimeLower, double fPrimeUpper );

			/// Build from two knots; the first must lie strictly to the left of the
			/// second. Throws std::invalid_argument otherwise.
			HermiteCubicSpline( Knot const & lower, Knot const & upper );

			/// The interpolated value at x, clamped to the endpoint values outside
			/// [ lower, upper ].
			double operator()( double x ) const;

			/// The derivative of the interpolant at x; zero outside
			/// [ lower, upper ], consistent with the constant extension used by
			/// operator().
			double prime( double x ) const;

			/// The second derivative of the interpolant at x; zero outside
			/// [ lower, upper ], for the same reason prime() is. Piecewise linear
			/// in x, so adjacent intervals disagree at a shared knot -- see
			/// Profile::doublePrime.
			double doublePrime( double x ) const;

			/// The third derivative at x, constant on [ lower, upper ] and zero
			/// outside it, as doublePrime() is.
			double thirdPrime( double x ) const;

			/// ( lower, upper ) -- the interval this cubic is defined on.
			std::pair<double,double> interval() const;

			/// ( f( lower ), f( upper ) ).
			std::pair<double,double> values() const;

			/// ( f'( lower ), f'( upper ) ).
			std::pair<double,double> derivatives() const;

		private:
			double xLower, xUpper;
			double delta;
			double fLower, fUpper;
			double fPrimeLower, fPrimeUpper;
	};

	/**
	 * Another profile, multiplied by a constant.
	 *
	 * WHY THIS EXISTS: a tabulated profile arrives in whatever units its author
	 * wrote it in, and that is frequently not MEQ's. A temperature table in keV
	 * has to become Joules, a density in 10^19 m^-3 has to become m^-3, and a
	 * profile from another code may be normalised to its own reference values.
	 * Editing the file is the wrong answer -- it makes the file a function of
	 * which code reads it -- and folding the factor into the *source* is worse,
	 * because then every source has to carry a units argument per profile.
	 *
	 * The scale multiplies all three derivative levels, which is what makes this
	 * safe: a scaled profile is exactly the profile of the scaled quantity, and
	 * prime() and doublePrime() stay the exact derivatives of operator().
	 */
	class ScaledProfile : public Profile
	{
		public:
			/// @param inner  the profile to scale. Must not be null.
			/// @param scale  the factor. May be negative; a sign convention is a
			///               scale like any other.
			/// @throws std::invalid_argument if @a inner is null or @a scale is
			///         not finite.
			ScaledProfile( std::shared_ptr<Profile const> inner, double scale );

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			double doublePrime( double psi ) const override;
			double thirdPrime( double psi ) const override;
			/// The profile underneath's, each level times the scale.
			void valueAndDerivatives( double psi, double &value, double &slope,
			                          double &curvature ) const override;
			void tableReach( double low, double high, TableReach &out ) const override;

			/// The profile underneath's, times the scale.
			void tableWeights( double psi, SplineProfile const &table,
			                   double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;
			/// The profile underneath's, times the scale.
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;
			void tables( std::vector<SplineProfile const *> &out ) const override;

			/// The profile underneath, unscaled.
			Profile const & unscaled() const;
			double scale() const;

		private:
			std::shared_ptr<Profile const> innerProfile;
			double scaleFactor;
	};

	/**
	 * A profile given as a table of ( psi, f, f' ) and interpolated by a
	 * piecewise Hermite cubic.
	 *
	 * Because both the value and the slope are tabulated, the interpolant is C^1
	 * everywhere and matches the data exactly at every knot, and prime() is the
	 * analytic derivative of operator() rather than a difference of it. That is
	 * what makes the Newton Jacobian consistent with the residual.
	 *
	 * OUT OF RANGE THE TABLE IS CONTINUED, AND THEN FLAT: from an end knot at
	 * distance d out to w = meq::tableContinuationWidth of the span,
	 * f_e + f_e' d ( 1 - |d|/2w ), and beyond it the constant f_e +- f_e' w/2
	 * that reaches. Nothing throws. Value AND SLOPE are continuous at the end
	 * and at w, so dF/dpsi of a source that reads a value is too; only the
	 * second derivative jumps, by f_e'/w.
	 *
	 * WHY NOT A CONSTANT, WHICH THIS WAS. A clamp holds the end value with
	 * zero slope, so dF/dpsi JUMPS across the level set psi = psi_end wherever
	 * a solution reaches past a table -- and a fixed-boundary psi_h does, beside
	 * the wall, where it undershoots. The solution shrugs that off; the
	 * derivative of the discrete solution in a table does not, and loses its
	 * order. WHY NOT LINEAR ALL THE WAY, which is the natural continuation and
	 * the one that gives the derivative back its order: an overshoot far past
	 * a steep edge then reads a value that keeps going, the hazard the clamp
	 * was chosen to avoid, and it is measured -- it cost a shipped machine case
	 * its convergence. The taper is between the two in the derivative too:
	 * dF/dpsi falls from f_e' to zero over w, a feature the mesh must resolve,
	 * so the derivative's error past an end shrinks as w grows (and a tanh of
	 * the same reach, with no curvature at the end, does no better). All of it
	 * is M-360. A solve
	 * that reads past a table is reported: GradShafranovSolver::
	 * sourceTableReach() says how far, and the driver warns.
	 *
	 * The class is a plain value type: copyable and movable, with no hand-written
	 * special members to get wrong.
	 */
	class SplineProfile : public Profile
	{
		public:
			using RealFunction = std::function<double( double )>;

			/// Build from a table, which must have at least two knots with strictly
			/// increasing psi. Throws std::invalid_argument otherwise.
			explicit SplineProfile( std::vector<Knot> data );

			/// Sample f and its derivative fPrime on `intervals` equal intervals of
			/// [ 0, 1 ] and spline the result. Handy for analytic profiles and for
			/// tests. Throws std::invalid_argument if intervals == 0 or either
			/// function is empty.
			SplineProfile( RealFunction f, RealFunction fPrime, unsigned int intervals );

			/**
			 * Read a table from a stream.
			 *
			 * The format is one knot per line, `psi f(psi) f'(psi)`, whitespace
			 * separated; lines whose first non-blank character is '#' are comments;
			 * a blank line terminates the table, so several profiles can be
			 * concatenated in one stream and read one after another. This is the
			 * format write() emits.
			 *
			 * Throws std::runtime_error on a malformed line or on fewer than two
			 * knots, and std::invalid_argument if the knots are not increasing.
			 */
			static SplineProfile fromStream( std::istream & is );

			/// As fromStream, reading the named file. Throws std::runtime_error if
			/// the file cannot be opened or does not parse -- never returns an
			/// empty profile. (The version of this that this class replaces had a
			/// body of `return;`, which silently produced an empty spline table
			/// that then indexed out of bounds on first use.)
			static SplineProfile fromFile( std::string const & fileName );

			/// The interpolated value at psi; continued linearly outside the knot
			/// range, see the class documentation.
			double operator()( double psi ) const override;

			/// The derivative of the interpolant at psi; zero outside the knot
			/// range, see the class documentation.
			double prime( double psi ) const override;

			/// The second derivative of the interpolant at psi; zero outside the
			/// knot range. Piecewise linear, so it jumps at every interior knot --
			/// findInterval() decides which side a knot belongs to and the answer
			/// there is that interval's, not an average. See Profile::doublePrime.
			double doublePrime( double psi ) const override;
			/// The interval's third derivative inside the knot range; past an
			/// end the continuation's, f_e' g''' = 0, the taper being quadratic.
			double thirdPrime( double psi ) const override;
			/// The three above from one interval search: they share the
			/// interval and its local coordinate, and each is the separate
			/// call's to the bit.
			void valueAndDerivatives( double psi, double &value, double &slope,
			                          double &curvature ) const override;
			void tableReach( double low, double high, TableReach &out ) const override;

			/**
			 * d(value)/d(entry) and d(prime)/d(entry) at psi when @a table is
			 * this profile, and nothing otherwise -- tables are told apart by
			 * IDENTITY, so the same numbers in two objects are two tables.
			 * The four entries of psi's interval inside the knot range; past
			 * an end the end knot's value and slope, which the continuation
			 * reads, so the weights are the derivative of what is evaluated
			 * rather than of the interior cubic.
			 */
			void tableWeights( double psi, SplineProfile const &table,
			                   double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			/// d(doublePrime)/d(entry), doublePrime()'s branches: the
			/// interval's four entries, or past an end the end knot's slope.
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;

			/**
			 * THE CONTINUOUS CURVATURE, THE PIECEWISE-LINEAR INTERPOLANT OF
			 * EACH KNOT'S MEETING VALUE: the mean of its two intervals'
			 * one-sided curvatures at an interior knot, and at an end knot the
			 * end interval's own. Inside an interval the cubic's curvature is
			 * linear too, so the two differ only by the half-jumps at the
			 * interval's knots, carried linearly to zero across it: equal
			 * wherever the cubic's curvature is continuous -- every interval
			 * of a table sampled from one cubic -- and continuous at every
			 * knot. The slope is its exact derivative, constant on each
			 * interval. Local: an interval reads its own four entries and its
			 * neighbours', eight in all.
			 *
			 * PAST AN END, where the profile is continued (the class's
			 * taper), the end's value falls linearly to zero across the
			 * continuation's width and is zero beyond it, where the profile is
			 * flat: continuous, and nothing inside the table moves with the
			 * continuation's choice of curvature.
			 */
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			/// continuousCurvature()'s branches by entry, each meeting value
			/// its intervals' end-curvature weights.
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;
			void tables( std::vector<SplineProfile const *> &out ) const override;

			/// 2 knots().size(): a value and a slope per knot.
			std::size_t entryCount() const;

			/// The entries tableWeights() numbers: 2i the value at knot i,
			/// 2i + 1 its slope.
			std::vector<double> entries() const;

			/**
			 * The same knots with these entries, as a profile of THIS ONE'S
			 * KIND: a meq::EndPieceSplineProfile's comes back with its end
			 * pieces and its right limit, so a table moved by its entries is
			 * evaluated as the one tableWeights() differentiates.
			 * @throws std::invalid_argument for a count that is not
			 *         entryCount(), or a non-finite entry.
			 */
			virtual std::shared_ptr<SplineProfile const> withEntries( std::vector<double> const &entries ) const;

			/// Write the table in the format fromStream() reads, at enough
			/// precision to round-trip a double exactly, terminated by a blank
			/// line.
			/**
			 * This profile resampled onto @a intervals uniform intervals over
			 * its own range.
			 *
			 * **WHY YOU MIGHT WANT IT.** Interval lookup is `O( log n )` with
			 * unpredictable branches on arbitrary knots and one multiply on
			 * uniform ones -- which on a host is a mispredict per quadrature
			 * point and on a device is warp divergence in the innermost loop of
			 * the source kernel, where neighbouring points sit in different
			 * intervals and the whole warp walks every branch. On the host a
			 * table of unequal knots takes a lattice of buckets instead
			 * (findInterval()) and needs none of this; the shipped
			 * fixed-boundary tables are such tables, their first interval a
			 * quarter of the rest.
			 *
			 * **IT IS NOT THE SAME FUNCTION, AND THAT IS WHY IT IS A METHOD
			 * RATHER THAN SOMETHING THE LOADER DOES.** The result interpolates
			 * this profile's value AND derivative at each new knot, so it
			 * agrees exactly there and is a *different cubic* between them.
			 * Where a new interval sits inside an old one the two agree to
			 * round-off; where a new interval STRADDLES an old knot, one cubic
			 * is standing in for two and the error is the Hermite
			 * interpolation error of a function whose third derivative jumps
			 * inside the interval. `theResamplingErrorIsBoundedAndMeasured`
			 * in ProfilesTests puts a number on it rather than leaving this
			 * paragraph to be believed.
			 *
			 * **SO IT MUST BE DONE AT LOAD TIME AND TO THE PROFILE ITSELF**,
			 * never to a device view of one. MEQ asserts its POD source view
			 * against this class to the BIT; resampling one side and not the
			 * other would break that agreement, and the agreement is the only
			 * thing holding the two expressions of `F` together.
			 *
			 * @param intervals how many uniform intervals to use. More is
			 *        closer and none is exact.
			 * @throws std::invalid_argument if @a intervals is zero.
			 */
			SplineProfile resampledUniform( unsigned int intervals ) const;

			/// Whether the knots are equally spaced, to a relative 1e-9 -- the
			/// question resampledUniform() exists to turn from no into yes, and
			/// the one a caller should ask before spending anything on it.
			bool uniformKnots() const;

			void write( std::ostream & os ) const;

			/// The tabulated knots, in increasing psi.
			std::vector<Knot> const & knots() const;

			/// ( first knot psi, last knot psi ) -- the range over which this
			/// profile interpolates rather than continues.
			std::pair<double,double> domain() const;

			/// The number of Hermite cubics, i.e. knots().size() - 1.
			std::size_t numIntervals() const;

			/// The Hermite cubic on [ knots()[ i ].psi, knots()[ i + 1 ].psi ].
			/// Throws std::out_of_range if i >= numIntervals().
			HermiteCubicSpline intervalAt( std::size_t i ) const;

		protected:
			/// knots() with @a entries in place of their values and slopes.
			/// @throws std::invalid_argument for a count that is not
			///         entryCount().
			std::vector<Knot> knotsWithEntries( std::vector<double> const &entries ) const;

		private:
			// Index of the interval containing psi, clamped into
			// [ 0, numIntervals() - 1 ] for a psi outside the table:
			// std::upper_bound's answer, reached from one multiply and a
			// correction of at most a knot or two on equally spaced knots and
			// on any table whose narrowest interval is within
			// maxBucketsPerInterval of the mean, and by the binary search on
			// one more uneven than that (indexKnots()).
			std::size_t findInterval( double psi ) const;

			// The meeting value at knot @a knot (continuousCurvature()), and
			// its weights by entry added into @a out at @a scale.
			double meetingCurvature( std::size_t knot ) const;
			void meetingCurvatureWeights( std::size_t knot, double scale, TableWeights &out ) const;

			// The interval's cubic at psi, inside the table: value, slope
			// and curvature as HermiteCubicSpline's three calls give them, to
			// the operation, with no cubic built. The three single-level
			// calls are each one of them, the same expression, so
			// intervalValues() is the three to the bit.
			void intervalValues( std::size_t i, double psi, double &value, double &slope,
			                     double &curvature ) const;
			double intervalValue( std::size_t i, double psi ) const;
			double intervalSlope( std::size_t i, double psi ) const;
			double intervalCurvature( std::size_t i, double psi ) const;

			// Whether the knots are equally spaced (uniformKnots()), the first
			// knot, and the lattice findInterval() guesses from: on equally
			// spaced knots the knots themselves; on unequal ones buckets no
			// wider than the narrowest interval, each holding the interval its
			// left edge lies in, so a bucket holds at most one interior knot.
			void indexKnots();

			// The most buckets per interval the lattice takes before the
			// binary search is kept instead: what bounds the lattice's memory
			// on a table whose narrowest interval is a small fraction of the
			// mean.
			static constexpr double maxBucketsPerInterval = 8.0;

			std::vector<Knot> knotData;
			bool equallySpaced = false;
			double firstKnot = 0.0;
			// The inverse spacing of the lattice: the knots' on equally
			// spaced knots, the buckets' on unequal ones.
			double inverseSpacing = 0.0;
			// Per bucket, the interval its left edge lies in; empty on
			// equally spaced knots and where the binary search is kept.
			std::vector<std::uint32_t> bucketStart;
	};

	/**
	 * A SplineProfile CONTINUED BY ITS END PIECES: past either end knot, the
	 * end interval's own Hermite cubic carried on, written as its Taylor
	 * polynomial about the end knot (so a point far out reads no cancelling
	 * Hermite basis), and no table reach reported -- there is no taper, so
	 * nothing past an end is a choice of MEQ's.
	 *
	 * For a function that IS a cubic past its end nodes, where the table is
	 * then exact everywhere: ToroidalFieldSpline's gg', whose end pieces a
	 * not-a-knot g^2 extrapolates and an unconfined source reads far outside
	 * a limiter (M-409). It is a POD profile -- meq::ProfileKind::EndPieceSpline,
	 * the same expression in SourceView's evaluateProfile() -- so a source
	 * holding it keeps the device routes.
	 *
	 * PAST @ref rightLimit -- the magnetic axis, Psi = 1, for the source's
	 * gg' -- it is the end piece's tangent line there: value and slope
	 * continuous, curvature zero. Psi > 1 is only a located axis's
	 * overshoot, which the function does not define, and the end piece's
	 * cubic grows there with the innermost knot's third difference: on
	 * InnerSolveStall's spline it made the bordered Newton's trials orders
	 * worse than its model and the solve stalled. A table's taper, flat
	 * within a tenth of the span, curves as sharply and stalls it too
	 * (M-410).
	 */
	class EndPieceSplineProfile : public SplineProfile
	{
		public:
			/// As SplineProfile's: at least two knots, strictly increasing.
			/// @a rightLimitIn, at or past the last knot, is where the end
			/// piece gives way to its tangent line; infinity carries it on
			/// forever.
			explicit EndPieceSplineProfile( std::vector<Knot> data,
			                                double rightLimitIn = std::numeric_limits<double>::infinity() );

			/// Where the right end piece gives way to the taper.
			double rightLimit() const { return rightLimitValue; }

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			double doublePrime( double psi ) const override;
			double thirdPrime( double psi ) const override;
			/// The three above, each to the bit, from one interval search
			/// inside the table.
			void valueAndDerivatives( double psi, double &value, double &slope,
			                          double &curvature ) const override;

			/// Nothing: the end pieces are the function, not a continuation.
			void tableReach( double low, double high, TableReach &out ) const override;

			/**
			 * d(value)/d(entry) and d(prime)/d(entry) of WHAT THIS PROFILE
			 * EVALUATES, branch for branch: inside the knots SplineProfile's
			 * interval weights; past an end knot the end piece's Taylor
			 * polynomial, whose coefficients endPieceCurvature() makes from
			 * the end interval's four entries; past the right limit the
			 * tangent line there. SplineProfile's own weights describe its
			 * flattening continuation past the ends, which this profile does
			 * not evaluate.
			 */
			void tableWeights( double psi, SplineProfile const &table,
			                   double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			/// The same branches' curvature: the end piece's c + d j, zero
			/// past the right limit.
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;

			/**
			 * REFUSED: the only source that holds one, a q-driven gg', reads it
			 * through its slope alone, so no dF/dpsi takes its curvature as a
			 * level, and SplineProfile's continuation of it past the ends is
			 * not this profile's.
			 * @throws std::logic_error, both.
			 */
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;

			/// An EndPieceSplineProfile, with this one's right limit.
			std::shared_ptr<SplineProfile const> withEntries( std::vector<double> const &entries ) const override;

		private:
			double rightLimitValue;
			/// The right end piece's value, slope and curvature at @a psi.
			void rightPiece( double psi, double &value, double &slope, double &curvature ) const;
	};

	/**
	 * The second and third derivatives of the Hermite cubic on knots @a a and
	 * @a b at @a b when @a atRight, else at @a a: the end piece's Taylor
	 * coefficients past that end. meq::SourceView's endPieceCurvature() is
	 * this, to the operation.
	 */
	void endPieceCurvature( Knot const &a, Knot const &b, bool atRight, double &second, double &third );

	/**
	 * A MIRROR'S BAND TABLE, READ ON ITS BAND AND NOWHERE ELSE
	 * (MIRROR-BAND-PLAN.md MB-0; meq::bandTable()).
	 *
	 * A band table spans the whole plasma, so a read past an end is a reader
	 * that skipped the support's gate, or a point the cut rule classifies
	 * inside whose flux sits past a label by round-off. Neither may read an
	 * invented continuation: EVERY READ IS TAKEN AT THE ARGUMENT CLAMPED TO
	 * THE KNOTS, value and derivatives alike, so the profile is the end
	 * knot's one-sided reading there, and a read past an end is COUNTED,
	 * process-wide, with the largest distance it went (outsideReads(),
	 * outsideReach()). A test resets the count, runs a solve, and asserts how
	 * far any read went; production pays one comparison a read.
	 *
	 * Thread-safe: the count and the reach are atomics, touched only by a
	 * read outside, and neither feeds back into a value.
	 */
	class BandSplineProfile : public SplineProfile
	{
		public:
			/// As SplineProfile's: at least two knots, strictly increasing.
			explicit BandSplineProfile( std::vector<Knot> data );

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			double doublePrime( double psi ) const override;
			double thirdPrime( double psi ) const override;
			void valueAndDerivatives( double psi, double &value, double &slope,
			                          double &curvature ) const override;
			void tableWeights( double psi, SplineProfile const &table,
			                   double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;
			/// A BandSplineProfile.
			std::shared_ptr<SplineProfile const> withEntries( std::vector<double> const &entries ) const override;

			/// Reads past an end, every band table in the process, since the
			/// last resetOutsideReads().
			static std::size_t outsideReads();
			/// The largest distance past an end any of them went.
			static double outsideReach();
			static void resetOutsideReads();

		private:
			/// @a psi clamped to the knots, counting a read outside.
			double clamped( double psi ) const;
	};

	/// Write a profile in the format SplineProfile::fromStream() reads.
	std::ostream & operator<<( std::ostream & os, SplineProfile const & profile );


	/**
	 * THE NOT-A-KNOT CUBIC SPLINE THROUGH VALUES AT UNIFORM KNOTS, AS A LINEAR
	 * MAP OF THOSE VALUES: its CARDINAL BASIS, phi_k( x ) being the spline
	 * through one at knot k and zero at every other.
	 *
	 * WHY IT EXISTS BESIDE SplineProfile. A Hermite table takes its slopes as
	 * data, so a function of its knot VALUES alone has to make the slopes up,
	 * and the interpolant is then C^1 with a second derivative that jumps at
	 * every knot. This one is C^2 and depends on the values and nothing else:
	 * f( x ) = sum_k f_k phi_k( x ) exactly, so d f( x )/d f_k = phi_k( x ) at
	 * every derivative level. That is what the bordered midplane gauge needs
	 * of its crossings when R_0 at the knots are unknowns of the Newton
	 * (GradShafranovSolver::setMidplaneGaugeKnots()): the source's column for
	 * knot k is the chain rule through phi_k, and phi_k is this.
	 *
	 * NOT-A-KNOT and not natural: a natural spline puts f'' = 0 at both ends,
	 * which is an O( h^2 ) error there; not-a-knot keeps the O( h^4 ) of the
	 * interior to the ends. Each phi_k spans the whole range, decaying by about
	 * 2 - sqrt( 3 ) = 0.27 a knot away from k.
	 *
	 * Outside [ lower, upper ] the value is clamped to the nearer end and both
	 * derivatives are zero -- SplineProfile's convention.
	 */
	class CardinalSpline
	{
		public:
			/// @throws std::invalid_argument for fewer than four knots, which
			///         not-a-knot needs, or a range that is not finite and
			///         increasing.
			CardinalSpline( double lower, double upper, std::size_t knots );

			std::size_t size() const;
			double lower() const;
			double upper() const;
			/// The k-th knot's abscissa, lower + k ( upper - lower )/( size - 1 ).
			double knot( std::size_t k ) const;

			/**
			 * phi_k( x ), phi_k'( x ) and phi_k''( x ) for every k, into arrays
			 * of size() entries; any of the three may be null.
			 */
			void basis( double x, double *value, double *slope, double *curvature ) const;

			/// The spline's knot second derivatives, sum_j A_kj f_j: what
			/// evaluate() reads, so a caller holding values takes them once.
			std::vector<double> curvatures( std::vector<double> const &values ) const;

			/// The spline through @a values, whose curvatures() are
			/// @a curvatures, and its two derivatives at x.
			void evaluate( std::vector<double> const &values,
			               std::vector<double> const &curvatures, double x,
			               double &value, double &slope, double &curvature ) const;

			/// That spline's third derivative at x, constant on each interval
			/// and zero outside [ lower, upper ], as the other two are.
			double thirdDerivative( std::vector<double> const &curvatures, double x ) const;

		private:
			// The interval holding x, clamped into [ 0, size - 2 ].
			std::size_t interval( double x ) const;

			double xLower, xUpper, spacing;
			std::size_t count;
			// A_kj, row k: the knot curvature M_k as a combination of the
			// values. Dense and K^2, since every phi_j reaches every knot.
			std::vector<double> curvatureMap;
	};

	/**
	 * A meq::CardinalSpline through given values, as a meq::Profile.
	 *
	 * The curvatures are taken once at construction, so an evaluation is one
	 * interval's cubic. Shares its basis by pointer: the bordered midplane
	 * gauge builds one of these per Newton trial on the same knots.
	 */
	class CardinalSplineProfile : public Profile
	{
		public:
			/// @throws std::invalid_argument for a null basis or a value count
			///         that is not its size().
			CardinalSplineProfile( std::shared_ptr<CardinalSpline const> basis,
			                       std::vector<double> values );

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			/// Continuous: the spline is C^2, so unlike SplineProfile's this does
			/// not jump at a knot.
			double doublePrime( double psi ) const override;
			/// Constant on each interval, jumping at a knot.
			double thirdPrime( double psi ) const override;
			/// The three above from one CardinalSpline::evaluate().
			void valueAndDerivatives( double psi, double &value, double &slope,
			                          double &curvature ) const override;

			CardinalSpline const & basis() const;
			std::vector<double> const & values() const;

		private:
			std::shared_ptr<CardinalSpline const> splineBasis;
			std::vector<double> valueData;
			std::vector<double> curvatureData;
	};

	/**
	 * THE VARIABLE A TABLE IS TABULATED IN, against the normalised flux every
	 * profile here is a function of. PYTHON-PLAN.md, PY-2.
	 *
	 * `Psi` is MEQ's own, ( psi - psi_bnd )/( psi_ax - psi_bnd ): 0 at the
	 * boundary, 1 at the axis or a mirror's inner label
	 * (docs/normalised_flux.rst), and what a normalised source's profile file
	 * is in. `PsiN` is the conventional normalised poloidal flux, 1 - Psi, 0
	 * at the axis -- geq's psi_n -- and `SqrtPsiN` its square root, the usual
	 * rho. `PoloidalFlux` is psi itself, Wb/rad, the total flux the .nc's
	 * `psi` is: what an unnormalised source's profiles are functions of, and
	 * for a normalised one a map that moves with the labels
	 * (meq::FluxTableProfile). `RMidplane` is the radius, m, where the
	 * surface crosses z = 0: a mirror's, mapped through a crossing R_0( Psi )
	 * HELD for the solve (meq::CompositeProfile, makeNormalisedSource()).
	 *
	 * **A NAME, NOT A DEFAULT, WHEREVER A CALLER CHOOSES ONE**: tables read in
	 * psi_n where Psi was meant converge, at full order, to an answer 8.56e-04
	 * away (MEASUREMENTS.md M-263's mutation), so the swap is silent.
	 */
	enum class ProfileAbscissa
	{
		Psi,
		PsiN,
		SqrtPsiN,
		PoloidalFlux,
		RMidplane
	};

	/// One profile handed in as a table in place of a file: knots in
	/// `abscissa`, with the derivative in that variable too.
	struct ProfileTable
	{
		ProfileAbscissa abscissa = ProfileAbscissa::Psi;
		std::vector<Knot> knots;
		/// A mirror's band table (meq::bandTable()), on psi_N in [ 0, 1 ]:
		/// profileFromTable() makes a meq::BandSplineProfile, read on the
		/// band and nowhere else.
		bool band = false;
	};

	/// Tables by the slot they replace, named by the key that names the file
	/// less `File`: "Omega", "GGPrime", "species.<Name>.Density",
	/// "species.<Name>.Temperature".
	using ProfileTables = std::map<std::string, ProfileTable>;

	/**
	 * A table as a profile of Psi -- ALWAYS A SplineProfile, the one a file of
	 * the mapped knots would make, so the device path reads every table
	 * (meq::SourceView) and the solver sees a C^1 cubic in Psi whatever the
	 * table was written in.
	 *
	 * `Psi` is the table's own SplineProfile, to the bit, and so is
	 * `PoloidalFlux`, a profile of psi for a source whose argument is psi; a
	 * normalised source wraps it in a FluxTableProfile. So is `RMidplane`, a
	 * profile of R, which a normalised source composes with its held
	 * crossing (CompositeProfile). `PsiN` is
	 * RE-KNOTTED EXACTLY: x = 1 - Psi is affine, and a Hermite cubic composed
	 * with an affine map is the Hermite cubic on the mapped knots, so the knots
	 * reverse, each abscissa becomes 1 - x and each slope changes sign.
	 *
	 * `SqrtPsiN` IS RE-KNOTTED AT ITS OWN KNOTS, Psi_i = 1 - x_i^2, with the
	 * value carried over and the slope f'( x )/( -2x ), and at the axis, x = 0,
	 * that slope's limit -f''( 0 )/2, f'' read off the first interval as the
	 * even function the profile is required to be.
	 * Not exact, as the affine map is: the cubic in Psi agrees with the table
	 * at every knot, value and slope, and between them to the tabulation's
	 * own order. **COMPOSITION, g( Psi ) = f( sqrt( 1 - Psi ) ), IS THE
	 * OTHER ROUTE AND IT IS NOT TAKEN FOR TWO REASONS**: the
	 * device path cannot read a composed profile, and its second derivative
	 * grows like ( 1 - Psi )^( -1/2 ) at the axis, which a cubic in x with
	 * zero slope there still carries through its x^3 term; the re-knotted
	 * cubic has neither. A table that reaches the axis is continued past it,
	 * linearly, to sqrtPsiNBeyondAxis; profileFromTable() says why.
	 *
	 * @throws std::invalid_argument for a table SplineProfile refuses -- fewer
	 *         than two knots, a non-finite entry, abscissae not increasing --
	 *         and for a `SqrtPsiN` table below x = 0, or that reaches x = 0
	 *         with a slope there: a profile smooth in the flux is even in rho,
	 *         and one that is not has a slope in Psi unbounded at the axis.
	 */
	std::shared_ptr<Profile const> profileFromTable( ProfileTable const & table );

	/**
	 * profileFromTable() AS THE LINEAR MAP IT IS, from the TABLE's entries to
	 * the entries of the SplineProfile it makes: each laid out as
	 * meq::SplineProfile::entries() is, 2i a knot's value and 2i + 1 its
	 * slope, with the table's slopes in the table's own abscissa.
	 *
	 * Every abscissa's re-knotting is linear in the values and slopes at fixed
	 * abscissae: `Psi`, `psi` and `R_midplane` are the identity, `psi_n`
	 * reverses the knots and negates each slope, and `sqrt_psi_n` carries each
	 * value over and divides each slope by -2x -- its axis slope a
	 * combination of the first interval's three entries and its continuation
	 * knot one of the axis knot's two. So a column of
	 * GradShafranovSolver::applyTableDerivative() in the SplineProfile's
	 * entries is one in the table's by this map, and a transposed row comes
	 * back through applyTranspose(). `TableDerivative` in ProfilesTests holds
	 * it to profileFromTable() of a perturbed table.
	 *
	 * THE AXIS SLOPE OF A `sqrt_psi_n` TABLE THAT REACHES x = 0 MAPS TO
	 * NOTHING: profileFromTable() requires it to be zero (relative to the
	 * table's steepest) and reads it nowhere, so its column is empty.
	 */
	struct TableEntryMap
	{
		struct Term
		{
			std::size_t profileEntry;
			std::size_t tableEntry;
			double coefficient;
		};

		std::size_t profileEntries = 0;
		std::size_t tableEntries = 0;
		std::vector<Term> terms;

		/// The profile's entries from the table's: @a profileDelta =
		/// M @a tableDelta. @throws std::invalid_argument on a size mismatch.
		std::vector<double> apply( std::vector<double> const &tableDelta ) const;
		/// The table's from the profile's: M^T @a profileWeights.
		std::vector<double> applyTranspose( std::vector<double> const &profileWeights ) const;
	};

	/// @throws std::invalid_argument for a table profileFromTable() refuses.
	TableEntryMap tableEntryMap( ProfileTable const &table );

	/**
	 * THE TWO LABELS A NORMALISED SOURCE IS AT, shared with the tables that read
	 * them. The source writes them in setNormalisation(), once per residual
	 * evaluation and before any thread reads them, and nothing else writes.
	 */
	struct FluxLabels
	{
		double axis = 1.0;
		double boundary = 0.0;
	};

	/**
	 * A TABLE IN psi, AS A PROFILE OF Psi FOR A NORMALISED SOURCE:
	 * g( Psi ) = span^k f( psi_bnd + span Psi ), span = psi_ax - psi_bnd, with
	 * g' = span^( k + 1 ) f' and g'' = span^( k + 2 ) f'', each the exact
	 * derivative of the one before, at whatever labels the source was last set
	 * to. k = 0 FOR A VALUE -- a density, a temperature, omega -- and k = 1
	 * FOR A DERIVATIVE IN THE FLUX: a normalised source's GGPrime is
	 * d( g^2/2 )/dPsi, which it divides by the span, so a table of
	 * d( g^2/2 )/dpsi reaches it multiplied by the span once.
	 *
	 * WHAT IT IS FOR. A profile in psi itself does not move with the labels at
	 * fixed psi, and a normalised source whose every profile is one, or a
	 * constant, has F label-free at fixed psi: its derivatives in the labels are
	 * zero, exactly, which meq::NormalisedRotatingSource::setProfilesInFlux()
	 * is how it is told. One such table beside a profile in Psi would make
	 * those derivatives neither the Psi form nor zero, and makeNormalisedSource()
	 * refuses the pair.
	 *
	 * Not a SplineProfile, so the device path does not read it and a source
	 * holding one evaluates on the host (meq::SourceView).
	 */
	class FluxTableProfile : public Profile
	{
		public:
			/// @param tableIn    the table, a profile of psi.
			/// @param labelsIn   the source's labels; borrowed by sharing.
			/// @param spanPower  k above: 0 for a value, 1 for a derivative.
			/// @throws std::invalid_argument for a null table or labels, or a
			///         power that is neither.
			FluxTableProfile( std::shared_ptr<Profile const> tableIn,
			                  std::shared_ptr<FluxLabels const> labelsIn,
			                  int spanPower = 0 );

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			double doublePrime( double psi ) const override;
			double thirdPrime( double psi ) const override;
			/// The table's, over the psi of [ low, high ].
			void tableReach( double low, double high, TableReach &out ) const override;

			/// The table's, at psi_bnd + span Psi: the value's times span^k,
			/// the slope's times span^( k + 1 ).
			void tableWeights( double psi, SplineProfile const &table,
			                   double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			/// The table's, times span^( k + 2 ).
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;
			/// The table's, times span^( k + 2 ), its slope span^( k + 3 ).
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;
			void tables( std::vector<SplineProfile const *> &out ) const override;

		private:
			std::shared_ptr<Profile const> inPsi;
			std::shared_ptr<FluxLabels const> labels;
			int power;
	};

	/**
	 * A PROFILE OF A PROFILE: g( x ) = outer( inner( x ) ), with
	 * g' = outer'( inner ) inner' and g'' = outer''( inner ) inner'^2
	 * + outer'( inner ) inner'', each the exact derivative of the one before.
	 * What an `RMidplane` table is to a normalised source: outer the table in
	 * R, inner the held crossing R_0( Psi ). Outside inner's range inner
	 * clamps, so g holds outer's value there with no slope.
	 *
	 * Not a SplineProfile, so the device path does not read it (meq::
	 * SourceView) and a source holding one evaluates on the host.
	 */
	class CompositeProfile : public Profile
	{
		public:
			/// @throws std::invalid_argument for either null.
			CompositeProfile( std::shared_ptr<Profile const> outerIn,
			                  std::shared_ptr<Profile const> innerIn );

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			double doublePrime( double psi ) const override;
			/// outer''' inner'^3 + 3 outer'' inner' inner'' + outer' inner'''.
			double thirdPrime( double psi ) const override;
			/// outer's, over inner's image of [ low, high ].
			void tableReach( double low, double high, TableReach &out ) const override;

			/// outer's, at inner( x ), the slope's times inner'( x ).
			/// @throws std::logic_error if @a table is one inner reads: the
			///         composition is not linear in inner's entries, and the
			///         one inner in this tree -- a mirror's held crossing --
			///         is not a table anything differentiates in.
			void tableWeights( double psi, SplineProfile const &table,
			                   double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			/// outer's curvature's at inner( x ) times inner'^2, and its
			/// slope's times inner''; refuses what tableWeights() refuses.
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;
			/**
			 * doublePrime()'s expression with each profile's curvature its
			 * continuous one: C_outer( inner ) inner'^2 + outer'( inner ) C_inner,
			 * and its exact derivative, in which inner'' and outer'' -- the
			 * derivatives of the slopes -- are the profiles' own.
			 */
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;
			/// outer's tables only; see tableWeights().
			void tables( std::vector<SplineProfile const *> &out ) const override;

		private:
			std::shared_ptr<Profile const> outer;
			std::shared_ptr<Profile const> inner;
	};

	/// How far past the axis a `SqrtPsiN` table that reaches it is continued,
	/// linearly, by profileFromTable(): rho cannot name Psi > 1, and an
	/// overshooting iterate needs a profile there that is C^1 through the axis.
	/// rotating-normalised's own table reaches as far.
	inline constexpr double sqrtPsiNBeyondAxis = 1.5;

	/// "Psi", "psi_n", "sqrt_psi_n", "psi", "R_midplane": the names a front
	/// end takes. @throws std::invalid_argument naming the five for any other.
	ProfileAbscissa profileAbscissaNamed( std::string const & name );
	char const * profileAbscissaName( ProfileAbscissa abscissa );

	/**
	 * THE HERMITE KNOTS OF @a profile AT @a at: its value and slope there,
	 * which is what a SplineProfile interpolates by. Between consecutive
	 * points the result reproduces @a profile EXACTLY where it is a cubic
	 * there, so a profile that is piecewise cubic with its breaks among @a at
	 * -- gg' of a cubic spline in g^2 is piecewise quadratic -- becomes a
	 * SplineProfile, which has a device form (makeProfileView()). Past the
	 * first and last point the SplineProfile continues as tables do (M-360),
	 * not as @a profile does. MEASUREMENTS.md M-386.
	 * @throws std::invalid_argument for fewer than two points or points not
	 *         strictly ascending.
	 */
	std::vector<Knot> hermiteKnots( Profile const &profile, std::vector<double> const &at );

}

#endif // MEQ_PROFILES_HPP
