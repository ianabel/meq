/*
 * dR/dT: THE FIELD RESIDUAL'S DERIVATIVE IN THE SOURCE'S TABLE ENTRIES,
 * ASSEMBLED, AGAINST A DIFFERENCE OF THE ASSEMBLED RESIDUAL.
 *
 * MANTA-EQUILIBRIUM-PLAN.md section 4.2. MaNTA's response G'( p ) dp needs
 * dR/dT -- how MEQ's residual moves when a profile table's knot values and
 * slopes move -- applied to a direction and, for the adjoint, transposed; and
 * the content-driven solve (section 4.8) needs its columns as the border
 * columns of knots that are unknowns. GradShafranovSolver::
 * applyTableDerivative() is the first, applyTableDerivativeTranspose() the
 * second, and this file holds both to the residual itself:
 *
 *   * every column, one table entry at a time, against a central difference
 *     of GradShafranovSolver::evaluateResidual() with that one entry moved --
 *     CLAUDE_HDGGS.md's unit-ladder check, the ASSEMBLED derivative against a
 *     difference of the ASSEMBLED residual, at the converged state;
 *   * the transpose against the forward by < w, A v > = < A^T w, v > on
 *     random vectors, which is exact arithmetic and so holds to round-off;
 *   * a table in sqrt( psi_n ) -- MaNTA's label, D1 -- once more at the
 *     table's own entries, through meq::tableEntryMap(), against a difference
 *     taken by re-knotting the moved table with profileFromTable(): the end to
 *     end check of the map MaNTA's state reaches the source by.
 *
 * On two solves: a fixed-boundary one with no border at all (an unnormalised
 * rotating source, tables in psi, plain Newton), and one with the bordered
 * Newton -- psi_ax an unknown -- for the rotating source in normalised flux
 * (two species by the closed form, three by the root find) and for the MHD
 * source whose g g' table is what the q-driven solve replaces -- once as a
 * plain table and once as the loop's own meq::EndPieceSplineProfile, read
 * through its end pieces between its outermost knots and the edge and the
 * axis.
 *
 * WHAT THE CONTROL IS. Each column is differenced by Richardson's
 * ( 4 D( h/2 ) - D( h ) )/3 at h = 1e-4 of the entry: F is linear in a density
 * table at two species and in g g' always, and nonlinear in a temperature and
 * omega, where a plain central difference at 1e-6 carries an h^2 the steep
 * carbon exponent makes visible; the root find carries a stopping noise of
 * 1e-14 relative that a small step reads back. Neither is in the analytic
 * column, so the control is made to be the better of the two and the bound is
 * the control's.
 *
 * The tables are told apart by IDENTITY (meq::SplineProfile::tableWeights()),
 * so a moved table has to reach the source as the same object: the source is
 * built on SwappableProfile, which forwards to whichever table it is holding,
 * and the analytic side always asks about the table it was built with.
 */
#define BOOST_TEST_MODULE TableDerivative
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "mfem.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/SourceRule.hpp"
#include "meq/SafetyFactor.hpp"
#include "meq/Source.hpp"
#include "convergence/ConvergenceHarness.hpp"

namespace
{
	using meq::tests::standardBox;

	/// A profile that is whichever table it holds now: what lets the control
	/// move one table under a source built once.
	class SwappableProfile : public meq::Profile
	{
		public:
			explicit SwappableProfile( std::shared_ptr<meq::SplineProfile const> table )
				: original( table ), current( std::move( table ) )
			{
			}

			void hold( std::shared_ptr<meq::SplineProfile const> table )
			{
				current = std::move( table );
			}

			void restore()
			{
				current = original;
			}

			meq::SplineProfile const &table() const
			{
				return *original;
			}

			double operator()( double x ) const override { return ( *current )( x ); }
			double prime( double x ) const override { return current->prime( x ); }
			double doublePrime( double x ) const override { return current->doublePrime( x ); }

			void tableWeights( double x, meq::SplineProfile const &table, double valueScale,
			                   double slopeScale, meq::TableWeights &out ) const override
			{
				current->tableWeights( x, table, valueScale, slopeScale, out );
			}

			double thirdPrime( double x ) const override { return current->thirdPrime( x ); }

			void curvatureWeights( double x, meq::SplineProfile const &table, double scale,
			                       meq::TableWeights &out ) const override
			{
				current->curvatureWeights( x, table, scale, out );
			}

			void tables( std::vector<meq::SplineProfile const *> &out ) const override
			{
				current->tables( out );
			}

		private:
			std::shared_ptr<meq::SplineProfile const> original;
			std::shared_ptr<meq::SplineProfile const> current;
	};

	using Swappable = std::shared_ptr<SwappableProfile>;

	Swappable swappable( meq::ProfileTable const &table )
	{
		auto spline = std::dynamic_pointer_cast<meq::SplineProfile const>( meq::profileFromTable( table ) );
		BOOST_REQUIRE( spline );
		return std::make_shared<SwappableProfile>( spline );
	}

	/// A table of f( x ) = a + b u + c u^2 on uniform knots of x in
	/// [ lower, upper ], with u = 1 - x^2 for a sqrt( psi_n ) table -- even in
	/// rho, as profileFromTable() requires at the axis -- and u = x otherwise.
	meq::ProfileTable polynomialTable( meq::ProfileAbscissa abscissa, double lower, double upper,
	                                   int intervals, double a, double b, double c )
	{
		bool const even = abscissa == meq::ProfileAbscissa::SqrtPsiN;
		meq::ProfileTable table;
		table.abscissa = abscissa;
		for ( int k = 0; k <= intervals; ++k )
		{
			double const x = lower + ( upper - lower )*k/intervals;
			double const u = even ? 1.0 - x*x : x;
			double const du = even ? -2.0*x : 1.0;
			table.knots.push_back( meq::Knot{ x, a + b*u + c*u*u, ( b + 2.0*c*u )*du } );
		}
		return table;
	}

	/// Everything one case holds: the source, the profiles it was built on
	/// and the tables behind them, and the converged solver.
	struct Case
	{
		std::string name;
		std::unique_ptr<mfem::Mesh> mesh;
		std::vector<Swappable> profiles;
		std::shared_ptr<meq::Source> source;
		std::unique_ptr<mfem::ConstantCoefficient> zero;
		std::unique_ptr<meq::GradShafranovSolver> solver;
		bool converged = false;
	};

	void solve( Case &c, meq::NormalisedSource *normalised, double psiAxisGuess, int n, int order )
	{
		c.mesh = std::make_unique<mfem::Mesh>( meq::tests::makeMesh( standardBox(), n ) );
		c.zero = std::make_unique<mfem::ConstantCoefficient>( 0.0 );
		c.solver = std::make_unique<meq::GradShafranovSolver>( *c.mesh, order );
		if ( normalised )
			c.solver->setSource( *normalised, psiAxisGuess );
		else
			c.solver->setSource( *c.source );
		c.solver->setBoundaryData( *c.zero );
		c.solver->setNewtonControl( 1.0e-12, 1.0e-14, 40 );
		try
		{
			c.solver->solve();
			c.converged = true;
		}
		catch ( std::exception const &error )
		{
			std::printf( "  %s did not converge: %s\n   ", c.name.c_str(), error.what() );
			for ( double r : c.solver->newtonResiduals() )
				std::printf( " %.2e", r );
			std::printf( "\n" );
		}
	}

	std::vector<meq::Species> species( std::vector<Swappable> const &p, std::size_t count )
	{
		// p: every temperature, then every density but the electrons' (last,
		// neutralising). Ions +1, then helium +2; normalised units.
		std::vector<meq::Species> out( count );
		for ( std::size_t s = 0; s < count; ++s )
		{
			bool const electron = s + 1 == count;
			out[ s ].mass = electron ? 1.0e-4 : ( s == 0 ? 1.0 : 2.0 );
			out[ s ].charge = electron ? -1.0 : ( s == 0 ? 1.0 : 2.0 );
			out[ s ].temperature = p[ s ];
			if ( !electron )
				out[ s ].density = p[ count + s ];
		}
		out[ count - 1 ].density = meq::neutralisingDensity( out, count - 1 );
		return out;
	}

	/// The rotating profiles in sqrt( psi_n ), MaNTA's label: temperatures,
	/// densities, omega, then g g' in psi_n.
	std::vector<Swappable> rotatingProfiles( std::size_t count, meq::ProfileAbscissa abscissa,
	                                         double lower, double upper )
	{
		double const slope = 1.0;
		double const omega = count == 2 ? 1.2 : 0.6;
		std::vector<Swappable> p;
		for ( std::size_t s = 0; s < count; ++s )
			p.push_back( swappable( polynomialTable( abscissa, lower, upper, 6,
			                                         0.5 + 0.05*s, 0.15*slope, 0.1 ) ) );
		for ( std::size_t s = 0; s + 1 < count; ++s )
			p.push_back( swappable( polynomialTable( abscissa, lower, upper, 6,
			                                         0.1/( 1.0 + 19.0*s ), 0.1/( 1.0 + 19.0*s )*slope, 0.02/( 1.0 + 19.0*s ) ) ) );
		p.push_back( swappable( polynomialTable( abscissa, lower, upper, 6, omega, 0.25*slope, 0.1 ) ) );
		return p;
	}

	/// The fixed-boundary case with NO border: an unnormalised rotating
	/// source, every table in psi itself, by plain Newton.
	Case unborderedRotating()
	{
		Case c;
		c.name = "fixed boundary, no border (rotating, tables in psi)";
		meq::ProfileAbscissa const psi = meq::ProfileAbscissa::PoloidalFlux;
		c.profiles = rotatingProfiles( 2, psi, -0.01, 0.05 );
		c.profiles.push_back( swappable( polynomialTable( psi, -0.01, 0.05, 6, 0.05, -0.3, 0.0 ) ) );
		std::vector<meq::Species> const s = species( c.profiles, 2 );
		c.source = std::make_shared<meq::RotatingSource>( s, c.profiles[ 3 ], c.profiles[ 4 ], 1.0, 1.0 );
		solve( c, nullptr, 0.0, 8, 2 );
		return c;
	}

	/// The bordered Newton, psi_ax an unknown: a rotating source in Psi with
	/// its tables in sqrt( psi_n ) and g g' in psi_n.
	Case borderedRotating( std::size_t count )
	{
		Case c;
		c.name = count == 2 ? "bordered, rotating, two species (closed form)"
		                    : "bordered, rotating, three species (root find)";
		c.profiles = rotatingProfiles( count, meq::ProfileAbscissa::SqrtPsiN, 0.0, 1.0 );
		c.profiles.push_back( swappable( polynomialTable( meq::ProfileAbscissa::PsiN, 0.0, 1.0, 6,
		                                                  0.05, -0.02, 0.0 ) ) );
		std::vector<meq::Species> const s = species( c.profiles, count );
		auto source = std::make_shared<meq::NormalisedRotatingSource>( s, c.profiles[ 2*count - 1 ],
			c.profiles[ 2*count ], 1.0, 0.1, 1.0 );
		c.source = source;
		solve( c, source.get(), 0.1, count == 2 ? 8 : 6, 2 );
		return c;
	}

	/// The bordered Newton on the MHD source in normalised flux, both
	/// profiles tables in Psi: the g g' table is what the q-driven solve
	/// replaces (NormalisedMHDSource::setGGPrime()).
	Case borderedMHD()
	{
		Case c;
		c.name = "bordered, MHD (p' and g g' tables in Psi)";
		meq::ProfileAbscissa const in = meq::ProfileAbscissa::Psi;
		c.profiles.push_back( swappable( polynomialTable( in, 0.0, 1.0, 6, 0.3, 0.3, 0.1 ) ) );
		c.profiles.push_back( swappable( polynomialTable( in, 0.0, 1.0, 6, 0.2, 0.1, 0.0 ) ) );
		auto source = std::make_shared<meq::NormalisedMHDSource>( c.profiles[ 0 ], c.profiles[ 1 ], 0.3, 1.0 );
		c.source = source;
		solve( c, source.get(), 0.3, 8, 2 );
		return c;
	}

	std::vector<meq::SplineProfile const *> tablesOf( Case const &c )
	{
		std::vector<meq::SplineProfile const *> out;
		for ( Swappable const &p : c.profiles )
			out.push_back( &p->table() );
		return out;
	}

	/// R at the converged state with profile @a which holding @a table.
	mfem::Vector residualWith( Case &c, std::size_t which, std::shared_ptr<meq::SplineProfile const> table )
	{
		c.profiles[ which ]->hold( std::move( table ) );
		mfem::Vector out;
		c.solver->evaluateResidual( c.solver->state(), out );
		c.profiles[ which ]->restore();
		return out;
	}

	/// Richardson's ( 4 D( h/2 ) - D( h ) )/3 of R in one entry of one table.
	mfem::Vector differencedColumn( Case &c, std::size_t which, std::size_t entry )
	{
		meq::SplineProfile const &table = c.profiles[ which ]->table();
		std::vector<double> const entries = table.entries();
		double const h = 1.0e-4*( 1.0 + std::abs( entries[ entry ] ) );
		auto moved = [ & ]( double by )
		{
			std::vector<double> shifted = entries;
			shifted[ entry ] += by;
			return residualWith( c, which, table.withEntries( shifted ) );
		};
		auto central = [ & ]( double step )
		{
			mfem::Vector d = moved( step );
			d -= moved( -step );
			d /= 2.0*step;
			return d;
		};
		mfem::Vector out = central( h/2.0 );
		out *= 4.0;
		out -= central( h );
		out /= 3.0;
		return out;
	}

	double norm( mfem::Vector const &v )
	{
		return v.Norml2();
	}

	struct Agreement
	{
		double worst = 0.0;        ///< max over columns, relative to the largest column
		double largest = 0.0;
		std::size_t columns = 0;
	};

	/// Every column of every table against its differenced control.
	Agreement checkColumns( Case &c )
	{
		std::vector<meq::SplineProfile const *> const tables = tablesOf( c );
		std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( tables );
		std::size_t const total = offsets.back();

		std::vector<std::vector<double>> units( total, std::vector<double>( total, 0.0 ) );
		for ( std::size_t e = 0; e < total; ++e )
			units[ e ][ e ] = 1.0;
		std::vector<mfem::Vector> analytic;
		c.solver->applyTableDerivative( c.solver->state(), tables, units, analytic );

		Agreement out;
		out.columns = total;
		for ( mfem::Vector const &column : analytic )
			out.largest = std::max( out.largest, norm( column ) );

		std::printf( "\n  %s: %zu tables, %zu entries, largest column %.3e\n", c.name.c_str(),
		             tables.size(), total, out.largest );
		std::printf( "    %6s %8s %14s %14s\n", "table", "entries", "worst column", "relative" );
		for ( std::size_t t = 0; t < tables.size(); ++t )
		{
			double tableWorst = 0.0, tableLargest = 0.0;
			for ( std::size_t e = 0; e < tables[ t ]->entryCount(); ++e )
			{
				mfem::Vector const &a = analytic[ offsets[ t ] + e ];
				mfem::Vector error = differencedColumn( c, t, e );
				error -= a;
				// Relative to the column, floored at a millionth of the largest:
				// an entry no point reads -- a knot beyond every Psi the state
				// reaches -- has a zero column and a difference of round-off.
				double const scale = std::max( norm( a ), 1.0e-6*out.largest );
				double const relative = norm( error )/scale;
				tableWorst = std::max( tableWorst, relative );
				tableLargest = std::max( tableLargest, norm( a ) );
				BOOST_TEST( relative < 1.0e-7, c.name << ": table " << t << " entry " << e
				            << ": the assembled column is " << norm( a ) << " and differs from a "
				            "difference of the assembled residual by " << relative << " relative" );
			}
			out.worst = std::max( out.worst, tableWorst );
			std::printf( "    %6zu %8zu %14.3e %14.3e\n", t, tables[ t ]->entryCount(),
			             tableLargest, tableWorst );
		}
		std::fflush( stdout );
		return out;
	}

	/// < w, A v > against < A^T w, v > on random vectors.
	double checkTranspose( Case &c, unsigned seed )
	{
		std::vector<meq::SplineProfile const *> const tables = tablesOf( c );
		std::size_t const total = meq::GradShafranovSolver::tableEntryOffsets( tables ).back();
		std::mt19937 random( seed );
		std::uniform_real_distribution<double> uniform( -1.0, 1.0 );

		double worst = 0.0;
		for ( int trial = 0; trial < 3; ++trial )
		{
			std::vector<double> v( total );
			for ( double &x : v )
				x = uniform( random );
			mfem::Vector w( c.solver->state().Size() );
			for ( int i = 0; i < w.Size(); ++i )
				w( i ) = uniform( random );

			std::vector<mfem::Vector> applied;
			c.solver->applyTableDerivative( c.solver->state(), tables, { v }, applied );
			std::vector<double> back;
			c.solver->applyTableDerivativeTranspose( c.solver->state(), tables, w, back );

			double const left = w*applied.front();
			double right = 0.0;
			for ( std::size_t e = 0; e < total; ++e )
				right += back[ e ]*v[ e ];
			// Against the sum of magnitudes the inner product cancels: that is
			// what its round-off is a fraction of.
			mfem::Vector magnitude( applied.front() );
			double scale = 0.0;
			for ( int i = 0; i < w.Size(); ++i )
				scale += std::abs( w( i )*magnitude( i ) );
			double const relative = std::abs( left - right )/scale;
			worst = std::max( worst, relative );
			BOOST_TEST( relative < 1.0e-13, c.name << ": < w, A v > = " << left << " and < A^T w, v > = "
			            << right << ", " << relative << " apart relative to the sum they cancel" );
		}
		std::printf( "    transpose: < w, A v > against < A^T w, v >, worst %.3e relative\n", worst );
		std::fflush( stdout );
		return worst;
	}

	void requireConverged( Case const &c )
	{
		BOOST_REQUIRE_MESSAGE( c.converged, c.name << " did not converge, so there is no state to "
		                       "differentiate at" );
		mfem::Vector r;
		c.solver->evaluateResidual( c.solver->state(), r );
		std::printf( "  %s: converged in %d, || R( state ) || = %.3e\n", c.name.c_str(),
		             c.solver->newtonIterations(), r.Norml2() );
	}
}

BOOST_AUTO_TEST_CASE( everyColumnIsTheDifferenceOfTheResidualWithoutABorder )
{
	Case c = unborderedRotating();
	requireConverged( c );
	checkColumns( c );
	checkTranspose( c, 11u );
}

BOOST_AUTO_TEST_CASE( everyColumnIsTheDifferenceOfTheResidualUnderTheBorderedNewton )
{
	for ( std::size_t count : { 2u, 3u } )
	{
		Case c = borderedRotating( count );
		requireConverged( c );
		checkColumns( c );
		checkTranspose( c, 17u + count );
	}
	Case c = borderedMHD();
	requireConverged( c );
	checkColumns( c );
	checkTranspose( c, 29u );
}

/*
 * THE TABLE'S OWN ENTRIES, rho = sqrt( psi_n ): a column in the table MaNTA
 * hands over is the profile's columns combined by meq::tableEntryMap(), and the
 * control re-knots the moved table through profileFromTable() as the source
 * factory does -- so this checks the map against the function it describes,
 * inside the assembled residual. The axis slope is held at zero by the table's
 * own rule and is not moved.
 */
BOOST_AUTO_TEST_CASE( aSqrtPsiNTablesColumnsComeThroughItsEntryMap )
{
	Case c = borderedRotating( 2 );
	requireConverged( c );
	std::vector<meq::SplineProfile const *> const tables = tablesOf( c );
	std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( tables );

	std::size_t const which = 2;   // the ion density
	meq::ProfileTable const table = polynomialTable( meq::ProfileAbscissa::SqrtPsiN, 0.0, 1.0, 6, 0.1, 0.1, 0.02 );
	meq::TableEntryMap const map = meq::tableEntryMap( table );

	double worst = 0.0;
	for ( std::size_t k = 0; k < map.tableEntries; ++k )
	{
		if ( k == 1 )
			continue;
		std::vector<double> unit( map.tableEntries, 0.0 );
		unit[ k ] = 1.0;
		std::vector<double> const inProfile = map.apply( unit );
		std::vector<double> direction( offsets.back(), 0.0 );
		std::copy( inProfile.begin(), inProfile.end(), direction.begin() + static_cast<long>( offsets[ which ] ) );
		std::vector<mfem::Vector> analytic;
		c.solver->applyTableDerivative( c.solver->state(), tables, { direction }, analytic );

		double const h = 1.0e-4*( 1.0 + std::abs( k % 2 == 0 ? table.knots[ k/2 ].value
		                                                     : table.knots[ k/2 ].derivative ) );
		auto moved = [ & ]( double by )
		{
			meq::ProfileTable shifted = table;
			( k % 2 == 0 ? shifted.knots[ k/2 ].value : shifted.knots[ k/2 ].derivative ) += by;
			return residualWith( c, which, std::dynamic_pointer_cast<meq::SplineProfile const>(
				meq::profileFromTable( shifted ) ) );
		};
		auto central = [ & ]( double step )
		{
			mfem::Vector d = moved( step );
			d -= moved( -step );
			d /= 2.0*step;
			return d;
		};
		mfem::Vector error = central( h/2.0 );
		error *= 4.0;
		error -= central( h );
		error /= 3.0;
		error -= analytic.front();
		double const relative = norm( error )/std::max( norm( analytic.front() ), 1.0e-12 );
		worst = std::max( worst, relative );
		BOOST_TEST( relative < 1.0e-7, "sqrt( psi_n ) table entry " << k << ": " << relative << " relative" );
	}
	std::printf( "  the ion density in sqrt( psi_n ), through tableEntryMap(): worst %.3e relative\n", worst );
}

/*
 * WHAT THE SUPPORT'S GATE AND THE TABLE'S CONTINUATION DO TO dR/dT.
 *
 * At a FIXED state neither moves with a table: the gate (F = 0 where
 * Psi <= 0, setPlasmaSupport()) reads psi and the labels, and the
 * continuation (a SplineProfile carries its end value and slope on past its
 * knots and tapers flat, M-360) reads the argument. So dR/dT there is the
 * exact linear map it is with the gate off, and the columns are checked to
 * the same bound with it on.
 *
 * AS A FUNCTION OF THE STATE the gate makes it not smooth, and this case
 * measures by how much: the columns of the ion density's EDGE entries -- the
 * value and the slope at Psi = 0, rho = 1 -- and g g''s value there, at the
 * converged state and at the state with psi_h lowered by eps ( psi_ax -
 * psi_bnd ), which carries every quadrature point's Psi down by eps. A point
 * that crosses Psi = 0 drops out of the gate's column whole; across the
 * table's end the continuation keeps value and slope continuous, so without
 * the gate the columns move by O( eps ) through a crossing too. The margin
 * -- the least Psi any quadrature point reads -- is how far the state can move
 * before the first crossing. MEASUREMENTS.md M-TABLEDERIV-2.
 */
namespace
{
	/// The least and largest Psi over the source's quadrature points, and
	/// how many are at or below the edge.
	std::pair<double, double> quadratureRange( Case &c, int &outside )
	{
		outside = 0;
		mfem::GridFunction const &psi = c.solver->potential();
		mfem::FiniteElementSpace const &space = *psi.FESpace();
		mfem::Mesh &mesh = *space.GetMesh();
		double const axis = c.solver->psiAxis();
		double const boundary = c.solver->psiBoundary();
		double lowest = 1.0e300, highest = -1.0e300;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IntegrationRule const &ir = mfem::IntRules.Get( el.GetGeomType(),
				meq::sourceRuleOrder( el.GetGeomType(),
				                      2*el.GetOrder() + tr.OrderW() + c.solver->sourceQuadratureOrder() ) );
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				double const x = ( psi.GetValue( e, ir.IntPoint( i ) ) - boundary )/( axis - boundary );
				if ( x <= 0.0 )
					++outside;
				lowest = std::min( lowest, x );
				highest = std::max( highest, x );
			}
		}
		return { lowest, highest };
	}
}

namespace
{
	/// Quadrature points with Psi in ( 0, eps ]: those lowering psi_h by
	/// eps ( psi_ax - psi_bnd ) carries across the edge.
	int crossings( Case &c, double eps )
	{
		mfem::GridFunction const &psi = c.solver->potential();
		mfem::FiniteElementSpace const &space = *psi.FESpace();
		mfem::Mesh &mesh = *space.GetMesh();
		double const axis = c.solver->psiAxis();
		double const boundary = c.solver->psiBoundary();
		int count = 0;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IntegrationRule const &ir = mfem::IntRules.Get( el.GetGeomType(),
				meq::sourceRuleOrder( el.GetGeomType(),
				                      2*el.GetOrder() + tr.OrderW() + c.solver->sourceQuadratureOrder() ) );
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				double const x = ( psi.GetValue( e, ir.IntPoint( i ) ) - boundary )/( axis - boundary );
				if ( x > 0.0 && x <= eps )
					++count;
			}
		}
		return count;
	}
}

BOOST_AUTO_TEST_CASE( theSupportsGateLeavesTheColumnsExactAtAFixedState )
{
	std::printf( "\n  THE EDGE ENTRIES' COLUMNS AGAINST A STATE LOWERED BY eps ( psi_ax - psi_bnd )\n" );
	for ( bool support : { false, true } )
	{
		/*
		 * Solved with the support OFF, as a fixed boundary is, and switched on
		 * at the converged state: the gate is then F = 0 at the quadrature
		 * points psi_h puts at or below psi_bnd, which on this coarse mesh are
		 * the ones beside the outboard wall where psi_h undershoots.
		 */
		Case c = borderedRotating( 2 );
		requireConverged( c );
		if ( support )
		{
			auto *normalised = dynamic_cast<meq::NormalisedSource *>( c.source.get() );
			BOOST_REQUIRE( normalised );
			normalised->setPlasmaSupport( true );
			c.solver->refreshPlasmaComponent( c.solver->state() );
			c.name += ", support switched on";
			checkColumns( c );
		}

		int outside = 0;
		auto const [ lowest, highest ] = quadratureRange( c, outside );
		std::printf( "  %s: Psi over the quadrature points in [ %.6e, %.6e ], %d at or below 0; "
		             "nodal psi_h in [ %.6e, %.6e ], psi_ax %.6e\n", c.name.c_str(), lowest, highest,
		             outside, c.solver->potential().Min(), c.solver->potential().Max(),
		             c.solver->psiAxis() );

		std::vector<meq::SplineProfile const *> const tables = tablesOf( c );
		std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( tables );
		// The ion density's value and slope at Psi = 0 -- its profile knot 0,
		// rho = 1 -- and g g''s value there, knot 0 of its table too.
		std::size_t const density = 2, ggPrime = 4;
		std::vector<std::vector<double>> edge( 3, std::vector<double>( offsets.back(), 0.0 ) );
		edge[ 0 ][ offsets[ density ] ] = 1.0;
		edge[ 1 ][ offsets[ density ] + 1 ] = 1.0;
		edge[ 2 ][ offsets[ ggPrime ] ] = 1.0;

		std::vector<mfem::Vector> base;
		c.solver->applyTableDerivative( c.solver->state(), tables, edge, base );
		double const span = c.solver->psiAxis() - c.solver->psiBoundary();
		int const potentialStart = c.solver->fluxSpace().GetVSize();
		int const potentialSize = c.solver->potentialSpace().GetVSize();

		std::printf( "    %8s %9s %14s %14s %14s\n", "eps", "crossing", "n edge value", "n edge slope",
		             "gg' edge value" );
		for ( double eps : { 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8 } )
		{
			mfem::Vector lowered( c.solver->state() );
			for ( int i = 0; i < potentialSize; ++i )
				lowered( potentialStart + i ) -= eps*span;
			std::vector<mfem::Vector> moved;
			c.solver->applyTableDerivative( lowered, tables, edge, moved );
			double change[ 3 ];
			for ( int k = 0; k < 3; ++k )
			{
				mfem::Vector d( moved[ k ] );
				d -= base[ k ];
				change[ k ] = d.Norml2()/base[ k ].Norml2();
			}
			std::printf( "    %8.0e %9d %14.6e %14.6e %14.6e\n", eps,
			             crossings( c, eps ), change[ 0 ], change[ 1 ], change[ 2 ] );
		}
		std::fflush( stdout );
	}
}

/*
 * THE CONTROL'S OWN STEP SWEEP, which says the analytic column is the
 * derivative and not merely close to one. Plain central differences at
 * h = 1e-2 ... 1e-6 of an entry: at two species F is LINEAR in a density
 * table, so the difference is exact at every step and the error is round-off
 * growing as eps/h; in a temperature it is not, and the error must fall as
 * h^2 until round-off meets it -- the V a smooth function gives. A column off
 * by a factor would show as a plateau instead. MEASUREMENTS.md
 * M-TABLEDERIV-1.
 */
BOOST_AUTO_TEST_CASE( theDifferenceConvergesToTheColumnAtTheOrderItShould )
{
	Case c = borderedRotating( 2 );
	requireConverged( c );
	std::vector<meq::SplineProfile const *> const tables = tablesOf( c );
	std::vector<std::size_t> const offsets = meq::GradShafranovSolver::tableEntryOffsets( tables );

	std::printf( "\n  CENTRAL DIFFERENCES AGAINST THE COLUMN, BY STEP\n" );
	std::printf( "    %-24s %10s %10s %10s %10s %10s\n", "entry", "1e-2", "1e-3", "1e-4", "1e-5", "1e-6" );
	struct Probe
	{
		char const *name;
		std::size_t table, entry;
		bool linear;
	};
	for ( Probe const &probe : { Probe{ "ion density, knot 2", 2, 4, true },
	                             Probe{ "ion density slope, knot 2", 2, 5, true },
	                             Probe{ "ion temperature, knot 2", 0, 4, false },
	                             Probe{ "ion temperature, knot 5", 0, 10, false } } )
	{
		std::vector<double> unit( offsets.back(), 0.0 );
		unit[ offsets[ probe.table ] + probe.entry ] = 1.0;
		std::vector<mfem::Vector> analytic;
		c.solver->applyTableDerivative( c.solver->state(), tables, { unit }, analytic );
		meq::SplineProfile const &table = c.profiles[ probe.table ]->table();
		std::vector<double> const entries = table.entries();

		std::vector<double> errors;
		for ( double h : { 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6 } )
		{
			auto moved = [ & ]( double by )
			{
				std::vector<double> shifted = entries;
				shifted[ probe.entry ] += by;
				return residualWith( c, probe.table, table.withEntries( shifted ) );
			};
			mfem::Vector d = moved( h );
			d -= moved( -h );
			d /= 2.0*h;
			d -= analytic.front();
			errors.push_back( d.Norml2()/analytic.front().Norml2() );
		}
		std::printf( "    %-24s %10.2e %10.2e %10.2e %10.2e %10.2e\n", probe.name, errors[ 0 ], errors[ 1 ],
		             errors[ 2 ], errors[ 3 ], errors[ 4 ] );
		if ( probe.linear )
			BOOST_TEST( errors[ 0 ] < 1.0e-12, probe.name << ": F is linear in this entry, so a difference "
			            "at 1e-2 is exact, and it misses the column by " << errors[ 0 ] );
		else
		{
			double const ratio = errors[ 0 ]/errors[ 1 ];
			BOOST_TEST( ( ratio > 50.0 && ratio < 200.0 ), probe.name << ": the difference's error fell by "
			            << ratio << " over a decade of step; a column that is the derivative gives 100" );
		}
	}
	std::fflush( stdout );
}

/*
 * THE q-DRIVEN SOLVE'S g g' -- meq::ToroidalFieldSpline::ggPrime(), the
 * EndPieceSplineProfile the loop installs (NormalisedMHDSource::setGGPrime())
 * -- whose knots are the family's labels, inside ( 0, 1 ) in Psi_N, so the
 * plasma between the outermost knot and the edge and between the innermost
 * knot and the axis is read through its END PIECES, and past the axis
 * ( Psi > 1, a located axis's overshoot ) through the right end piece's
 * tangent line. Its columns and their transpose are held to the residual as
 * the other cases' are, with the moved table an end-piece profile like the
 * one evaluated (SplineProfile::withEntries() keeps the kind); the quadrature
 * points in each branch are counted, and both end pieces must be read, or the
 * case would not test them.
 */
BOOST_AUTO_TEST_CASE( theQDrivenGGPrimesColumnsHoldThroughItsEndPieces )
{
	Case c;
	c.name = "bordered, MHD, the q-driven g g' (end pieces)";
	meq::ToroidalFieldSpline spline( { 0.2, 0.35, 0.5, 0.65, 0.8 } );
	std::vector<double> values;
	for ( double label : spline.labels() )
	{
		// g^2 in the source's Psi = 1 - Psi_N: g g' = 0.2 + 0.1 Psi + 0.15 Psi^2.
		double const psi = 1.0 - label;
		values.push_back( 1.0 + 0.4*psi + 0.1*psi*psi + 0.1*psi*psi*psi );
	}
	spline.setValues( values );
	auto const ggPrime = std::dynamic_pointer_cast<meq::EndPieceSplineProfile const>( spline.ggPrime() );
	BOOST_REQUIRE_MESSAGE( ggPrime, "ToroidalFieldSpline::ggPrime() is no longer an EndPieceSplineProfile" );
	BOOST_TEST( ggPrime->rightLimit() == 1.0 );

	c.profiles.push_back( swappable( polynomialTable( meq::ProfileAbscissa::Psi, 0.0, 1.0, 6, 0.3, 0.3, 0.1 ) ) );
	c.profiles.push_back( std::make_shared<SwappableProfile>( ggPrime ) );
	auto source = std::make_shared<meq::NormalisedMHDSource>( c.profiles[ 0 ], c.profiles[ 1 ], 0.3, 1.0 );
	c.source = source;
	solve( c, source.get(), 0.3, 8, 2 );
	requireConverged( c );

	// Where the source's quadrature points read g g'.
	double const first = ggPrime->knots().front().psi;
	double const last = ggPrime->knots().back().psi;
	int below = 0, inside = 0, above = 0, beyond = 0;
	{
		mfem::GridFunction const &psi = c.solver->potential();
		mfem::FiniteElementSpace const &space = *psi.FESpace();
		mfem::Mesh &mesh = *space.GetMesh();
		double const axis = c.solver->psiAxis();
		double const boundary = c.solver->psiBoundary();
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IntegrationRule const &ir = mfem::IntRules.Get( el.GetGeomType(),
				meq::sourceRuleOrder( el.GetGeomType(),
				                      2*el.GetOrder() + tr.OrderW() + c.solver->sourceQuadratureOrder() ) );
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				double const x = ( psi.GetValue( e, ir.IntPoint( i ) ) - boundary )/( axis - boundary );
				( x < first ? below : x > 1.0 ? beyond : x > last ? above : inside ) += 1;
			}
		}
	}
	std::printf( "  g g' knots in Psi [ %.3f, %.3f ], right limit 1: quadrature points below %d, "
	             "inside %d, between the last knot and the limit %d, past it %d\n",
	             first, last, below, inside, above, beyond );
	BOOST_TEST_REQUIRE( below > 0, "no quadrature point reads the left end piece" );
	BOOST_TEST_REQUIRE( above > 0, "no quadrature point reads the right end piece" );

	checkColumns( c );
	checkTranspose( c, 41u );
}
