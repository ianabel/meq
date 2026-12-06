// Unit tests for meq::FaceQuadratureTable and meq::TabulatedHDGDiffusionIntegrator:
// the HDG face term read from the table is mfem::HDGDiffusionIntegrator's TO
// THE BIT, on every face side of a straight and a curved mesh, at k = 1 to 4,
// under no stabilisation hook and under a constant, a position-dependent and a
// state-dependent one; the table shares its shape tables between sides; and a
// call the table cannot serve -- another mesh, the same mesh refined, a
// caller-set rule -- is MFEM's own.
//
// Bit-identity and not a tolerance, because that is the claim the class makes:
// the solver's answers do not move by one ulp when the table is installed
// (→ MEASUREMENTS.md M-627). A comparison at 1e-15 would pass a reassociated
// sum and say nothing about that claim.

#define BOOST_TEST_MODULE FaceQuadratureTable
#include <boost/test/unit_test.hpp>

#include "meq/FaceQuadratureTable.hpp"

#include "mfem.hpp"

#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

namespace
{
	using FaceType = mfem::NonlinearFormIntegrator::HDGFaceType;

	double radiusOf( mfem::Vector const &x )
	{
		return x( 0 );
	}

	/// tau = 2.5, a constant hook.
	class ConstantHook : public mfem::HDGStabilization
	{
		public:
			mfem::real_t Eval( mfem::real_t, mfem::real_t, mfem::real_t, mfem::real_t, // NOLINT(readability-identifier-naming)
			                   mfem::ElementTransformation & ) const override
			{
				return 2.5;
			}
	};

	/// tau = 3/R at the transformation's point: position-dependent, state
	/// independent, as meq::DiffusionScaledStabilization reads its point.
	class PositionHook : public mfem::HDGStabilization
	{
		public:
			mfem::real_t Eval( mfem::real_t, mfem::real_t, mfem::real_t, mfem::real_t, // NOLINT(readability-identifier-naming)
			                   mfem::ElementTransformation &tr ) const override
			{
				mfem::real_t coordinates[ 3 ];
				mfem::Vector x( coordinates, tr.GetSpaceDim() );
				tr.Transform( tr.GetIntPoint(), x );
				return 3.0/x( 0 ) + 0.01*tr.ElementNo;
			}
	};

	/// tau = s_diff + R ( 1 + u^2 ) + 0.1 uhat: state dependent, with its
	/// derivatives, reading the position, the state and MFEM's s_diff.
	class StateHook : public mfem::HDGStabilization
	{
		public:
			bool IsConstant() const override // NOLINT(readability-identifier-naming)
			{
				return false;
			}

			mfem::real_t Eval( mfem::real_t sDiff, mfem::real_t, mfem::real_t u, mfem::real_t uhat, // NOLINT(readability-identifier-naming)
			                   mfem::ElementTransformation &tr ) const override
			{
				return sDiff + radius( tr )*( 1.0 + u*u ) + 0.1*uhat;
			}

			void EvalGrad( mfem::real_t, mfem::real_t, mfem::real_t u, mfem::real_t, // NOLINT(readability-identifier-naming)
			               mfem::ElementTransformation &tr, mfem::real_t &d1s, mfem::real_t &d2s ) const override
			{
				d1s = 2.0*radius( tr )*u;
				d2s = 0.1;
			}

		private:
			static double radius( mfem::ElementTransformation &tr )
			{
				mfem::real_t coordinates[ 3 ];
				mfem::Vector x( coordinates, tr.GetSpaceDim() );
				tr.Transform( tr.GetIntPoint(), x );
				return x( 0 );
			}
	};

	/// A 4 x 3 triangle mesh of [ 1, 2.2 ] x [ -0.6, 0.6 ] with its interior
	/// vertices moved off the lattice, so that no two elements share a Jacobian;
	/// curved to degree 2 with its nodes bent where @a curved.
	std::unique_ptr< mfem::Mesh > makeMesh( bool curved )
	{
		auto mesh = std::make_unique< mfem::Mesh >(
			mfem::Mesh::MakeCartesian2D( 4, 3, mfem::Element::TRIANGLE, true, 1.2, 1.2 ) );
		for ( int v = 0; v < mesh->GetNV(); ++v )
		{
			mfem::real_t *x = mesh->GetVertex( v );
			bool const interior = x[ 0 ] > 1e-12 && x[ 0 ] < 1.2 - 1e-12 && x[ 1 ] > 1e-12 && x[ 1 ] < 1.2 - 1e-12;
			double const dx = interior ? 0.04*std::sin( 7.0*v ) : 0.0;
			double const dy = interior ? 0.04*std::cos( 5.0*v ) : 0.0;
			x[ 0 ] = 1.0 + x[ 0 ] + dx;
			x[ 1 ] = -0.6 + x[ 1 ] + dy;
		}
		if ( curved )
		{
			mesh->SetCurvature( 2 );
			mfem::GridFunction &nodes = *mesh->GetNodes();
			int const n = nodes.Size()/2;
			for ( int i = 0; i < n; ++i )
			{
				double const r = nodes( i ), z = nodes( n + i );
				nodes( i ) = r + 0.03*std::sin( 3.0*z );
				nodes( n + i ) = z + 0.02*std::sin( 2.0*r );
			}
		}
		return mesh;
	}

	struct Spaces
	{
		mfem::L2_FECollection potentialCollection;
		mfem::DG_Interface_FECollection traceCollection;
		mfem::FiniteElementSpace potential;
		mfem::FiniteElementSpace trace;

		Spaces( mfem::Mesh &mesh, int k )
			: potentialCollection( k, 2, mfem::BasisType::GaussLobatto ), traceCollection( k, 2 ),
			  potential( &mesh, &potentialCollection ), trace( &mesh, &traceCollection )
		{
		}
	};

	/// A deterministic vector of @a n entries, not a pattern either integrator
	/// could line up with.
	mfem::Vector values( int n, double seed )
	{
		mfem::Vector out( n );
		for ( int i = 0; i < n; ++i )
			out( i ) = std::sin( seed + 1.7*i ) + 0.3*std::cos( 3.1*seed*i );
		return out;
	}

	bool identical( mfem::Vector const &a, mfem::Vector const &b )
	{
		return a.Size() == b.Size()
		       && std::memcmp( a.GetData(), b.GetData(), sizeof( mfem::real_t )*static_cast< std::size_t >( a.Size() ) ) == 0;
	}

	bool identical( mfem::DenseMatrix const &a, mfem::DenseMatrix const &b )
	{
		return a.Height() == b.Height() && a.Width() == b.Width()
		       && std::memcmp( a.Data(), b.Data(),
		                       sizeof( mfem::real_t )*static_cast< std::size_t >( a.Height()*a.Width() ) ) == 0;
	}

	struct Pair
	{
		mfem::HDGDiffusionIntegrator stock;
		meq::TabulatedHDGDiffusionIntegrator tabulated;

		Pair( mfem::Coefficient &radius, mfem::HDGStabilization const *hook,
		      std::shared_ptr< meq::FaceQuadratureTable const > table )
			: stock( radius, 0.7 ), tabulated( radius, 0.7 )
		{
			if ( hook )
			{
				stock.SetStabilization( *hook );
				tabulated.SetStabilization( *hook );
			}
			tabulated.setFaceTable( std::move( table ) );
		}
	};

	/// The face transformations a caller hands the integrators for face @a f:
	/// MFEM's interior route (every mask), and for a boundary face also the
	/// residual's mask-21 route and GetBdrFaceTransformations().
	struct FaceRoutes
	{
		mfem::FaceElementTransformations face, masked, boundary;
		mfem::IsoparametricTransformation e1, e2, m1, m2, b1, b2;
	};

	/// Compares one face side of @a f under @a pair on @a tr; counts into
	/// @a compared and @a served.
	void compareSide( Pair &pair, Spaces &spaces, mfem::FaceElementTransformations &tr, int f, int side,
	                  bool constantHook, int &compared, int &served, std::string const &what )
	{
		int const element = side != 0 ? tr.Elem2No : tr.Elem1No;
		mfem::FiniteElement const &el = *spaces.potential.GetFE( element );
		mfem::FiniteElement const &traceEl = *spaces.trace.GetFaceElement( f );
		mfem::Vector const elfun = values( el.GetDof(), 0.3 + f + 0.5*side );
		mfem::Vector const trfun = values( traceEl.GetDof(), 1.1 + 2.0*f );
		served += pair.tabulated.serves( side, traceEl, el, tr ) ? 1 : 0;

		int const types[] = { FaceType::ELEM | FaceType::TRACE, FaceType::CONSTR | FaceType::FACE,
		                      FaceType::ELEM | FaceType::TRACE | FaceType::CONSTR | FaceType::FACE,
		                      FaceType::ELEM, FaceType::FACE };
		for ( int type : types )
		{
			mfem::Vector a, b;
			pair.stock.AssembleHDGFaceVector( type | side, traceEl, el, tr, trfun, elfun, a );
			pair.tabulated.AssembleHDGFaceVector( type | side, traceEl, el, tr, trfun, elfun, b );
			BOOST_TEST( identical( a, b ), what << ": vector, face " << f << " side " << side << " type " << type );
			mfem::DenseMatrix ga, gb;
			pair.stock.AssembleHDGFaceGrad( type | side, traceEl, el, tr, trfun, elfun, ga );
			pair.tabulated.AssembleHDGFaceGrad( type | side, traceEl, el, tr, trfun, elfun, gb );
			BOOST_TEST( identical( ga, gb ), what << ": gradient, face " << f << " side " << side << " type " << type );
		}
		if ( constantHook )
		{
			mfem::DenseMatrix ma, mb;
			pair.stock.AssembleHDGFaceMatrix( side, traceEl, el, tr, ma );
			pair.tabulated.AssembleHDGFaceMatrix( side, traceEl, el, tr, mb );
			BOOST_TEST( identical( ma, mb ), what << ": matrix, face " << f << " side " << side );
		}
		++compared;
	}

	/// Every face side of the mesh under @a pair: interior faces' two sides,
	/// boundary faces' one through each of the three routes callers take.
	void compareMesh( Pair &pair, Spaces &spaces, bool constantHook, int &compared, int &served,
	                  std::string const &what )
	{
		mfem::Mesh &mesh = *spaces.potential.GetMesh();
		FaceRoutes routes;
		std::vector< int > boundaryOf( static_cast< std::size_t >( mesh.GetNumFaces() ), -1 );
		for ( int be = 0; be < mesh.GetNBE(); ++be )
			boundaryOf[ static_cast< std::size_t >( mesh.GetBdrElementFaceIndex( be ) ) ] = be;
		for ( int f = 0; f < mesh.GetNumFaces(); ++f )
		{
			mesh.GetFaceElementTransformations( f, routes.face, routes.e1, routes.e2 );
			if ( routes.face.Elem2No >= 0 )
			{
				compareSide( pair, spaces, routes.face, f, 0, constantHook, compared, served, what );
				mesh.GetFaceElementTransformations( f, routes.face, routes.e1, routes.e2 );
				compareSide( pair, spaces, routes.face, f, 1, constantHook, compared, served, what );
				continue;
			}
			compareSide( pair, spaces, routes.face, f, 0, constantHook, compared, served, what + " (boundary)" );
			mesh.GetFaceElementTransformations( f, routes.masked, routes.m1, routes.m2, 21 );
			compareSide( pair, spaces, routes.masked, f, 0, constantHook, compared, served, what + " (mask 21)" );
			int const be = boundaryOf[ static_cast< std::size_t >( f ) ];
			BOOST_TEST_REQUIRE( be >= 0 );
			mesh.GetBdrFaceTransformations( be, routes.boundary, routes.b1, routes.b2 );
			compareSide( pair, spaces, routes.boundary, f, 0, constantHook, compared, served,
			             what + " (boundary element)" );
		}
	}

	void compareEverything( bool curved )
	{
		ConstantHook constant;
		PositionHook position;
		StateHook state;
		struct Hook
		{
			mfem::HDGStabilization const *hook;
			bool constant;
			char const *name;
		};
		Hook const hooks[] = { { nullptr, true, "no hook" }, { &constant, true, "constant hook" },
		                       { &position, true, "position hook" }, { &state, false, "state hook" } };
		for ( int k = 1; k <= 4; ++k )
		{
			auto mesh = makeMesh( curved );
			Spaces spaces( *mesh, k );
			mfem::FunctionCoefficient radius( radiusOf );
			auto table = std::make_shared< meq::FaceQuadratureTable >();
			table->build( spaces.potential, spaces.trace, &radius );
			for ( Hook const &hook : hooks )
			{
				Pair pair( radius, hook.hook, table );
				int compared = 0, served = 0;
				std::string const what = std::string( curved ? "curved" : "straight" ) + " k = " + std::to_string( k )
				                         + ", " + hook.name;
				compareMesh( pair, spaces, hook.constant, compared, served, what );
				BOOST_TEST( compared > 0 );
				BOOST_TEST( served == compared, what << ": " << served << " of " << compared << " served" );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theTabulatedFaceTermIsMfemsToTheBitOnAStraightMesh )
{
	compareEverything( false );
}

BOOST_AUTO_TEST_CASE( theTabulatedFaceTermIsMfemsToTheBitOnACurvedMesh )
{
	compareEverything( true );
}

BOOST_AUTO_TEST_CASE( theElementShapeTablesAreSharedBetweenSides )
{
	// Each side's reference points depend on its local face and orientation
	// alone, so a straight or curved triangle mesh of one degree needs a
	// handful of element tables however many faces it has, and one trace
	// table; the weights are per side and point.
	for ( bool curved : { false, true } )
	{
		auto mesh = makeMesh( curved );
		Spaces spaces( *mesh, 3 );
		mfem::FunctionCoefficient radius( radiusOf );
		meq::FaceQuadratureTable table;
		table.build( spaces.potential, spaces.trace, &radius );
		std::size_t sidePoints = 0;
		for ( int f = 0; f < mesh->GetNumFaces(); ++f )
		{
			int e1 = -1, e2 = -1;
			mesh->GetFaceElements( f, &e1, &e2 );
			int const order = 2*3;
			std::size_t const points = static_cast< std::size_t >(
				mfem::IntRules.Get( mesh->GetFaceGeometry( f ), order ).GetNPoints() );
			sidePoints += points*( e2 >= 0 ? 2u : 1u );
		}
		BOOST_TEST( table.pointCount() == sidePoints );
		BOOST_TEST( table.elementShapeTableCount() >= 1u );
		BOOST_TEST( table.elementShapeTableCount() <= 6u );
		BOOST_TEST( table.traceShapeTableCount() == 1u );
		BOOST_TEST( table.bytes() >= sidePoints*2*sizeof( double ) );
	}
}

BOOST_AUTO_TEST_CASE( aCallTheTableCannotServeIsMfems )
{
	auto mesh = makeMesh( false );
	Spaces spaces( *mesh, 2 );
	mfem::FunctionCoefficient radius( radiusOf );
	StateHook state;
	auto table = std::make_shared< meq::FaceQuadratureTable >();
	table->build( spaces.potential, spaces.trace, &radius );

	// ANOTHER MESH, of the same shape: the table is keyed by the mesh it was
	// built on.
	{
		auto other = makeMesh( false );
		Spaces otherSpaces( *other, 2 );
		Pair pair( radius, &state, table );
		int compared = 0, served = 0;
		compareMesh( pair, otherSpaces, false, compared, served, "another mesh" );
		BOOST_TEST( compared > 0 );
		BOOST_TEST( served == 0 );
	}

	// ANOTHER COEFFICIENT: the weights carry the one the table was built with.
	{
		mfem::ConstantCoefficient one( 1.0 );
		Pair pair( one, &state, table );
		int compared = 0, served = 0;
		compareMesh( pair, spaces, false, compared, served, "another coefficient" );
		BOOST_TEST( served == 0 );
	}

	// A CALLER-SET RULE, which the table's one-sided rule is not.
	{
		Pair pair( radius, &state, table );
		pair.stock.SetIntRule( &mfem::IntRules.Get( mfem::Geometry::SEGMENT, 7 ) );
		pair.tabulated.SetIntRule( &mfem::IntRules.Get( mfem::Geometry::SEGMENT, 7 ) );
		int compared = 0, served = 0;
		compareMesh( pair, spaces, false, compared, served, "a caller-set rule" );
		BOOST_TEST( served == 0 );
	}

	// THE SAME MESH REFINED, which moves its sequence: the table is stale.
	{
		mesh->UniformRefinement();
		Spaces refined( *mesh, 2 );
		Pair pair( radius, &state, table );
		int compared = 0, served = 0;
		compareMesh( pair, refined, false, compared, served, "the mesh refined" );
		BOOST_TEST( compared > 0 );
		BOOST_TEST( served == 0 );
	}
}
