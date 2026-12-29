// Unit tests for the element integrator of an equilibrium posed by one
// pressure function: meq::PressureIntegrator, ANISOTROPY-PLAN.md AN-7c.
//
// On single elements, straight and curved, with the conductors' field and
// without, at k = 1 to 4:
//
//   * the four blocks of the gradient are the residual's derivatives, by
//     difference, and the two label columns are too;
//   * the cross blocks are transposes up to their sign and the diagonal ones
//     are symmetric, which rests on no difference at all;
//   * with nothing anisotropic the two rows are mfem::VectorMassIntegrator's
//     on R and meq::SourceIntegrator's on the MHD source of the same pressure;
//   * a source that rides outside the plasma is in the potential row, and the
//     element's current is the plasma's alone;
//   * off the plasma's component there is the isotropic mass and no source;
//   * Picard's gradient is the mass at the state's Delta and nothing else;
//   * the law MFEM's reconstruction freezes is the flux row's;
//   * on the exact cut rule, on elements either label of a box cuts, both rows
//     move with the edge: every block and both label columns are the
//     residual's derivatives, and are not with a label's edge part left out.

#define BOOST_TEST_MODULE PressureIntegratorTests
#include <boost/test/unit_test.hpp>

#include "analytic/ManufacturedPressure.hpp"
#include "analytic/TwoLabelPressure.hpp"
#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/PressureIntegrator.hpp"
#include "meq/PressureSource.hpp"

#include "mfem.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <stdexcept>
#include <vector>

namespace
{
	using meq::PressureIntegrator;
	using meq::PressureLaw;
	using meq::PressureSource;
	using meq::tests::ManufacturedPressure;
	using meq::tests::TwoLabelPressure;

	/// Two triangles on [ 0.7, 1.1 ] x [ -0.2, 0.2 ], their edges bent where
	/// @a curved.
	mfem::Mesh patch( bool curved )
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D( 1, 1, mfem::Element::TRIANGLE, true, 0.4, 0.4 );
		if ( curved )
			mesh.SetCurvature( 2 );
		mesh.Transform( [ curved ]( mfem::Vector const &from, mfem::Vector &to )
		{
			to.SetSize( 2 );
			double const bend = curved ? 0.3*from( 0 )*( 0.4 - from( 0 ) ) : 0.0;
			to( 0 ) = 0.7 + from( 0 );
			to( 1 ) = from( 1 ) - 0.2 + bend;
		} );
		return mesh;
	}

	/// One solve's spaces and integrators over patch(), and a state on it.
	struct Bench
	{
		Bench( int order, bool curved, std::shared_ptr<meq::NormalisedSource> wholeIn, bool split )
			: mesh( patch( curved ) ), whole( std::move( wholeIn ) ),
			  fluxColl( order, 2, mfem::BasisType::GaussLobatto ), potentialColl( order, 2, mfem::BasisType::GaussLobatto ),
			  fluxSpace( &mesh, &fluxColl, 2 ), potentialSpace( &mesh, &potentialColl ),
			  points( *whole ), conductors( 1.0 ), subtracted( split )
		{
			if ( split )
			{
				conductors.add( meq::CurrentFilament( 1.6, 0.3, 0.4 ) );
				conductors.add( meq::CurrentFilament( 1.5, -0.5, -0.3 ) );
				points.setConductorField( &conductors );
				points.buildConductorCache( potentialSpace );
			}
			points.buildQuadratureTable( potentialSpace );
			law = std::make_unique<PressureLaw>( points, *whole, split ? &conductors : nullptr );
			integrator = std::make_unique<PressureIntegrator>( *law, points, *whole, split ? &conductors : nullptr );
			integrator->buildConductorCache( fluxSpace );
		}

		/// The state: about the manufactured solution at @a strength, moved by
		/// a tenth in psi and a twentieth in q. The remainder's, beside
		/// conductors.
		void state( int element, mfem::Vector &u, mfem::Vector &p, double strength = 0.25 )
		{
			ManufacturedPressure const reference( strength );
			mfem::FiniteElement const &el = *potentialSpace.GetFE( element );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( element, &tr );
			int const dof = el.GetDof();
			u.SetSize( 2*dof );
			p.SetSize( dof );
			mfem::Vector x;
			for ( int i = 0; i < dof; ++i )
			{
				tr.Transform( el.GetNodes().IntPoint( i ), x );
				ManufacturedPressure::Solution const s = ManufacturedPressure::solution( x( 0 ), x( 1 ) );
				p( i ) = s.psi*( 1.0 + 0.1*std::sin( 1.3*i + element ) );
				double fluxR = 0.0, fluxZ = 0.0;
				reference.flux( x( 0 ), x( 1 ), fluxR, fluxZ );
				u( i ) = -fluxR*( 1.0 + 0.05*std::cos( 0.7*i ) );
				u( dof + i ) = -fluxZ + 0.05*std::sin( 2.1*i + 0.4 );
				if ( subtracted )
				{
					double conductorR = 0.0, conductorZ = 0.0;
					conductors.gradPsi( x( 0 ), x( 1 ), conductorR, conductorZ );
					u( i ) += conductorR/x( 0 );
					u( dof + i ) += conductorZ/x( 0 );
					p( i ) -= conductors.psi( x( 0 ), x( 1 ) );
				}
			}
		}

		mfem::Array<mfem::FiniteElement const *> elements( int element ) const
		{
			mfem::Array<mfem::FiniteElement const *> out( 2 );
			out[ 0 ] = fluxSpace.GetFE( element );
			out[ 1 ] = potentialSpace.GetFE( element );
			return out;
		}

		static mfem::Array<mfem::Vector const *> stateOf( mfem::Vector const &u, mfem::Vector const &p )
		{
			mfem::Array<mfem::Vector const *> out( 2 );
			out[ 0 ] = &u;
			out[ 1 ] = &p;
			return out;
		}

		std::array<mfem::Vector, 2> residual( int element, mfem::Vector const &u, mfem::Vector const &p )
		{
			std::array<mfem::Vector, 2> out;
			mfem::Array<mfem::Vector *> rows( 2 );
			rows[ 0 ] = &out[ 0 ];
			rows[ 1 ] = &out[ 1 ];
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( element, &tr );
			integrator->AssembleElementVector( elements( element ), tr, stateOf( u, p ), rows );
			return out;
		}

		std::array<mfem::DenseMatrix, 4> gradient( int element, mfem::Vector const &u, mfem::Vector const &p )
		{
			std::array<mfem::DenseMatrix, 4> out;
			mfem::Array2D<mfem::DenseMatrix *> blocks( 2, 2 );
			for ( int i = 0; i < 2; ++i )
				for ( int j = 0; j < 2; ++j )
					blocks( i, j ) = &out[ static_cast<std::size_t>( 2*i + j ) ];
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( element, &tr );
			integrator->AssembleElementGrad( elements( element ), tr, stateOf( u, p ), blocks );
			return out;
		}

		mfem::Mesh mesh;
		std::shared_ptr<meq::NormalisedSource> whole;
		mfem::L2_FECollection fluxColl, potentialColl;
		mfem::FiniteElementSpace fluxSpace, potentialSpace;
		meq::SourceIntegrator points;
		meq::ConductorField conductors;
		bool subtracted;
		std::unique_ptr<PressureLaw> law;
		std::unique_ptr<PressureIntegrator> integrator;
	};

	double difference( mfem::DenseMatrix const &a, mfem::DenseMatrix const &b, double sign, bool transposed )
	{
		double worst = 0.0;
		for ( int i = 0; i < a.Height(); ++i )
			for ( int j = 0; j < a.Width(); ++j )
				worst = std::max( worst, std::abs( a( i, j ) - sign*( transposed ? b( j, i ) : b( i, j ) ) ) );
		return worst;
	}

	std::shared_ptr<PressureSource> manufactured( double strength )
	{
		return std::make_shared<PressureSource>( std::make_shared<ManufacturedPressure const>( strength ), 0.1, 1.0, 1.0 );
	}
}

BOOST_AUTO_TEST_CASE( theGradientIsTheResidualsDerivative )
{
	for ( int const order : { 1, 2, 3, 4 } )
		for ( bool const curved : { false, true } )
			for ( bool const split : { false, true } )
				for ( double const strength : { -0.25, 0.25 } )
				{
					auto const plasma = manufactured( strength );
					Bench bench( order, curved, plasma, split );
					for ( int element = 0; element < 2; ++element )
					{
						mfem::Vector u, p;
						bench.state( element, u, p, strength );
						std::vector<meq::PressureReading> readings;
						mfem::IsoparametricTransformation at;
						bench.mesh.GetElementTransformation( element, &at );
						bench.integrator->read( *bench.fluxSpace.GetFE( element ), *bench.potentialSpace.GetFE( element ), at, u, p, readings );
						BOOST_TEST_REQUIRE( readings.size() > 0u );
						for ( auto const &reading : readings )
							BOOST_TEST_REQUIRE( ( reading.law.found && reading.law.plasma ) );
						auto const blocks = bench.gradient( element, u, p );
						double worst = 0.0;
						double const step = 1.0e-4;
						auto const column = [ & ]( std::function<void( double )> const &move )
						{
							std::array<mfem::Vector, 2> out;
							out[ 0 ].SetSize( u.Size() );
							out[ 1 ].SetSize( p.Size() );
							out[ 0 ] = 0.0;
							out[ 1 ] = 0.0;
							for ( std::array<double, 2> const at : { std::array<double, 2>{ 1.0, 8.0 }, { -1.0, -8.0 }, { 2.0, -1.0 }, { -2.0, 1.0 } } )
							{
								move( at[ 0 ]*step );
								auto const rows = bench.residual( element, u, p );
								move( -at[ 0 ]*step );
								for ( std::size_t row = 0; row < 2; ++row )
									out[ row ].Add( at[ 1 ]/( 12.0*step ), rows[ row ] );
							}
							return out;
						};
						auto const compare = [ & ]( std::array<mfem::Vector, 2> const &measured, std::function<double( std::size_t, int )> const &claimed )
						{
							for ( std::size_t row = 0; row < 2; ++row )
								for ( int i = 0; i < measured[ row ].Size(); ++i )
									worst = std::max( worst, std::abs( measured[ row ]( i ) - claimed( row, i ) ) );
						};
						for ( int j = 0; j < u.Size(); ++j )
							compare( column( [ & ]( double x ) { u( j ) += x; } ), [ & ]( std::size_t row, int i ) { return blocks[ 2*row ]( i, j ); } );
						for ( int j = 0; j < p.Size(); ++j )
							compare( column( [ & ]( double x ) { p( j ) += x; } ), [ & ]( std::size_t row, int i ) { return blocks[ 2*row + 1 ]( i, j ); } );
						for ( bool const axis : { true, false } )
						{
							std::array<mfem::Vector, 2> claimed;
							mfem::IsoparametricTransformation tr;
							bench.mesh.GetElementTransformation( element, &tr );
							bench.integrator->assembleLabel( *bench.fluxSpace.GetFE( element ), *bench.potentialSpace.GetFE( element ), tr, u, p, axis,
							                                 claimed[ 0 ], claimed[ 1 ] );
							double inner = 0.1, outer = 1.0;
							compare( column( [ & ]( double x )
							{
								( axis ? inner : outer ) += x;
								plasma->setNormalisation( inner, outer );
							} ), [ & ]( std::size_t row, int i ) { return claimed[ row ]( i ); } );
							plasma->setNormalisation( 0.1, 1.0 );
						}
						BOOST_TEST( worst < 1.0e-10, "k = " << order << ( curved ? ", curved" : "" ) << ( split ? ", split" : "" ) << ", c " << strength
						            << ", element " << element << ": " << worst );

						double const scale = blocks[ 1 ].MaxMaxNorm();
						BOOST_TEST_REQUIRE( scale > 1.0e-4 );
						BOOST_TEST( difference( blocks[ 2 ], blocks[ 1 ], -1.0, true ) < 1.0e-14 );
						BOOST_TEST( difference( blocks[ 0 ], blocks[ 0 ], 1.0, true ) < 1.0e-15 );
						BOOST_TEST( difference( blocks[ 3 ], blocks[ 3 ], 1.0, true ) < 1.0e-15 );
					}
				}
}

namespace
{
	/// P = 3 ( 1 - psi_N )^2/10 at mu0 = 1.
	class IsotropicPressure : public meq::PressureFunction
	{
		public:
			meq::PressureValue at( double n, double, double, double ) const override
			{
				meq::PressureValue out;
				out.value = 0.3*( 1.0 - n )*( 1.0 - n );
				out.byPsi = -0.6*( 1.0 - n );
				out.psiPsi = 0.6;
				return out;
			}

			meq::FieldStrength fieldStrength( double n, double r, double z, double flux, double ) const override
			{
				meq::FieldStrength out;
				out.field = flux;
				out.byFlux = 1.0;
				out.stiffness = 1.0;
				out.found = true;
				out.pressure = at( n, r, z, flux );
				return out;
			}
	};

	class LinearProfile : public meq::Profile
	{
		public:
			double operator()( double psi ) const override { return 0.6*psi; }
			double prime( double ) const override { return 0.6; }
			double doublePrime( double ) const override { return 0.0; }
	};

	/// The rows and blocks of the isotropic pair: R's vector mass and
	/// meq::SourceIntegrator on @a source.
	void isotropic( Bench &bench, meq::Source const &source, int element, mfem::Vector const &u, mfem::Vector const &p,
	                std::array<mfem::Vector, 2> &rows, std::array<mfem::DenseMatrix, 2> &blocks )
	{
		mfem::IsoparametricTransformation tr;
		bench.mesh.GetElementTransformation( element, &tr );
		mfem::FunctionCoefficient radius( []( mfem::Vector const &x ) { return x( 0 ); } );
		mfem::VectorMassIntegrator mass( radius );
		mass.SetIntRule( &bench.points.pointRule( *bench.potentialSpace.GetFE( element ), tr ) );
		mass.AssembleElementMatrix( *bench.fluxSpace.GetFE( element ), tr, blocks[ 0 ] );
		rows[ 0 ].SetSize( u.Size() );
		blocks[ 0 ].Mult( u, rows[ 0 ] );
		meq::SourceIntegrator scalar( source );
		scalar.AssembleElementVector( *bench.potentialSpace.GetFE( element ), tr, p, rows[ 1 ] );
		scalar.AssembleElementGrad( *bench.potentialSpace.GetFE( element ), tr, p, blocks[ 1 ] );
	}

	void checkClose( mfem::Vector const &a, mfem::Vector const &b, char const *what )
	{
		mfem::Vector miss( a );
		miss -= b;
		BOOST_TEST( miss.Normlinf() < 1.0e-14, what << ": " << miss.Normlinf() );
	}
}

BOOST_AUTO_TEST_CASE( withNothingAnisotropicTheRowsAreTheIsotropicPairs )
{
	for ( bool const curved : { false, true } )
	{
		auto const plasma = std::make_shared<PressureSource>( std::make_shared<IsotropicPressure const>(), 0.1, 1.0, 1.0 );
		Bench bench( 3, curved, plasma, false );
		meq::NormalisedMHDSource mhd( std::make_shared<LinearProfile const>(), std::make_shared<meq::ConstantProfile const>( 0.0 ), 1.0, 1.0 );
		mhd.setNormalisation( 0.1, 1.0 );
		mfem::Vector u, p;
		bench.state( 1, u, p );
		std::array<mfem::Vector, 2> rows;
		std::array<mfem::DenseMatrix, 2> blocks;
		isotropic( bench, mhd, 1, u, p, rows, blocks );
		auto const mine = bench.residual( 1, u, p );
		checkClose( mine[ 0 ], rows[ 0 ], "flux row" );
		checkClose( mine[ 1 ], rows[ 1 ], "potential row" );
		auto const grad = bench.gradient( 1, u, p );
		BOOST_TEST( difference( grad[ 0 ], blocks[ 0 ], 1.0, false ) < 1.0e-14 );
		BOOST_TEST( difference( grad[ 3 ], blocks[ 1 ], 1.0, false ) < 1.0e-14 );
		BOOST_TEST( grad[ 1 ].MaxMaxNorm() == 0.0 );
		BOOST_TEST( grad[ 2 ].MaxMaxNorm() == 0.0 );
	}
}

BOOST_AUTO_TEST_CASE( aCoilIsInThePotentialRowAndNotInTheCurrent )
{
	auto const plasma = manufactured( 0.25 );
	auto coils = std::make_shared<meq::CoilSet>( 1.0 );
	coils->add( meq::Coil( 0.9, 0.0, 0.5, 0.5, 3.0 ) );
	Bench bare( 2, false, plasma, false );
	Bench wrapped( 2, false, std::make_shared<meq::CoilAugmentedNormalisedSource>( plasma, coils ), false );
	mfem::Vector u, p;
	bare.state( 0, u, p );
	auto const without = bare.residual( 0, u, p );
	auto const with = wrapped.residual( 0, u, p );
	checkClose( with[ 0 ], without[ 0 ], "flux row" );
	// The difference is the coil's own load: a source that is only the coil.
	mfem::Vector load( with[ 1 ] );
	load -= without[ 1 ];
	mfem::IsoparametricTransformation tr;
	bare.mesh.GetElementTransformation( 0, &tr );
	mfem::Vector expected( load.Size() ), shape( load.Size() ), x;
	expected = 0.0;
	mfem::IntegrationRule const &rule = bare.points.pointRule( *bare.potentialSpace.GetFE( 0 ), tr );
	for ( int i = 0; i < rule.GetNPoints(); ++i )
	{
		tr.SetIntPoint( &rule.IntPoint( i ) );
		tr.Transform( rule.IntPoint( i ), x );
		bare.potentialSpace.GetFE( 0 )->CalcShape( rule.IntPoint( i ), shape );
		expected.Add( -rule.IntPoint( i ).weight*tr.Weight()*wrapped.whole->fOutsidePlasma( x( 0 ), x( 1 ) )/x( 0 ), shape );
	}
	BOOST_TEST_REQUIRE( expected.Normlinf() > 1.0e-4 );
	checkClose( load, expected, "the coil's load" );

	mfem::FiniteElement const &fluxElement = *bare.fluxSpace.GetFE( 0 ), &potentialElement = *bare.potentialSpace.GetFE( 0 );
	double const current = bare.integrator->elementCurrent( fluxElement, potentialElement, tr, u, p, false );
	BOOST_TEST( std::abs( wrapped.integrator->elementCurrent( fluxElement, potentialElement, tr, u, p, false ) - current ) < 1.0e-15 );
	// int F/R is minus the potential row's sum, the shapes adding to one.
	BOOST_TEST( std::abs( current + without[ 1 ].Sum() ) < 1.0e-14 );
	BOOST_TEST( bare.integrator->elementCurrent( fluxElement, potentialElement, tr, u, p, true ) >= std::abs( current ) );
}

BOOST_AUTO_TEST_CASE( offTheComponentThereIsNoPlasma )
{
	auto const plasma = manufactured( 0.25 );
	Bench bench( 2, false, plasma, true );
	meq::PlasmaComponent component;
	component.setExcluded( { 1, 0 } );
	bench.points.setPlasmaComponent( &component );
	BOOST_TEST_REQUIRE( !bench.points.carriesPlasma( 0 ) );
	BOOST_TEST_REQUIRE( bench.points.carriesPlasma( 1 ) );
	mfem::Vector u, p;
	bench.state( 0, u, p );
	auto const rows = bench.residual( 0, u, p );
	std::array<mfem::Vector, 2> expected;
	std::array<mfem::DenseMatrix, 2> blocks;
	auto const zero = std::make_shared<meq::ConstantProfile const>( 0.0 );
	meq::MHDSource const none( zero, zero );
	isotropic( bench, none, 0, u, p, expected, blocks );
	checkClose( rows[ 0 ], expected[ 0 ], "flux row" );
	BOOST_TEST( rows[ 1 ].Normlinf() == 0.0 );
	auto const grad = bench.gradient( 0, u, p );
	BOOST_TEST( difference( grad[ 0 ], blocks[ 0 ], 1.0, false ) < 1.0e-14 );
	BOOST_TEST( grad[ 1 ].MaxMaxNorm() == 0.0 );
	BOOST_TEST( grad[ 2 ].MaxMaxNorm() == 0.0 );
	BOOST_TEST( grad[ 3 ].MaxMaxNorm() == 0.0 );
}

BOOST_AUTO_TEST_CASE( picardsGradientIsTheMassAtTheStatesDelta )
{
	Bench bench( 2, false, manufactured( 0.25 ), true );
	mfem::Vector u, p;
	bench.state( 0, u, p );
	meq::FieldLinearisation choice = meq::FieldLinearisation::Newton;
	bench.points.setFieldLinearisation( &choice );
	auto const newton = bench.gradient( 0, u, p );
	auto const before = bench.residual( 0, u, p );
	choice = meq::FieldLinearisation::Picard;
	auto const picard = bench.gradient( 0, u, p );
	auto const after = bench.residual( 0, u, p );
	for ( std::size_t row = 0; row < 2; ++row )
		for ( int i = 0; i < before[ row ].Size(); ++i )
			BOOST_TEST( before[ row ]( i ) == after[ row ]( i ) );
	BOOST_TEST( picard[ 1 ].MaxMaxNorm() == 0.0 );
	BOOST_TEST( picard[ 2 ].MaxMaxNorm() == 0.0 );
	BOOST_TEST( picard[ 3 ].MaxMaxNorm() == 0.0 );
	BOOST_TEST( difference( picard[ 0 ], newton[ 0 ], 1.0, false ) > 1.0e-4 );
	// Applied to the flux it is the flux row less the conductors' load.
	int const dof = p.Size();
	for ( int i = 0; i < dof; ++i )
		for ( int j = 0; j < dof; ++j )
		{
			BOOST_TEST( picard[ 0 ]( i, dof + j ) == 0.0 );
			BOOST_TEST( picard[ 0 ]( i, j ) == picard[ 0 ]( dof + i, dof + j ) );
		}

	// A policy's theta blends between the two.
	choice = meq::FieldLinearisation::Newton;
	meq::LinearisationChoice half;
	half.reaction = 0.5;
	bench.points.setLinearisationChoice( &half );
	auto const blended = bench.gradient( 0, u, p );
	for ( std::size_t b = 0; b < 4; ++b )
		for ( int i = 0; i < blended[ b ].Height(); ++i )
			for ( int j = 0; j < blended[ b ].Width(); ++j )
				BOOST_TEST( std::abs( blended[ b ]( i, j ) - 0.5*( newton[ b ]( i, j ) + picard[ b ]( i, j ) ) ) < 1.0e-15 );
}

BOOST_AUTO_TEST_CASE( theReconstructionsLawIsTheFluxRows )
{
	for ( bool const split : { false, true } )
	{
		Bench bench( 3, false, manufactured( 0.25 ), split );
		mfem::Vector u, p;
		bench.state( 1, u, p );
		mfem::Vector flux( bench.fluxSpace.GetVSize() );
		flux = 0.0;
		mfem::Array<int> vdofs;
		bench.fluxSpace.GetElementVDofs( 1, vdofs );
		flux.SetSubVector( vdofs, u );
		mfem::FiniteElement const &el = *bench.potentialSpace.GetFE( 1 );
		mfem::IsoparametricTransformation tr;
		bench.mesh.GetElementTransformation( 1, &tr );
		mfem::IntegrationRule const &rule = bench.points.pointRule( el, tr );

		mfem::DenseMatrix dual, byPsi, byFlux, at( 1, 2 );
		mfem::Vector value( 1 ), shape( el.GetDof() ), row( u.Size() );
		tr.SetIntPoint( &rule.IntPoint( 0 ) );
		value( 0 ) = 0.5;
		at = 0.0;
		BOOST_CHECK_THROW( bench.law->ComputeDualFlux( value, at, tr, dual ), std::logic_error );

		// The law's value at zero flux and its slope in the flux, applied to
		// the solved flux, are the row.
		bench.law->freezeAt( &bench.fluxSpace, flux.HostRead() );
		row = 0.0;
		int const dof = el.GetDof();
		for ( int i = 0; i < rule.GetNPoints(); ++i )
		{
			tr.SetIntPoint( &rule.IntPoint( i ) );
			el.CalcShape( rule.IntPoint( i ), shape );
			value( 0 ) = shape*p;
			bench.law->ComputeDualFlux( value, at, tr, dual );
			bench.law->ComputeDualFluxJacobian( value, at, tr, byPsi, byFlux );
			double const w = rule.IntPoint( i ).weight*tr.Weight();
			for ( int d = 0; d < 2; ++d )
			{
				double moment = dual( 0, d );
				for ( int c = 0; c < 2; ++c )
					for ( int j = 0; j < dof; ++j )
						moment += byFlux( d, c )*shape( j )*u( c*dof + j );
				for ( int j = 0; j < dof; ++j )
					row( d*dof + j ) += w*moment*shape( j );
			}
		}
		checkClose( row, bench.residual( 1, u, p )[ 0 ], "flux row" );
		bench.law->freezeAt( nullptr, nullptr );
		BOOST_CHECK_THROW( bench.law->ComputeDualFlux( value, at, tr, dual ), std::logic_error );
	}
}

namespace
{
	/// The box about TwoLabelPressure's annulus, 8 x 8 squares halved, the
	/// throat a mesh line beyond the annulus.
	double const throat = 0.375;

	mfem::Mesh annulusMesh( bool curved )
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D( 8, 8, mfem::Element::TRIANGLE, true, 1.0, 1.0 );
		if ( curved )
			mesh.SetCurvature( 2 );
		mesh.Transform( [ curved ]( mfem::Vector const &from, mfem::Vector &to )
		{
			to.SetSize( 2 );
			to( 0 ) = 0.5 + from( 0 ) + ( curved ? 0.015*std::sin( 9.0*from( 1 ) ) : 0.0 );
			to( 1 ) = from( 1 ) - 0.5;
		} );
		return mesh;
	}

	/// The spaces and the integrators on the cut rule, and the solution's
	/// state with every coefficient a little off it.
	struct CutBench
	{
		CutBench( int order, bool curved, TwoLabelPressure const &eqIn, bool split, meq::CutPlasmaEdge const &settingsIn )
			: eq( eqIn ), settings( settingsIn ), mesh( annulusMesh( curved ) ),
			  plasma( std::make_shared<TwoLabelPressure const>( eq ), eq.innerLabel(), eq.outerLabel(), eq.permeability() ),
			  collection( order, 2, mfem::BasisType::GaussLobatto ), fluxSpace( &mesh, &collection, 2 ),
			  potentialSpace( &mesh, &collection ), points( plasma ), conductors( 1.0 ), subtracted( split )
		{
			plasma.setPlasmaSupport( true );
			plasma.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, throat );
			settings.enabled = true;
			points.setCutPlasmaEdge( &settings );
			if ( split )
			{
				conductors.add( meq::CurrentFilament( 1.9, 0.6, 0.02 ) );
				points.setConductorField( &conductors );
				points.buildConductorCache( potentialSpace );
			}
			points.buildQuadratureTable( potentialSpace );
			points.buildCutTables( potentialSpace );
			law = std::make_unique<PressureLaw>( points, plasma, split ? &conductors : nullptr );
			integrator = std::make_unique<PressureIntegrator>( *law, points, plasma, split ? &conductors : nullptr );
			integrator->buildConductorCache( fluxSpace );
		}

		void state( int element, mfem::Vector &u, mfem::Vector &p )
		{
			mfem::FiniteElement const &el = *potentialSpace.GetFE( element );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( element, &tr );
			int const dof = el.GetDof();
			u.SetSize( 2*dof );
			p.SetSize( dof );
			mfem::Vector x;
			for ( int i = 0; i < dof; ++i )
			{
				tr.Transform( el.GetNodes().IntPoint( i ), x );
				double fluxR = 0.0, fluxZ = 0.0;
				eq.flux( x( 0 ), x( 1 ), fluxR, fluxZ );
				p( i ) = eq.psi( x( 0 ), x( 1 ) ) + 2.0e-4*std::sin( 1.3*i + element );
				u( i ) = -fluxR*( 1.0 + 0.05*std::cos( 0.7*i ) );
				u( dof + i ) = -fluxZ + 0.02*std::sin( 2.1*i + 0.4 );
				if ( subtracted )
				{
					double conductorR = 0.0, conductorZ = 0.0;
					conductors.gradPsi( x( 0 ), x( 1 ), conductorR, conductorZ );
					u( i ) += conductorR/x( 0 );
					u( dof + i ) += conductorZ/x( 0 );
					p( i ) -= conductors.psi( x( 0 ), x( 1 ) );
				}
			}
		}

		TwoLabelPressure eq;
		meq::CutPlasmaEdge settings;
		mfem::Mesh mesh;
		PressureSource plasma;
		mfem::L2_FECollection collection;
		mfem::FiniteElementSpace fluxSpace, potentialSpace;
		meq::SourceIntegrator points;
		meq::ConductorField conductors;
		bool subtracted;
		std::unique_ptr<PressureLaw> law;
		std::unique_ptr<PressureIntegrator> integrator;
	};

	/// The largest miss of the two rows' derivatives, in the fields' dofs and in
	/// the labels, from a fourth-order difference, over the first @a wanted of
	/// the elements the label @a label cuts, relative to the largest entry of
	/// each column's row.
	struct Miss
	{
		double fields = 0.0, labels = 0.0;
	};
	Miss worstMiss( CutBench &bench, int label, int wanted )
	{
		Miss worst;
		int elements = 0;
		for ( int e = 0; e < bench.mesh.GetNE() && elements < wanted; ++e )
		{
			mfem::FiniteElement const &el = *bench.potentialSpace.GetFE( e );
			mfem::Vector u, p;
			bench.state( e, u, p );
			meq::CutQuadrature<mfem::real_t> rule;
			if ( bench.points.cutElement( el, p, rule, e ) != meq::CutClass::Cut || rule.levelSet != label
			     || bench.points.labelCrossings( el, p, e ) != 2 )
				continue;
			// A cut that leaves either side a sliver changes shape under the
			// difference's own steps.
			double inside = 0.0, outside = 0.0;
			for ( auto const &q : rule.inside )
				inside += q.weight;
			for ( auto const &q : rule.outside )
				outside += q.weight;
			if ( std::min( inside, outside ) < 0.05 )
				continue;
			++elements;

			mfem::IsoparametricTransformation tr;
			bench.mesh.GetElementTransformation( e, &tr );
			mfem::Array<mfem::FiniteElement const *> pair( 2 );
			pair = &el;
			mfem::Array<mfem::Vector const *> at( 2 );
			at[ 0 ] = &u;
			at[ 1 ] = &p;
			auto const residual = [ & ]()
			{
				std::array<mfem::Vector, 2> out;
				mfem::Array<mfem::Vector *> rows( 2 );
				rows[ 0 ] = &out[ 0 ];
				rows[ 1 ] = &out[ 1 ];
				bench.integrator->AssembleElementVector( pair, tr, at, rows );
				return out;
			};
			std::array<mfem::DenseMatrix, 4> blocks;
			mfem::Array2D<mfem::DenseMatrix *> into( 2, 2 );
			for ( int i = 0; i < 2; ++i )
				for ( int j = 0; j < 2; ++j )
					into( i, j ) = &blocks[ static_cast<std::size_t>( 2*i + j ) ];
			bench.integrator->AssembleElementGrad( pair, tr, at, into );

			std::array<double, 2> const scale = { blocks[ 1 ].MaxMaxNorm(), blocks[ 3 ].MaxMaxNorm() };
			auto const compare = [ & ]( double &most, std::function<void( double )> const &move, double step,
			                            std::function<double( std::size_t, int )> const &claimed, std::array<double, 2> const &size )
			{
				std::array<mfem::Vector, 2> measured{ mfem::Vector( u.Size() ), mfem::Vector( p.Size() ) };
				measured[ 0 ] = 0.0;
				measured[ 1 ] = 0.0;
				for ( std::array<double, 2> const s : { std::array<double, 2>{ 1.0, 8.0 }, { -1.0, -8.0 }, { 2.0, -1.0 }, { -2.0, 1.0 } } )
				{
					move( s[ 0 ]*step );
					auto const rows = residual();
					move( -s[ 0 ]*step );
					for ( std::size_t row = 0; row < 2; ++row )
						measured[ row ].Add( s[ 1 ]/( 12.0*step ), rows[ row ] );
				}
				for ( std::size_t row = 0; row < 2; ++row )
					for ( int i = 0; i < measured[ row ].Size(); ++i )
						most = std::max( most, std::abs( measured[ row ]( i ) - claimed( row, i ) )/size[ row ] );
			};
			for ( int j = 0; j < p.Size(); ++j )
				compare( worst.fields, [ & ]( double x ) { p( j ) += x; }, 2.0e-6,
				         [ & ]( std::size_t row, int i ) { return blocks[ 2*row + 1 ]( i, j ); }, scale );
			for ( int j = 0; j < u.Size(); ++j )
				compare( worst.fields, [ & ]( double x ) { u( j ) += x; }, 1.0e-4,
				         [ & ]( std::size_t row, int i ) { return blocks[ 2*row ]( i, j ); },
				         { blocks[ 0 ].MaxMaxNorm(), blocks[ 2 ].MaxMaxNorm() } );
			for ( bool const axis : { true, false } )
			{
				std::array<mfem::Vector, 2> claimed;
				bench.integrator->assembleLabel( el, el, tr, u, p, axis, claimed[ 0 ], claimed[ 1 ] );
				double inner = bench.eq.innerLabel(), outer = bench.eq.outerLabel();
				compare( worst.labels, [ & ]( double x )
				{
					( axis ? inner : outer ) += x;
					bench.plasma.setNormalisation( inner, outer );
				}, 2.0e-6, [ & ]( std::size_t row, int i ) { return claimed[ row ]( i ); }, scale );
				bench.plasma.setNormalisation( bench.eq.innerLabel(), bench.eq.outerLabel() );
			}
		}
		BOOST_TEST( elements == wanted );
		return worst;
	}
}

/// Delta is 0.1 and 0.2 at the two labels, or -0.1 and -0.2, and F jumps at
/// both. The edge parts are the exactly integrated plasma's derivative, so
/// what they miss is the rule's own error and goes with it. Without the edge
/// part of the label that cuts the elements the columns miss by their own size.
BOOST_AUTO_TEST_CASE( bothRowsMoveWithTheEdgeOnTheCutRule )
{
	meq::CutPlasmaEdge tighter;
	tighter.interfaceOrder = 10;
	tighter.volumeDegree = 14;
	for ( double const sigma : { 1.0, -1.0 } )
	{
		double const sign = sigma;
		TwoLabelPressure const eq( { 1.0/( 1.0 - 0.1*sign ), 1.0/( 1.0 - 0.2*sign ) }, sigma );
		for ( int const order : { 1, 2, 3 } )
			for ( bool const curved : { false, true } )
			{
				bool const split = !curved;
				CutBench bench( order, curved, eq, split, {} );
				for ( int const label : { 0, 1 } )
				{
					Miss const found = worstMiss( bench, label, 3 );
					double const miss = std::max( found.fields, found.labels );
					std::printf( "  sigma %+.0f, Delta %+.1f to %+.1f, k = %d%s, label %d: %.2e\n", sigma, 0.1*sign, 0.2*sign, order,
					             curved ? ", curved" : ", split", label, miss );
					BOOST_TEST( miss < 5.0e-5, "sigma " << sigma << ", k = " << order << ", label " << label << ": " << miss );
				}
			}
		CutBench finer( 1, false, eq, false, tighter );
		for ( int const label : { 0, 1 } )
		{
			Miss const found = worstMiss( finer, label, 1 );
			double const miss = std::max( found.fields, found.labels );
			std::printf( "  sigma %+.0f, k = 1, label %d, on a finer rule: %.2e\n", sigma, label, miss );
			BOOST_TEST( miss < 1.0e-8, "sigma " << sigma << ", label " << label << ", on a finer rule: " << miss );
		}
		for ( int const label : { 0, 1 } )
		{
			meq::CutPlasmaEdge off;
			( label == 0 ? off.outerLabelEdgeWeight : off.innerLabelEdgeWeight ) = 0.0;
			CutBench bench( 2, false, eq, false, off );
			Miss const without = worstMiss( bench, label, 1 ), with = worstMiss( bench, 1 - label, 1 );
			BOOST_TEST( without.fields > 1.0e-2 );
			BOOST_TEST( without.labels > 1.0e-2 );
			BOOST_TEST( with.fields < 5.0e-5 );
			BOOST_TEST( with.labels < 5.0e-5 );
		}
	}
}

/// The rows on a cut element are the isotropic mass over all of it, and what
/// the plasma adds over the cut rule's inside alone: summed here on that rule
/// with the source's inside values. The readings are the plasma's at those
/// points and the vacuum's outside, and the current is the inside's.
BOOST_AUTO_TEST_CASE( aCutElementsPlasmaIsTheCutRulesInside )
{
	TwoLabelPressure const eq( { 1.0/0.9, 1.0/0.8 }, -1.0 );
	for ( int const order : { 1, 3 } )
	{
		CutBench bench( order, false, eq, false, {} );
		int elements = 0;
		for ( int e = 0; e < bench.mesh.GetNE(); ++e )
		{
			mfem::FiniteElement const &el = *bench.potentialSpace.GetFE( e );
			int const dof = el.GetDof();
			mfem::Vector u, p;
			bench.state( e, u, p );
			meq::CutQuadrature<mfem::real_t> rule;
			if ( bench.points.cutElement( el, p, rule, e ) != meq::CutClass::Cut )
				continue;
			++elements;
			mfem::IsoparametricTransformation tr;
			bench.mesh.GetElementTransformation( e, &tr );
			mfem::FunctionCoefficient radius( []( mfem::Vector const &x ) { return x( 0 ); } );
			mfem::VectorMassIntegrator mass( radius );
			mass.SetIntRule( &mfem::IntRules.Get( el.GetGeomType(), 2*order + 2 ) );
			mfem::DenseMatrix matrix;
			mass.AssembleElementMatrix( el, tr, matrix );
			mfem::Vector fluxRow( 2*dof ), potentialRow( dof ), shape( dof ), x;
			matrix.Mult( u, fluxRow );
			potentialRow = 0.0;
			double current = 0.0;
			for ( auto const &q : rule.inside )
			{
				mfem::IntegrationPoint ip;
				ip.Set2( q.x, q.y );
				tr.SetIntPoint( &ip );
				tr.Transform( ip, x );
				el.CalcShape( ip, shape );
				double const u0 = shape*mfem::Vector( u.GetData(), dof ), u1 = shape*mfem::Vector( u.GetData() + dof, dof );
				meq::PressurePoint const law = bench.plasma.evaluateInside( x( 0 ), x( 1 ), shape*p, std::hypot( u0, u1 ) );
				double const weight = q.weight*tr.Weight();
				for ( int i = 0; i < dof; ++i )
				{
					fluxRow( i ) += weight*x( 0 )*( law.weight - 1.0 )*u0*shape( i );
					fluxRow( dof + i ) += weight*x( 0 )*( law.weight - 1.0 )*u1*shape( i );
				}
				potentialRow.Add( -weight*law.source/x( 0 ), shape );
				current += weight*law.source/x( 0 );
			}
			mfem::Array<mfem::FiniteElement const *> pair( 2 );
			pair = &el;
			mfem::Array<mfem::Vector const *> at( 2 );
			at[ 0 ] = &u;
			at[ 1 ] = &p;
			mfem::Vector first, second;
			mfem::Array<mfem::Vector *> rows( 2 );
			rows[ 0 ] = &first;
			rows[ 1 ] = &second;
			bench.integrator->AssembleElementVector( pair, tr, at, rows );
			first -= fluxRow;
			second -= potentialRow;
			BOOST_TEST( first.Normlinf() < 1.0e-9*fluxRow.Normlinf(), "k = " << order << ", element " << e << ": " << first.Normlinf()/fluxRow.Normlinf() );
			BOOST_TEST( second.Normlinf() < 1.0e-12*potentialRow.Normlinf(), "k = " << order << ", element " << e << ": " << second.Normlinf()/potentialRow.Normlinf() );
			BOOST_TEST( std::abs( bench.integrator->elementCurrent( el, el, tr, u, p, false ) - current ) < 1.0e-13 );
			std::vector<meq::PressureReading> readings;
			bench.integrator->read( el, el, tr, u, p, readings );
			std::size_t plasma = 0;
			for ( auto const &reading : readings )
				plasma += reading.law.plasma;
			BOOST_TEST( plasma == rule.inside.size() );
			BOOST_TEST( readings.size() == rule.inside.size() + rule.outside.size() );
		}
		BOOST_TEST( elements >= 20 );
	}
}
