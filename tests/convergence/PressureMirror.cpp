#define BOOST_TEST_MODULE PressureMirror
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "mfem.hpp"

#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/ContentSource.hpp"
#include "meq/DistributionPressure.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/PointLocator.hpp"
#include "meq/PressureSource.hpp"
#include "meq/RotatingSource.hpp"

#include "convergence/GeqReference.hpp"
#include "convergence/MirrorMachine.hpp"

/*
 * ANISOTROPY-PLAN.md AN-7c ON THE ROTATING MIRROR: MR-4's machine and plasma --
 * geq's, its two labels at their points, the box support -- posed by what a
 * kinetic code hands over, f_s( E, mu ), phi( psi_N, z ) and omega, through
 * meq::DistributionPressure and meq::PressureSource.
 *
 * THE REFERENCE IS meq::NormalisedRotatingSource, whose phi is a function of
 * ( psi, R ) by neutrality. phi( psi_N, z ) is that function on the reference's
 * own field lines, R( psi_N, z ) traced in its solved psi, so the two problems
 * have one solution on one mesh, to the resolution of what is handed over.
 *
 *  - whole Maxwellians: the reference's psi, as the handed nodes refine;
 *  - the same Maxwellians on ( E, mu ) cells, through the table: psi and Delta
 *    to the table's own error;
 *  - a bi-Maxwellian on cells against its closed form,
 *        p_par = N T h( B ) exp( -U/T ),  h = B/( a B + ( 1 - a ) B_0 ),
 *    T_perp = a T at B_0, at both signs of Delta;
 *  - the packs meshed and subtracted: one equilibrium.
 */

namespace
{
	using namespace meqtest::mirror;

	using meq::HeldPlasma;
	using meq::NodalProfile;
	using meq::PressureValue;

	meqtest::geq::GeqCase const &problem()
	{
		static meqtest::geq::GeqCase const p = meqtest::geq::readCase( meqtest::geq::inputDirectory( "rotating" ) );
		return p;
	}

	/// A multiple of a profile.
	class Scaled : public meq::Profile
	{
		public:
			Scaled( std::shared_ptr<meq::Profile const> of, double by )
				: base( std::move( of ) ), factor( by )
			{
			}

			double operator()( double psi ) const override { return factor*( *base )( psi ); }
			double prime( double psi ) const override { return factor*base->prime( psi ); }
			double doublePrime( double psi ) const override { return factor*base->doublePrime( psi ); }

		private:
			std::shared_ptr<meq::Profile const> base;
			double factor;
	};

	/// ( R, z ) at once through one locator: a field's values, and the flux's
	/// radial component, the conductors' added to both.
	class Reader
	{
		public:
			Reader( meq::GradShafranovSolver const &solver, meq::ConductorField const *conductorsIn )
				: potential( solver.potential() ), flux( solver.flux() ), conductors( conductorsIn ),
				  locator( *solver.potential().FESpace()->GetMesh() ),
				  component( flux.FESpace()->GetMesh(), flux.FESpace()->FEColl(), 1 )
			{
			}

			void locate( std::vector<double> const &radius, std::vector<double> const &z )
			{
				int const count = static_cast<int>( radius.size() );
				mfem::Vector positions( 2*count );
				for ( int i = 0; i < count; ++i )
				{
					positions( i ) = radius[ static_cast<std::size_t>( i ) ];
					positions( count + i ) = z[ static_cast<std::size_t>( i ) ];
				}
				locator.locate( positions );
				for ( int i = 0; i < count; ++i )
					BOOST_TEST_REQUIRE( locator.codes()[ i ] != 2, "( " << radius[ static_cast<std::size_t>( i ) ] << ", "
					                    << z[ static_cast<std::size_t>( i ) ] << " ) is off the mesh" );
				at = radius;
				height = z;
			}

			std::vector<double> values( mfem::GridFunction const &field )
			{
				mfem::Vector out;
				locator.interpolate( field, out );
				return std::vector<double>( out.begin(), out.end() );
			}

			std::vector<double> psi()
			{
				std::vector<double> out = values( potential );
				if ( conductors != nullptr )
					for ( std::size_t i = 0; i < out.size(); ++i )
						out[ i ] += conductors->psi( at[ i ], height[ i ] );
				return out;
			}

			/// Component @a c of q.
			std::vector<double> q( int c )
			{
				mfem::GridFunction view;
				view.MakeRef( &component, const_cast<mfem::real_t *>( flux.HostRead() ) + c*component.GetVSize() );
				std::vector<double> out = values( view );
				if ( conductors != nullptr )
					for ( std::size_t i = 0; i < out.size(); ++i )
					{
						double own[ 2 ];
						conductors->flux( at[ i ], height[ i ], own[ 0 ], own[ 1 ] );
						out[ i ] += own[ c ];
					}
				return out;
			}

		private:
			mfem::GridFunction const &potential;
			mfem::GridFunction const &flux;
			meq::ConductorField const *conductors;
			meq::PointLocator locator;
			mfem::FiniteElementSpace component;
			std::vector<double> at, height;
	};

	/// The mesh, its vacuum and the labels' starting values.
	struct Machine
	{
		int order = 0;
		/// The box's ends the planes meshed to the arc, as the driver has them
		/// on the cut rule; or a rectangle's ends, in the field's plasma.
		bool meshedEnds = false;
		std::unique_ptr<meq::ConductorField> conductors;
		std::unique_ptr<Domain> domain;
		std::unique_ptr<VacuumSolve> vacuum;
		std::vector<double> labels;
	};

	Machine machineAt( int order, int level, bool subtracted, bool meshedEnds = false )
	{
		meqtest::geq::GeqCase const &p = problem();
		Machine m;
		m.order = order;
		PlasmaMesh mesh;
		mesh.axialEdge = p.axialEdge;
		mesh.aligned = true;
		mesh.alignConductors = true;
		mesh.meshedEnds = meshedEnds;
		m.meshedEnds = meshedEnds;
		m.domain = buildDomain( level, meshedEnds ? "pressure-mirror-ends" : "pressure-mirror", mesh );
		if ( subtracted )
		{
			m.conductors = std::make_unique<meq::ConductorField>( machine().mu0 );
			m.conductors->add( pack( -1.0 ) );
			m.conductors->add( pack( +1.0 ) );
			m.conductors->setQuadratureOrder( referenceOrder );
			m.vacuum = solveSubtracted( *m.domain, order, defaultModes, *m.conductors );
		}
		else
			m.vacuum = solveMeshed( *m.domain, order, defaultModes, machineCoils() );
		Reader reader( *m.vacuum->solver, m.conductors.get() );
		reader.locate( { p.axisPointR, p.boundaryPointR }, { p.axisPointZ, p.boundaryPointZ } );
		m.labels = reader.psi();
		return m;
	}

	/// Everything one solve aliases, kept alive with it.
	struct Run
	{
		std::shared_ptr<meq::NormalisedSource> plasma;
		std::unique_ptr<meq::CoilAugmentedNormalisedSource> source;
		std::unique_ptr<meq::ExteriorDtN> dtn;
		mfem::ConstantCoefficient zero{ 0.0 };
		std::unique_ptr<meq::GradShafranovSolver> solver;
		std::string failure;
	};

	std::unique_ptr<Run> solve( Machine const &m, std::shared_ptr<meq::NormalisedSource> plasma, bool cut = false )
	{
		meqtest::geq::GeqCase const &p = problem();
		auto r = std::make_unique<Run>();
		r->plasma = std::move( plasma );
		r->dtn = std::make_unique<meq::ExteriorDtN>( 0.0, rhoGamma, defaultModes );
		r->solver = mirrorSolver( *m.domain->sub, m.order );
		meq::GradShafranovSolver &solver = *r->solver;
		solver.setAxisFluxPoint( p.axisPointR, p.axisPointZ );
		solver.setBoundaryFluxPoint( p.boundaryPointR, p.boundaryPointZ );
		solver.setBoundaryFluxInitial( m.labels[ 1 ] );
		if ( m.conductors )
		{
			r->plasma->setPlasmaSupportShape( meq::PlasmaSupportShape::Box, p.axialEdge );
			r->plasma->setAxialBoundByElement( m.meshedEnds );
			solver.setConductorField( *m.conductors );
			solver.setSource( *r->plasma, m.labels[ 0 ] );
		}
		else
		{
			// On the wrapper, which hands it on: the solver asks the wrapper.
			r->source = std::make_unique<meq::CoilAugmentedNormalisedSource>( r->plasma, machineCoils() );
			r->source->setPlasmaSupportShape( meq::PlasmaSupportShape::Box, p.axialEdge );
			r->source->setAxialBoundByElement( m.meshedEnds );
			solver.setSource( *r->source, m.labels[ 0 ] );
		}
		solver.setBoundaryData( r->zero );
		solver.setExtension( *m.domain->path, m.domain->gammaHMarker );
		solver.setExteriorCoupling( *r->dtn );
		solver.setInitialGuess( m.vacuum->solver->potential() );
		if ( m.meshedEnds )
		{
			mfem::Array<int> beyond;
			beyond.Append( meq::beyondThroatAttribute );
			solver.setPlasmaExclusion( beyond );
		}
		if ( cut )
			solver.setCutPlasmaEdge( true );
		try
		{
			solver.solve();
		}
		catch ( std::exception const &e )
		{
			r->failure = e.what();
		}
		return r;
	}

	/// The reference's source, every density @a scale times geq's.
	std::shared_ptr<meq::NormalisedRotatingSource> rotatingSource( Machine const &m, double scale )
	{
		meqtest::geq::GeqCase const &p = problem();
		std::vector<meq::Species> species = meqtest::geq::speciesFrom( p, false );
		for ( meq::Species &one : species )
			one.density = std::make_shared<Scaled>( one.density, scale );
		return std::make_shared<meq::NormalisedRotatingSource>( species, meqtest::geq::omegaFrom( p ),
		                                                        std::make_shared<meq::ConstantProfile const>( 0.0 ),
		                                                        p.referenceRadius, m.labels[ 0 ], machine().mu0 );
	}

	/// The field lines of a solved state at the nodes of @a cells, at uniform z
	/// from end to end: R, dR/dpsi_N at fixed z, and |q|, node-major.
	struct Lines
	{
		meq::TransportCells cells;
		std::vector<double> z;
		std::vector<double> radius, radiusByPsi, flux;
	};

	Lines linesOf( Machine const &m, meq::GradShafranovSolver &solver, meq::TransportCells const &cells, int count )
	{
		meqtest::geq::GeqCase const &p = problem();
		Lines out{ cells, {}, {}, {}, {} };
		std::vector<double> const &nodes = cells.nodes();
		std::size_t const lines = nodes.size(), heights = static_cast<std::size_t>( count );
		for ( int i = 0; i < count; ++i )
			out.z.push_back( p.axialEdge*( 2.0*i/( count - 1 ) - 1.0 ) );
		for ( std::vector<double> *list : { &out.radius, &out.radiusByPsi, &out.flux } )
			list->resize( lines*heights );
		double const inner = solver.psiAxis(), span = solver.psiBoundary() - inner;
		Reader reader( solver, m.conductors.get() );
		std::vector<double> middle;
		for ( double const x : nodes )
			middle.push_back( std::sqrt( ( 1.0 - x )*p.axisPointR*p.axisPointR + x*p.boundaryPointR*p.boundaryPointR ) );
		std::size_t const centre = heights/2;
		for ( int const side : { 1, -1 } )
		{
			std::vector<double> radius = middle;
			for ( std::size_t step = 0; step <= centre; ++step )
			{
				std::size_t const iz = side > 0 ? centre + step : centre - step;
				std::vector<double> const z( lines, out.z[ iz ] );
				std::vector<double> qR, qZ;
				for ( int pass = 0; pass < 6; ++pass )
				{
					reader.locate( radius, z );
					std::vector<double> const psi = reader.psi();
					qR = reader.q( 0 );
					qZ = reader.q( 1 );
					for ( std::size_t i = 0; i < lines; ++i )
						radius[ i ] -= ( psi[ i ] - inner - nodes[ i ]*span )/( radius[ i ]*qR[ i ] );
				}
				if ( step == 0 )
					middle = radius;
				for ( std::size_t i = 0; i < lines; ++i )
				{
					out.radius[ i*heights + iz ] = radius[ i ];
					out.radiusByPsi[ i*heights + iz ] = span/( radius[ i ]*qR[ i ] );
					out.flux[ i*heights + iz ] = std::hypot( qR[ i ], qZ[ i ] );
				}
			}
		}
		return out;
	}

	/// What the reference's plasma is to a kinetic code: whole Maxwellians,
	/// omega, R_0 and phi( psi_N, z ) on @a lines. psi_N is 1 - Psi.
	HeldPlasma heldPlasma( meq::NormalisedRotatingSource const &reference, Lines const &lines )
	{
		meq::RotatingSource const &source = reference.unnormalised();
		std::vector<double> const &nodes = lines.cells.nodes();
		HeldPlasma out{ lines.cells, {}, {}, {}, {} };
		out.potential.low = lines.z.front();
		out.potential.high = lines.z.back();
		out.potential.count = lines.z.size();
		meq::Species const &electrons = source.species().front();
		for ( std::size_t i = 0; i < nodes.size(); ++i )
		{
			double const label = 1.0 - nodes[ i ];
			double const omega = ( *source.omega() )( label );
			out.rotation.value.push_back( omega );
			out.rotation.slope.push_back( -source.omega()->prime( label ) );
			out.midplaneRadius.value.push_back( source.referenceRadius() );
			out.midplaneRadius.slope.push_back( 0.0 );
			double const temperature = ( *electrons.temperature )( label );
			for ( std::size_t j = 0; j < lines.z.size(); ++j )
			{
				double const radius = lines.radius[ i*lines.z.size() + j ];
				double density = 0.0, byRadius = 0.0, byLabel = 0.0;
				source.densityDerivatives( 0, radius, label, density, byRadius, byLabel );
				// T d( ln n )/dR = -Z d( e phi )/dR + m omega^2 R.
				double const slope = ( electrons.mass*omega*omega*radius - temperature*byRadius/density )/electrons.charge;
				out.potential.profile.value.push_back( source.potential( radius, label )/meq::elementaryCharge );
				out.potential.profile.slope.push_back(
					( slope*lines.radiusByPsi[ i*lines.z.size() + j ] - source.dPotentialDPsi( radius, label ) )/meq::elementaryCharge );
			}
		}
		for ( meq::Species const &one : source.species() )
		{
			meq::HeldSpecies held;
			held.mass = one.mass;
			held.charge = one.charge*meq::elementaryCharge;
			meq::HeldMaxwellian whole;
			for ( double const x : nodes )
			{
				whole.density.value.push_back( ( *one.density )( 1.0 - x ) );
				whole.density.slope.push_back( -one.density->prime( 1.0 - x ) );
				whole.temperature.value.push_back( ( *one.temperature )( 1.0 - x ) );
				whole.temperature.slope.push_back( -one.temperature->prime( 1.0 - x ) );
			}
			held.maxwellians.push_back( whole );
			out.species.push_back( held );
		}
		return out;
	}

	/// T_perp/T_par = a at B_0: p_par is the Maxwellian's times h( B ).
	struct Tilt
	{
		double ratio = 1.0;
		double field = 1.0;

		/// h, h' and h''.
		void at( double b, double &h, double &first, double &second ) const
		{
			double const below = ratio*b + ( 1.0 - ratio )*field;
			h = b/below;
			first = ( 1.0 - ratio )*field/( below*below );
			second = -2.0*ratio*first/below;
		}
	};

	/// The closed form: the whole Maxwellians' P times h( B ).
	class TiltedPressure : public meq::PressureFunction
	{
		public:
			TiltedPressure( HeldPlasma plasma, Tilt tiltIn )
				: whole( std::move( plasma ) ), tilt( tiltIn )
			{
			}

			PressureValue at( double psiN, double radius, double z, double field ) const override
			{
				PressureValue const p = whole.at( psiN, radius, z, field );
				double h = 0.0, first = 0.0, second = 0.0;
				tilt.at( field, h, first, second );
				PressureValue out = p;
				out.value = p.value*h;
				out.byPsi = p.byPsi*h;
				out.psiPsi = p.psiPsi*h;
				out.byField = p.value*first;
				out.psiField = p.byPsi*first;
				out.fieldField = p.value*second;
				return out;
			}

			/// Newton on B - mu0 dP/dB = |q| from B = |q|.
			meq::FieldStrength fieldStrength( double psiN, double radius, double z, double flux, double mu0 ) const override
			{
				meq::FieldStrength out;
				double b = flux;
				for ( int pass = 0; pass < 30; ++pass )
				{
					PressureValue const p = at( psiN, radius, z, b );
					double const step = ( b - mu0*p.byField - flux )/( 1.0 - mu0*p.fieldField );
					b -= step;
					if ( std::abs( step ) < 1.0e-15*b )
						break;
				}
				out.pressure = at( psiN, radius, z, b );
				out.field = b;
				out.stiffness = 1.0 - mu0*out.pressure.fieldField;
				out.found = out.stiffness > 0.0;
				out.byFlux = out.found ? 1.0/out.stiffness : 0.0;
				out.byPsi = out.found ? mu0*out.pressure.psiField/out.stiffness : 0.0;
				return out;
			}

		private:
			meq::DistributionPressure whole;
			Tilt tilt;
	};

	/// P = Delta B^2/( 2 mu0 ): one Delta at every B, and no F.
	class UniformDelta : public meq::PressureFunction
	{
		public:
			explicit UniformDelta( double deltaIn )
				: delta( deltaIn )
			{
			}

			PressureValue at( double, double, double, double field ) const override
			{
				PressureValue out;
				out.fieldField = delta/machine().mu0;
				out.byField = out.fieldField*field;
				out.value = 0.5*out.byField*field;
				return out;
			}

			meq::FieldStrength fieldStrength( double psiN, double radius, double z, double flux, double ) const override
			{
				meq::FieldStrength out;
				out.stiffness = 1.0 - delta;
				out.byFlux = 1.0/out.stiffness;
				out.field = flux*out.byFlux;
				out.found = true;
				out.pressure = at( psiN, radius, z, out.field );
				return out;
			}

		private:
			double delta;
	};

	/// B at the machine's midplane, T: the tilt's B_0.
	double const midplaneField = 1.06;

	/// @a plasma with every Maxwellian on ( E, mu ) cells, tilted: on each
	/// node's surface @a panels cells in mu of degree @a degree, over the wedge
	/// above every turning surface the lines have, to 30 T over their highest U.
	HeldPlasma onCells( HeldPlasma const &plasma, Lines const &lines, Tilt const &tilt, int panels, int degree )
	{
		HeldPlasma out = plasma;
		meq::DistributionPressure const whole( plasma );
		std::vector<double> const &nodes = lines.cells.nodes();
		std::vector<double> const unit = meq::distributionNodes( degree );
		double const lean = ( 1.0/tilt.ratio - 1.0 )*tilt.field;
		for ( std::size_t s = 0; s < out.species.size(); ++s )
		{
			meq::HeldSpecies &one = out.species[ s ];
			meq::HeldMaxwellian const maxwellian = one.maxwellians.front();
			one.maxwellians.clear();
			for ( std::size_t i = 0; i < nodes.size(); ++i )
			{
				double const T = maxwellian.temperature.value[ i ], dT = maxwellian.temperature.slope[ i ];
				double const n = maxwellian.density.value[ i ];
				double low = 0.0, high = 0.0, field = lines.flux[ i*lines.z.size() ];
				for ( std::size_t j = 0; j < lines.z.size(); ++j )
				{
					double const u = whole.potentialEnergy( s, nodes[ i ], lines.radius[ i*lines.z.size() + j ], lines.z[ j ] ).value;
					low = std::min( low, u );
					high = std::max( high, u );
					field = std::min( field, lines.flux[ i*lines.z.size() + j ] );
				}
				low -= 0.5*T;
				high += 30.5*T;
				double const rise = 0.6*field, end = ( high - low )/rise;
				double const height = n*std::pow( one.mass/( 2.0*std::numbers::pi*T ), 1.5 )/tilt.ratio;
				double const rate = maxwellian.density.slope[ i ]/n - 1.5*dT/T;
				std::vector<meq::DistributionCell> cells;
				std::vector<double> value, slope;
				for ( int c = 0; c < panels; ++c )
				{
					double const left = end*c/panels, right = end*( c + 1 )/panels;
					meq::DistributionCell const cell{ left, right, low + rise*left, c + 1 == panels ? high : low + rise*right, high, high };
					cells.push_back( cell );
					for ( double const eta : unit )
						for ( double const xi : unit )
						{
							double const mu = left + eta*( right - left );
							double const lower = cell.lowerAtLow + eta*( cell.lowerAtHigh - cell.lowerAtLow );
							double const energy = lower + xi*( high - lower );
							double const f = height*std::exp( -mu*lean/T );
							value.push_back( f );
							slope.push_back( f*( rate + ( energy + mu*lean )*dT/( T*T ) ) );
						}
				}
				one.surfaces.emplace_back( one.mass, degree, cells, value, slope, T );
			}
		}
		return out;
	}

	/// The table over the lines, B moving by a fifth either way.
	std::shared_ptr<meq::DistributionPressure> tabulated( HeldPlasma const &plasma, Lines const &lines, std::size_t fieldNodes,
	                                                      std::size_t potentialNodes )
	{
		auto out = std::make_shared<meq::DistributionPressure>( plasma );
		std::vector<meq::PressureSample> samples;
		for ( std::size_t i = 0; i < lines.cells.nodes().size(); ++i )
			for ( std::size_t j = 0; j < lines.z.size(); ++j )
			{
				std::size_t const at = i*lines.z.size() + j;
				samples.push_back( { lines.cells.nodes()[ i ], lines.radius[ at ], lines.z[ j ], lines.flux[ at ] } );
			}
		out->tabulate( out->ranges( samples, fieldNodes, 0.2 ), potentialNodes );
		return out;
	}

	std::shared_ptr<meq::PressureSource> pressureSource( Machine const &m, std::shared_ptr<meq::PressureFunction const> pressure )
	{
		return std::make_shared<meq::PressureSource>( std::move( pressure ), m.labels[ 0 ], m.labels[ 1 ], machine().mu0 );
	}

	std::vector<double> uniformFaces( int count )
	{
		std::vector<double> faces;
		for ( int i = 0; i <= count; ++i )
			faces.push_back( double( i )/count );
		return faces;
	}

	/// Points of the machine region.
	struct Cloud
	{
		std::vector<double> radius, z;
	};

	Cloud machineCloud()
	{
		Cloud c;
		for ( double radius = 0.02; radius <= 0.62; radius += 0.04 )
			for ( double z = -1.3; z <= 1.3; z += 0.1 )
				if ( inMachineRegion( radius, z ) )
				{
					c.radius.push_back( radius );
					c.z.push_back( z );
				}
		return c;
	}

	std::vector<double> psiOver( Machine const &m, Run const &r, Cloud const &cloud )
	{
		Reader reader( *r.solver, m.conductors.get() );
		reader.locate( cloud.radius, cloud.z );
		return reader.psi();
	}

	/// The solved Delta's least and greatest over the cloud's plasma points.
	std::pair<double, double> deltaOver( Machine const &m, Run const &r, Cloud const &cloud )
	{
		Reader reader( *r.solver, m.conductors.get() );
		reader.locate( cloud.radius, cloud.z );
		std::vector<double> const psi = reader.psi(), qR = reader.q( 0 ), qZ = reader.q( 1 );
		auto const &source = dynamic_cast<meq::PressureSource const &>( *r.plasma );
		std::pair<double, double> out{ 0.0, 0.0 };
		for ( std::size_t i = 0; i < psi.size(); ++i )
		{
			double const delta = 1.0 - 1.0/source.evaluate( cloud.radius[ i ], cloud.z[ i ], psi[ i ], std::hypot( qR[ i ], qZ[ i ] ) ).weight;
			out.first = std::min( out.first, delta );
			out.second = std::max( out.second, delta );
		}
		return out;
	}

	double rms( std::vector<double> const &a, std::vector<double> const &b )
	{
		double sum = 0.0;
		for ( std::size_t i = 0; i < a.size(); ++i )
			sum += ( a[ i ] - b[ i ] )*( a[ i ] - b[ i ] );
		return std::sqrt( sum/static_cast<double>( a.size() ) );
	}

	void printHistory( char const *label, Run const &r )
	{
		std::printf( "  %s: psi_ax %.8e, psi_bnd %.8e;", label, r.solver->psiAxis(), r.solver->psiBoundary() );
		for ( double const v : r.solver->newtonResiduals() )
			std::printf( " %.2e", v );
		std::printf( "%s%s\n", r.failure.empty() ? "" : "\n    FAILED: ", r.failure.c_str() );
		std::fflush( stdout );
	}
}

/// Whole Maxwellians with phi neutral on the reference's lines. The subtracted
/// packs leave a smooth remainder, whose lines are the mesh's best, and the
/// miss there is the handed nodes' alone; meshed, the lines carry psi_h's jumps
/// between elements, so the miss has a floor and the mesh is what lowers it.
BOOST_AUTO_TEST_CASE( theHeldMaxwelliansAreTheRotatingMirror )
{
	Cloud const cloud = machineCloud();
	std::vector<double> floors;
	std::vector<std::vector<double>> references;
	for ( auto const &[ subtracted, level ] : { std::pair{ true, 0 }, std::pair{ false, 0 }, std::pair{ false, 1 } } )
	{
		Machine const m = machineAt( 2, level, subtracted );
		auto const source = rotatingSource( m, 1.0 );
		auto const reference = solve( m, source );
		printHistory( "the rotating source", *reference );
		BOOST_TEST_REQUIRE( reference->failure.empty() );
		std::vector<double> const psi = psiOver( m, *reference, cloud );
		std::vector<double> misses;
		for ( int const refined : { 1, 8 } )
		{
			Lines const lines = linesOf( m, *reference->solver, meq::TransportCells( uniformFaces( 4*refined ), 3 ), 16*refined + 1 );
			auto const held = solve( m, pressureSource( m, std::make_shared<meq::DistributionPressure>( heldPlasma( *source, lines ) ) ) );
			printHistory( "held", *held );
			BOOST_TEST_REQUIRE( held->failure.empty() );
			misses.push_back( rms( psiOver( m, *held, cloud ), psi ) );
			std::printf( "  %s packs, level %d, %d transport cells: held - rotating %.3e\n", subtracted ? "subtracted" : "meshed", level,
			             4*refined, misses.back() );
			BOOST_TEST( held->solver->newtonIterations() <= reference->solver->newtonIterations() + 1 );
			// No P_B, so no Delta, to the bit.
			auto const delta = deltaOver( m, *held, cloud );
			BOOST_TEST( delta.first == 0.0 );
			BOOST_TEST( delta.second == 0.0 );
		}
		if ( subtracted )
		{
			BOOST_TEST( misses.back() < 0.2*misses.front() );
			continue;
		}
		floors.push_back( misses.back() );
		references.push_back( psi );
	}
	double const mesh = rms( references[ 0 ], references[ 1 ] );
	std::printf( "  the reference's own miss between the two meshes %.3e; the floors %.3e and %.3e\n", mesh, floors[ 0 ], floors[ 1 ] );
	BOOST_TEST( floors[ 0 ] < 0.05*mesh );
	BOOST_TEST( floors[ 1 ] < 0.3*floors[ 0 ] );
}

/// The same on ( E, mu ) cells, on which they are exact, and the table carries a
/// Maxwellian on any nodes: so Delta is round-off on the coarsest of them, psi is
/// the whole Maxwellians', and Newton is as the whole ones'. A Delta of either
/// sign at round-off must not send B to another root.
BOOST_AUTO_TEST_CASE( theMaxwelliansOnCellsAreTheWholeOnes )
{
	Cloud const cloud = machineCloud();
	Machine const m = machineAt( 2, 0, false );
	auto const source = rotatingSource( m, 1.0 );
	auto const reference = solve( m, source );
	BOOST_TEST_REQUIRE( reference->failure.empty() );
	Lines const lines = linesOf( m, *reference->solver, meq::TransportCells( uniformFaces( 16 ), 3 ), 33 );
	HeldPlasma const plasma = heldPlasma( *source, lines );
	auto const whole = solve( m, pressureSource( m, std::make_shared<meq::DistributionPressure>( plasma ) ) );
	BOOST_TEST_REQUIRE( whole->failure.empty() );
	std::vector<double> const psi = psiOver( m, *whole, cloud );
	HeldPlasma const cells = onCells( plasma, lines, Tilt(), 2, 2 );
	std::vector<double> deltas, misses;
	for ( auto const &[ fieldNodes, potentialNodes ] : { std::pair{ 9, 5 }, std::pair{ 17, 9 }, std::pair{ 33, 17 } } )
	{
		auto const held = solve( m, pressureSource( m, tabulated( cells, lines, std::size_t( fieldNodes ), std::size_t( potentialNodes ) ) ) );
		printHistory( "on cells", *held );
		BOOST_TEST_REQUIRE( held->failure.empty() );
		BOOST_TEST( held->solver->newtonIterations() <= whole->solver->newtonIterations() + 1 );
		auto const delta = deltaOver( m, *held, cloud );
		deltas.push_back( std::max( -delta.first, delta.second ) );
		misses.push_back( rms( psiOver( m, *held, cloud ), psi ) );
		std::printf( "  table %d x %d: on cells - whole %.3e, Delta in [ %.2e, %.2e ]\n", fieldNodes, potentialNodes,
		             misses.back(), delta.first, delta.second );
	}
	BOOST_TEST( *std::max_element( deltas.begin(), deltas.end() ) < 1.0e-9 );
	BOOST_TEST( *std::max_element( misses.begin(), misses.end() ) < 1.5e-8 );
}

/// THE EXACT CUT RULE at the mirror's two labels, with the box's ends meshed, as
/// the driver runs one by default: the held Maxwellians are the rotating source
/// as nearly as on the fixed rule, the packs meshed or subtracted, and with a
/// Delta the cut rule's equilibrium and the fixed rule's are one, to a small part
/// of the mesh's own miss.
BOOST_AUTO_TEST_CASE( theCutRuleHoldsTheSameMirror )
{
	Cloud const cloud = machineCloud();
	std::vector<std::vector<double>> references;
	std::vector<double> misses, between;
	for ( auto const &[ subtracted, level ] : { std::pair{ true, 0 }, std::pair{ false, 0 }, std::pair{ false, 1 } } )
	{
		Machine const m = machineAt( 2, level, subtracted, true );
		auto const source = rotatingSource( m, 1.0 );
		auto const reference = solve( m, source, true );
		printHistory( "the rotating source, cut", *reference );
		BOOST_TEST_REQUIRE( reference->failure.empty() );
		Lines const lines = linesOf( m, *reference->solver, meq::TransportCells( uniformFaces( 32 ), 3 ), 129 );
		HeldPlasma const plasma = heldPlasma( *source, lines );
		auto const held = solve( m, pressureSource( m, std::make_shared<meq::DistributionPressure>( plasma ) ), true );
		printHistory( "held, cut", *held );
		BOOST_TEST_REQUIRE( held->failure.empty() );
		BOOST_TEST( held->solver->newtonIterations() <= reference->solver->newtonIterations() + 1 );
		std::vector<double> const psi = psiOver( m, *reference, cloud );
		double const miss = rms( psiOver( m, *held, cloud ), psi );
		std::printf( "  %s packs, level %d: held - rotating %.3e\n", subtracted ? "subtracted" : "meshed", level, miss );
		if ( subtracted )
		{
			BOOST_TEST( miss < 1.0e-7 );
			continue;
		}
		references.push_back( psi );
		misses.push_back( miss );
		auto const tilted = [ & ] { return pressureSource( m, std::make_shared<TiltedPressure>( plasma, Tilt{ 0.5, midplaneField } ) ); };
		auto const cut = solve( m, tilted(), true );
		auto const fixed = solve( m, tilted() );
		printHistory( "T_perp/T_par = 0.5, cut", *cut );
		printHistory( "T_perp/T_par = 0.5, fixed", *fixed );
		BOOST_TEST_REQUIRE( cut->failure.empty() );
		BOOST_TEST_REQUIRE( fixed->failure.empty() );
		between.push_back( rms( psiOver( m, *cut, cloud ), psiOver( m, *fixed, cloud ) ) );
		std::printf( "  level %d: cut - fixed at 0.5 %.3e\n", level, between.back() );
		// The rule is on: the two are not one computation.
		BOOST_TEST( between.back() > 0.0 );
	}
	double const mesh = rms( references[ 0 ], references[ 1 ] );
	std::printf( "  the reference's own miss between the two meshes %.3e\n", mesh );
	BOOST_TEST( misses[ 0 ] < 0.05*mesh );
	BOOST_TEST( misses[ 1 ] < 0.3*misses[ 0 ] );
	BOOST_TEST( between[ 0 ] < 0.05*mesh );
	BOOST_TEST( between[ 1 ] < 0.3*between[ 0 ] );
}

/// A bi-Maxwellian on cells, four times geq's density, so that Delta is a
/// twentieth, positive and negative: the transport cells, the cells in mu and
/// the table refined together, psi and Delta go to the closed form's.
BOOST_AUTO_TEST_CASE( aBiMaxwellianOnCellsIsItsClosedForm )
{
	Cloud const cloud = machineCloud();
	Machine const m = machineAt( 2, 0, false );
	auto const source = rotatingSource( m, 4.0 );
	auto const reference = solve( m, source );
	printHistory( "the rotating source, four times the density", *reference );
	BOOST_TEST_REQUIRE( reference->failure.empty() );
	for ( double const ratio : { 0.5, 1.3 } )
	{
		Tilt const tilt{ ratio, midplaneField };
		std::vector<double> misses;
		for ( int const refined : { 1, 2, 4 } )
		{
			Lines const lines = linesOf( m, *reference->solver, meq::TransportCells( uniformFaces( 8*refined ), 3 ), 33 );
			HeldPlasma const plasma = heldPlasma( *source, lines );
			auto const closed = solve( m, pressureSource( m, std::make_shared<TiltedPressure>( plasma, tilt ) ) );
			printHistory( "closed form", *closed );
			BOOST_TEST_REQUIRE( closed->failure.empty() );
			auto const held = solve( m, pressureSource( m, tabulated( onCells( plasma, lines, tilt, 8*refined, 4 ), lines,
			                                                          std::size_t( 8*refined + 1 ), std::size_t( 4*refined + 1 ) ) ) );
			printHistory( "on cells", *held );
			BOOST_TEST_REQUIRE( held->failure.empty() );
			auto const expected = deltaOver( m, *closed, cloud ), delta = deltaOver( m, *held, cloud );
			std::vector<double> const psi = psiOver( m, *closed, cloud );
			misses.push_back( rms( psiOver( m, *held, cloud ), psi ) );
			std::printf( "  T_perp/T_par = %.1f, refined %d: on cells - closed %.3e, isotropic - closed %.3e, Delta in [ %.5f, %.5f ] against"
			             " [ %.5f, %.5f ]\n", ratio, refined, misses.back(), rms( psiOver( m, *reference, cloud ), psi ), delta.first,
			             delta.second, expected.first, expected.second );
			BOOST_TEST( std::max( -expected.first, expected.second ) > 0.05 );
			BOOST_TEST( held->solver->newtonIterations() <= 6 );
			if ( refined == 4 )
			{
				BOOST_TEST( std::abs( delta.first - expected.first ) < 1.0e-5 );
				BOOST_TEST( std::abs( delta.second - expected.second ) < 1.0e-5 );
			}
		}
		BOOST_TEST( misses[ 1 ] < 0.2*misses[ 0 ] );
		BOOST_TEST( misses[ 2 ] < 0.5*misses[ 1 ] );
	}
}

/// T_perp/T_par = 1.5 at the same density is mirror unstable: there is no
/// equilibrium, and the solver says so.
BOOST_AUTO_TEST_CASE( aMirrorUnstablePlasmaIsRefused )
{
	Machine const m = machineAt( 2, 0, false );
	auto const source = rotatingSource( m, 4.0 );
	auto const reference = solve( m, source );
	BOOST_TEST_REQUIRE( reference->failure.empty() );
	Lines const lines = linesOf( m, *reference->solver, meq::TransportCells( uniformFaces( 16 ), 3 ), 33 );
	auto const closed = solve( m, pressureSource( m, std::make_shared<TiltedPressure>( heldPlasma( *source, lines ), Tilt{ 1.5, midplaneField } ) ) );
	printHistory( "T_perp/T_par = 1.5", *closed );
	BOOST_TEST( closed->failure.find( "past the mirror limit" ) != std::string::npos );
}

/// Beside an exterior expansion, which reads q on Gamma_h as grad psi/R, a
/// plasma that reaches Gamma_h with a Delta is refused; the same with none is
/// the vacuum.
BOOST_AUTO_TEST_CASE( aDeltaOnGammaIsRefused )
{
	Machine const m = machineAt( 2, 0, false );
	for ( double const delta : { 0.0, 0.05 } )
	{
		// psi_N in [ 0, 1 ] over every flux the machine has.
		auto const plasma = std::make_shared<meq::PressureSource>( std::make_shared<UniformDelta>( delta ), -10.0, 10.0, machine().mu0 );
		meq::CoilAugmentedNormalisedSource const source( plasma, machineCoils() );
		meq::ExteriorDtN dtn( 0.0, rhoGamma, defaultModes );
		mfem::ConstantCoefficient zero( 0.0 );
		auto const solver = mirrorSolver( *m.domain->sub, m.order );
		solver->setSource( static_cast<meq::Source const &>( source ) );
		solver->setBoundaryData( zero );
		solver->setExtension( *m.domain->path, m.domain->gammaHMarker );
		solver->setExteriorCoupling( dtn );
		std::string said;
		try
		{
			solver->solve();
		}
		catch ( std::exception const &e )
		{
			said = e.what();
		}
		if ( delta > 0.0 )
			BOOST_TEST( said.find( "the plasma has to end inside the boundary" ) != std::string::npos, "said: " << said );
		else
			BOOST_TEST( said == "" );
	}
}

/// The packs meshed and subtracted, k = 2: one equilibrium, so what is between
/// them falls with the mesh as the isotropic mirror's does. A B read off the
/// remainder alone is another problem's.
BOOST_AUTO_TEST_CASE( theSubtractedMirrorIsTheMeshedOne )
{
	Cloud const cloud = machineCloud();
	// One plasma for every solve: from the coarsest meshed reference.
	Machine const first = machineAt( 2, 0, false );
	auto const source = rotatingSource( first, 4.0 );
	auto const reference = solve( first, source );
	BOOST_TEST_REQUIRE( reference->failure.empty() );
	Lines const lines = linesOf( first, *reference->solver, meq::TransportCells( uniformFaces( 16 ), 3 ), 33 );
	HeldPlasma const plasma = heldPlasma( *source, lines );
	std::vector<std::vector<double>> between( 3 ), refined( 3 );
	std::vector<std::vector<double>> last( 3 );
	double const ratios[] = { 1.0, 0.5, 1.3 };
	for ( int const level : { 0, 1, 2 } )
	{
		Machine const meshed = machineAt( 2, level, false ), subtracted = machineAt( 2, level, true );
		for ( std::size_t i = 0; i < 3; ++i )
		{
			auto const pressure = std::make_shared<TiltedPressure>( plasma, Tilt{ ratios[ i ], midplaneField } );
			auto const a = solve( meshed, pressureSource( meshed, pressure ) ), b = solve( subtracted, pressureSource( subtracted, pressure ) );
			BOOST_TEST_REQUIRE( a->failure.empty(), a->failure );
			BOOST_TEST_REQUIRE( b->failure.empty(), b->failure );
			std::vector<double> const psi = psiOver( meshed, *a, cloud );
			between[ i ].push_back( rms( psi, psiOver( subtracted, *b, cloud ) ) );
			if ( level > 0 )
				refined[ i ].push_back( rms( psi, last[ i ] ) );
			last[ i ] = psi;
		}
	}
	for ( std::size_t i = 0; i < 3; ++i )
	{
		std::printf( "  T_perp/T_par = %.1f: subtracted - meshed %.3e, %.3e, %.3e; meshed between levels %.3e, %.3e\n", ratios[ i ],
		             between[ i ][ 0 ], between[ i ][ 1 ], between[ i ][ 2 ], refined[ i ][ 0 ], refined[ i ][ 1 ] );
		for ( std::size_t level = 0; level < 3; ++level )
		{
			double const ratio = between[ i ][ level ]/between[ 0 ][ level ];
			BOOST_TEST( ( ratio > 0.5 && ratio < 2.0 ), "T_perp/T_par = " << ratios[ i ] << ", level " << level << ": " << ratio
			            << " of the isotropic difference" );
			if ( level > 0 )
				BOOST_TEST( between[ i ][ level ] < between[ i ][ level - 1 ] );
		}
		for ( std::size_t rung = 0; rung < 2; ++rung )
		{
			double const ratio = refined[ i ][ rung ]/refined[ 0 ][ rung ];
			BOOST_TEST( ( ratio > 0.8 && ratio < 1.25 ), "T_perp/T_par = " << ratios[ i ] << ", rung " << rung << ": " << ratio
			            << " of the isotropic difference" );
		}
	}
}
