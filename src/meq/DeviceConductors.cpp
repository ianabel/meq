#include "DeviceConductors.hpp"

#include "Coils.hpp"
#include "ConductorField.hpp"

#include <vector>

namespace meq
{
	void DeviceConductorField::build( ConductorField const &field )
	{
		std::vector< CurrentFilament > const &list = field.filaments();
		filaments.SetSize( static_cast< int >( list.size() ) );
		DeviceFilament *const f = filaments.HostWrite();
		for ( std::size_t i = 0; i < list.size(); ++i )
			f[ i ] = DeviceFilament{ list[ i ].radius(), list[ i ].height(), list[ i ].current() };

		CoilSet const &coils = field.coils();
		rectangles.SetSize( static_cast< int >( coils.size() ) );
		DeviceRectangle *const r = rectangles.HostWrite();
		for ( std::size_t i = 0; i < coils.size(); ++i )
		{
			Coil const &c = coils.coil( i );
			r[ i ] = DeviceRectangle{ c.minRadius(), c.maxRadius(), c.zMin(), c.zMax(), c.currentDensity() };
		}

		order = coils.quadratureOrder();
		std::vector< double > x;
		std::vector< double > w;
		coilQuadratureRule( order, x, w );
		abscissa.SetSize( order );
		weight.SetSize( order );
		double *const xHost = abscissa.HostWrite();
		double *const wHost = weight.HostWrite();
		for ( int i = 0; i < order; ++i )
		{
			xHost[ i ] = x[ static_cast< std::size_t >( i ) ];
			wHost[ i ] = w[ static_cast< std::size_t >( i ) ];
		}
		filamentMu0 = field.mu0();
		rectangleMu0 = coils.mu0();
		isBuilt = true;
	}

	ConductorFieldView DeviceConductorField::view() const
	{
		ConductorFieldView v{};
		v.filamentCount = filaments.Size();
		v.filaments = v.filamentCount > 0 ? filaments.Read() : nullptr;
		v.rectangleCount = rectangles.Size();
		v.rectangles = v.rectangleCount > 0 ? rectangles.Read() : nullptr;
		v.order = order;
		v.abscissa = order > 0 ? abscissa.Read() : nullptr;
		v.weight = order > 0 ? weight.Read() : nullptr;
		v.filamentMu0 = filamentMu0;
		v.rectangleMu0 = rectangleMu0;
		return v;
	}
}
