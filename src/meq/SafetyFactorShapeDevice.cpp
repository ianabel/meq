#include "SafetyFactorShapeKernel.hpp"

/*
 * THE LAUNCH FOR THE SHAPE DERIVATIVE'S PER-NODE SUMS, AND NOTHING ELSE. The
 * arithmetic is shapeEntry(), in SafetyFactorShapeKernel.hpp, which the host
 * loop in SafetyFactorShape.cpp calls too; this file is handed to the device
 * compiler and cannot be under the naming check.
 *
 * ONE THREAD PER ( surface, direction ) ENTRY, summing that surface's nodes in
 * order, in double: the host loop's order exactly, so `debug` reproduces it to
 * the bit. COMPILED WITHOUT FMA CONTRACTION for that reason (CMakeLists.txt),
 * as ContinuousFieldDevice.cpp is.
 */

namespace meq
{

#if defined( MFEM_USE_CUDA_OR_HIP_LANG )

	bool shapeEntriesOnDevice( ShapeView const &view, double *out )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		int const m = view.m;
		ShapeView const v = view;
		mfem::forall( m*m, [ = ] MFEM_HOST_DEVICE ( int k )
		{
			out[ k ] = shapeEntry( v, k/m, k%m );
		} );
		return true;
	}

#else

	bool shapeEntriesOnDevice( ShapeView const &, double * )
	{
		return false;
	}

#endif

}
