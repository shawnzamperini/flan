#pragma once
/**
* @file gpu_real_tolerance.h
*
* @brief Tolerances for tests that compare the GPU with the CPU, by the
*        GPU's working precision (GpuReal, gpu_real.h).
*
* With GpuReal = double the GPU matches the CPU to rounding, and those
* tests keep their tight tolerances. With float, the GPU's stored fields
* and tables carry float's rounding (about 6e-8 of each value), so a
* comparison can only be as close as a few of those, more where they add
* up over many sub-steps.
*/
#include <type_traits>

#include "gpu_real.h"

namespace GpuRealTolerance
{
	/// True if the GPU works in float
	inline constexpr bool gpu_float {std::is_same_v<GpuReal, float>};

	/**
	* The tolerance for the build's GpuReal.
	*
	* @param tol_double Tolerance with GpuReal = double.
	* @param tol_float Tolerance with GpuReal = float.
	* @return The one for this build.
	*/
	constexpr double by_precision(const double tol_double,
		const double tol_float)
	{
		return gpu_float ? tol_float : tol_double;
	}
}
