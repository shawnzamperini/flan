#pragma once
/**
* @file gpu_real_test_cases.h
*
* @brief The cases test_gpu_real_cpu and test_gpu_real_cuda evaluate the
*        FlanMath functions on: each function at arguments inside its
*        domain, as the kernels use them.
*/
#include <vector>

#include "gpu_real.h"

namespace GpuRealTest
{
	/// The FlanMath functions, in the order eval takes them
	enum Func : int
	{
		f_sqrt, f_log, f_log1p, f_exp, f_expm1, f_pow, f_sin, f_cos, f_acos,
		f_sinh, f_fabs, f_fmin, f_fmax, f_floor, f_ceil, f_copysign,
		num_funcs
	};

	/// Names, for the test messages
	inline const char* func_names[num_funcs] {"sqrt", "log", "log1p", "exp",
		"expm1", "pow", "sin", "cos", "acos", "sinh", "fabs", "fmin", "fmax",
		"floor", "ceil", "copysign"};

	/**
	* Evaluates one FlanMath function in the precision of T.
	*
	* @param f The function.
	* @param x First argument.
	* @param y Second argument (pow, fmin, fmax, copysign), else unused.
	* @return The result.
	*/
	template <typename T>
	FLAN_HD inline T eval(const int f, const T x, const T y)
	{
		switch (f)
		{
			case f_sqrt: return FlanMath::sqrt(x);
			case f_log: return FlanMath::log(x);
			case f_log1p: return FlanMath::log1p(x);
			case f_exp: return FlanMath::exp(x);
			case f_expm1: return FlanMath::expm1(x);
			case f_pow: return FlanMath::pow(x, y);
			case f_sin: return FlanMath::sin(x);
			case f_cos: return FlanMath::cos(x);
			case f_acos: return FlanMath::acos(x);
			case f_sinh: return FlanMath::sinh(x);
			case f_fabs: return FlanMath::fabs(x);
			case f_fmin: return FlanMath::fmin(x, y);
			case f_fmax: return FlanMath::fmax(x, y);
			case f_floor: return FlanMath::floor(x);
			case f_ceil: return FlanMath::ceil(x);
			case f_copysign: return FlanMath::copysign(x, y);
			default: return T(0);
		}
	}

	/// One evaluation: a function and its arguments
	struct Case
	{
		int f;		///< The function (Func)
		double x;	///< First argument
		double y;	///< Second argument
	};

	/**
	* Each function at a spread of arguments in its domain. The arguments
	* are exact in float, so float and double see the same inputs.
	*
	* @return The cases.
	*/
	inline std::vector<Case> cases()
	{
		std::vector<Case> c;
		const double pos[] {1.0 / 1024.0, 0.125, 0.5, 1.0, 1.5, 3.0, 10.0,
			1000.0, 1.0e6};
		const double small[] {-0.5, -1.0 / 4096.0, 1.0 / 1048576.0,
			1.0 / 4096.0, 0.25, 2.0};
		const double angle[] {-3.0, -1.0, -0.125, 0.0, 0.25, 1.0, 2.5, 6.0};
		const double unit[] {-1.0, -0.75, -0.125, 0.0, 0.5, 0.9375, 1.0};
		const double any[] {-7.5, -1.25, -0.5, 0.0, 0.5, 1.25, 7.5};
		for (double x : pos)
		{
			c.push_back({f_sqrt, x, 0.0});
			c.push_back({f_log, x, 0.0});
			c.push_back({f_pow, x, 1.5});
			c.push_back({f_pow, x, -3.0});
		}
		for (double x : small)
		{
			c.push_back({f_log1p, x, 0.0});
			c.push_back({f_expm1, x, 0.0});
		}
		for (double x : any)
		{
			c.push_back({f_exp, x, 0.0});
			c.push_back({f_sinh, x, 0.0});
			c.push_back({f_fabs, x, 0.0});
			c.push_back({f_fmin, x, 0.5});
			c.push_back({f_fmax, x, 0.5});
			c.push_back({f_floor, x, 0.0});
			c.push_back({f_ceil, x, 0.0});
			c.push_back({f_copysign, 2.0, x});
		}
		for (double x : angle)
		{
			c.push_back({f_sin, x, 0.0});
			c.push_back({f_cos, x, 0.0});
		}
		for (double x : unit) c.push_back({f_acos, x, 0.0});
		return c;
	}
}
