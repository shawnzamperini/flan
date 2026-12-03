#pragma once
/**
* @file gpu_real.h
*
* @brief GpuReal, the GPU's working precision, and the math functions for
*        it.
*
* The GPU keeps the particles' state (times, positions, velocities,
* weights) and every tally in double, and does the arithmetic inside a
* step, the background fields and the lookup tables in GpuReal. See the
* GPU precision plan (docs-site/docs/developer/gpu-precision-plan.md) for
* which is which and why.
*
* GpuReal is double unless the build sets FLAN_GPU_REAL_FLOAT (CMake
* option FLAN_GPU_REAL=float). The option exists only while float and
* double are compared; afterwards one is kept and the option is removed,
* and GpuReal stays as the one place that names the precision.
*
* FlanMath holds float and double overloads of the math functions, so a
* function templated on its real type (e.g., the shared *_hd.h functions,
* which the CPU calls with double) calls FlanMath::sqrt(x) and gets the
* float version for a float x. The float versions are the C ones (sqrtf
* and so on), which on the GPU have fast hardware approximations; the
* double versions are the same functions the code calls now, so a double
* build gives the same results. --use_fast_math is not used (see the
* plan).
*/

#include <cmath>

#include "host_device.h"

#ifdef FLAN_GPU_REAL_FLOAT
/// The GPU's working precision: float (FLAN_GPU_REAL=float)
using GpuReal = float;
#else
/// The GPU's working precision: double (FLAN_GPU_REAL=double, the default)
using GpuReal = double;
#endif

/**
* Float and double overloads of the math functions the kernels use, for
* code templated on its real type. Each float version calls the C float
* function (sqrtf, ...), each double version the C double one (sqrt,
* ...), on the host and the device alike.
*/
namespace FlanMath
{
	/// Square root
	FLAN_HD inline float sqrt(const float x) {return ::sqrtf(x);}
	/// Square root
	FLAN_HD inline double sqrt(const double x) {return ::sqrt(x);}

	/// Natural logarithm
	FLAN_HD inline float log(const float x) {return ::logf(x);}
	/// Natural logarithm
	FLAN_HD inline double log(const double x) {return ::log(x);}

	/// log(1 + x), accurate for small x
	FLAN_HD inline float log1p(const float x) {return ::log1pf(x);}
	/// log(1 + x), accurate for small x
	FLAN_HD inline double log1p(const double x) {return ::log1p(x);}

	/// Exponential
	FLAN_HD inline float exp(const float x) {return ::expf(x);}
	/// Exponential
	FLAN_HD inline double exp(const double x) {return ::exp(x);}

	/// exp(x) - 1, accurate for small x
	FLAN_HD inline float expm1(const float x) {return ::expm1f(x);}
	/// exp(x) - 1, accurate for small x
	FLAN_HD inline double expm1(const double x) {return ::expm1(x);}

	/// x to the power y
	FLAN_HD inline float pow(const float x, const float y)
		{return ::powf(x, y);}
	/// x to the power y
	FLAN_HD inline double pow(const double x, const double y)
		{return ::pow(x, y);}

	/// Sine (radians)
	FLAN_HD inline float sin(const float x) {return ::sinf(x);}
	/// Sine (radians)
	FLAN_HD inline double sin(const double x) {return ::sin(x);}

	/// Cosine (radians)
	FLAN_HD inline float cos(const float x) {return ::cosf(x);}
	/// Cosine (radians)
	FLAN_HD inline double cos(const double x) {return ::cos(x);}

	/// Arc cosine (radians)
	FLAN_HD inline float acos(const float x) {return ::acosf(x);}
	/// Arc cosine (radians)
	FLAN_HD inline double acos(const double x) {return ::acos(x);}

	/// Hyperbolic sine
	FLAN_HD inline float sinh(const float x) {return ::sinhf(x);}
	/// Hyperbolic sine
	FLAN_HD inline double sinh(const double x) {return ::sinh(x);}

	/// Absolute value
	FLAN_HD inline float fabs(const float x) {return ::fabsf(x);}
	/// Absolute value
	FLAN_HD inline double fabs(const double x) {return ::fabs(x);}

	/// Smaller of two values (the other one if either is NaN)
	FLAN_HD inline float fmin(const float x, const float y)
		{return ::fminf(x, y);}
	/// Smaller of two values (the other one if either is NaN)
	FLAN_HD inline double fmin(const double x, const double y)
		{return ::fmin(x, y);}

	/// Larger of two values (the other one if either is NaN)
	FLAN_HD inline float fmax(const float x, const float y)
		{return ::fmaxf(x, y);}
	/// Larger of two values (the other one if either is NaN)
	FLAN_HD inline double fmax(const double x, const double y)
		{return ::fmax(x, y);}

	/// Largest integer value not above x
	FLAN_HD inline float floor(const float x) {return ::floorf(x);}
	/// Largest integer value not above x
	FLAN_HD inline double floor(const double x) {return ::floor(x);}

	/// Smallest integer value not below x
	FLAN_HD inline float ceil(const float x) {return ::ceilf(x);}
	/// Smallest integer value not below x
	FLAN_HD inline double ceil(const double x) {return ::ceil(x);}

	/// The magnitude of x with the sign of y
	FLAN_HD inline float copysign(const float x, const float y)
		{return ::copysignf(x, y);}
	/// The magnitude of x with the sign of y
	FLAN_HD inline double copysign(const double x, const double y)
		{return ::copysign(x, y);}
}


/**
* A double-precision value held as two GpuReals, hi + lo, for sums of
* many small changes to a large value done without FP64 instructions.
*
* On a consumer GPU every FP64 instruction, conversions to and from
* double included, costs tens of FP32 ones. A velocity that gets many
* small changes in one kernel (the collision sub-steps) is kept as a
* pair: add() is Knuth's two-sum, which finds the rounding error of hi +
* d exactly and carries it in lo, so the pair keeps about twice
* GpuReal's digits (48 bits in float) whatever the number of additions.
* It is made from a double and turned back into one once per kernel.
* Exactness needs the additions done as written (no reassociation, as
* without --use_fast_math); there are no products to contract.
*
* With GpuReal = double, lo stays at the rounding of a double sum.
*/
struct RealPair
{
	GpuReal hi;	///< The value, rounded to GpuReal
	GpuReal lo;	///< What hi leaves out, |lo| <= half an ulp of hi

	/**
	* Splits a double into a pair.
	*
	* @param v The value.
	* @return hi = v rounded to GpuReal, lo = the rest, rounded.
	*/
	FLAN_HD static RealPair from(const double v)
	{
		const GpuReal hi {static_cast<GpuReal>(v)};
		return {hi, static_cast<GpuReal>(v - static_cast<double>(hi))};
	}

	/**
	* Adds d, carrying the rounding error of hi + d in lo.
	*
	* @param d The change.
	*/
	FLAN_HD void add(const GpuReal d)
	{
		// Two-sum: s + err = hi + d exactly
		const GpuReal s {hi + d};
		const GpuReal d_part {s - hi};
		const GpuReal err {(hi - (s - d_part)) + (d - d_part)};

		// Fast two-sum (|s| >= |lo + err|): put lo back under hi
		const GpuReal l {lo + err};
		const GpuReal t {s + l};
		lo = l - (t - s);
		hi = t;
	}

	/// The value, in double
	FLAN_HD double value() const
		{return static_cast<double>(hi) + static_cast<double>(lo);}
};
