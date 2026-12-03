/**
* @file test_gpu_real_cpu.cpp
*
* @brief Tests of gpu_real.h and pcg32::next_float on the host: each
*        FlanMath overload returns its argument's type, the double ones
*        give what the code calls now, and the float ones agree with them
*        to float precision; next_float is uniform on [0, 1) in steps of
*        2^-24 and takes one draw.
*/
#include <cmath>
#include <type_traits>

#include <gtest/gtest.h>

#include "gpu_real.h"
#include "gpu_real_test_cases.h"
#include "pcg32.h"

// Each overload returns the type it's called with
static_assert(std::is_same_v<decltype(FlanMath::sqrt(1.0f)), float>);
static_assert(std::is_same_v<decltype(FlanMath::sqrt(1.0)), double>);
static_assert(std::is_same_v<decltype(FlanMath::pow(1.0f, 2.0f)), float>);
static_assert(std::is_same_v<decltype(FlanMath::pow(1.0, 2.0)), double>);
static_assert(std::is_same_v<decltype(FlanMath::copysign(1.0f, 2.0f)),
	float>);
// GpuReal follows the build's FLAN_GPU_REAL
#ifdef FLAN_GPU_REAL_FLOAT
static_assert(std::is_same_v<GpuReal, float>);
#else
static_assert(std::is_same_v<GpuReal, double>);
#endif

/**
* Double versions give exactly the std:: functions' results, so code that
* moves to them doesn't change in a double build.
*/
TEST(GpuReal, DoubleMatchesStd)
{
	using namespace GpuRealTest;
	for (const GpuRealTest::Case& c : GpuRealTest::cases())
	{
		const double got {GpuRealTest::eval<double>(c.f, c.x, c.y)};
		double want {};
		switch (c.f)
		{
			case f_sqrt: want = std::sqrt(c.x); break;
			case f_log: want = std::log(c.x); break;
			case f_log1p: want = std::log1p(c.x); break;
			case f_exp: want = std::exp(c.x); break;
			case f_expm1: want = std::expm1(c.x); break;
			case f_pow: want = std::pow(c.x, c.y); break;
			case f_sin: want = std::sin(c.x); break;
			case f_cos: want = std::cos(c.x); break;
			case f_acos: want = std::acos(c.x); break;
			case f_sinh: want = std::sinh(c.x); break;
			case f_fabs: want = std::fabs(c.x); break;
			case f_fmin: want = std::fmin(c.x, c.y); break;
			case f_fmax: want = std::fmax(c.x, c.y); break;
			case f_floor: want = std::floor(c.x); break;
			case f_ceil: want = std::ceil(c.x); break;
			case f_copysign: want = std::copysign(c.x, c.y); break;
		}
		EXPECT_EQ(got, want) << GpuRealTest::func_names[c.f] << "("
			<< c.x << ", " << c.y << ")";
	}
}

/**
* Float versions agree with the double ones to a few float ulps (relative
* 1e-6, or 1e-6 absolute near 0, e.g. cos near pi/2).
*/
TEST(GpuReal, FloatMatchesDouble)
{
	for (const GpuRealTest::Case& c : GpuRealTest::cases())
	{
		const double d {GpuRealTest::eval<double>(c.f, c.x, c.y)};
		const float f {GpuRealTest::eval<float>(c.f,
			static_cast<float>(c.x), static_cast<float>(c.y))};
		EXPECT_NEAR(f, d, 1.0e-6 * std::fmax(1.0, std::fabs(d)))
			<< GpuRealTest::func_names[c.f] << "(" << c.x << ", " << c.y
			<< ")";
	}
}

/**
* next_float takes exactly one next_uint, and is the top 24 bits of it
* times 2^-24.
*/
TEST(GpuReal, NextFloatOneDraw)
{
	pcg32 a {12345, 7};
	pcg32 b {12345, 7};
	for (int i = 0; i < 1000; ++i)
	{
		const float u {a.next_float()};
		const std::uint32_t r {b.next_uint()};
		EXPECT_EQ(u, static_cast<float>(r >> 8) / 16777216.0f);
		EXPECT_EQ(a.state, b.state);
	}
}

/**
* next_float is in [0, 1), on the 2^-24 grid, with the mean and variance
* of a uniform distribution.
*/
TEST(GpuReal, NextFloatUniform)
{
	pcg32 rng {2026, 12};
	const int n {1000000};
	double sum {};
	double sum_sq {};
	float lo {1.0f};
	float hi {0.0f};
	for (int i = 0; i < n; ++i)
	{
		const float u {rng.next_float()};
		ASSERT_GE(u, 0.0f);
		ASSERT_LT(u, 1.0f);
		const double scaled {static_cast<double>(u) * 16777216.0};
		ASSERT_EQ(scaled, std::floor(scaled));
		sum += u;
		sum_sq += static_cast<double>(u) * u;
		lo = std::fmin(lo, u);
		hi = std::fmax(hi, u);
	}
	const double mean {sum / n};
	const double var {sum_sq / n - mean * mean};
	// Standard errors: 0.29 / sqrt(n) for the mean, 0.075 / sqrt(n) for the
	// variance; 5 of them
	EXPECT_NEAR(mean, 0.5, 5.0 * 0.29 / std::sqrt(n));
	EXPECT_NEAR(var, 1.0 / 12.0, 5.0 * 0.075 / std::sqrt(n));
	EXPECT_LT(lo, 1.0e-5f);
	EXPECT_GT(hi, 1.0f - 1.0e-5f);
}

/**
* normal_float has mean 0, variance 1 and a fourth moment of 3, its
* largest values below the 5.8 sigma that 24-bit uniforms allow, and
* uniform<float> and std_normal<float> are next_float and normal_float.
*/
TEST(GpuReal, NormalFloat)
{
	pcg32 rng {7, 11};
	const int n {1000000};
	double m1 {};
	double m2 {};
	double m4 {};
	float largest {};
	for (int i = 0; i < n; ++i)
	{
		const float x {rng.normal_float(0.0f, 1.0f)};
		m1 += x;
		m2 += static_cast<double>(x) * x;
		m4 += static_cast<double>(x) * x * x * x;
		largest = std::fmax(largest, std::fabs(x));
	}
	m1 /= n;
	m2 /= n;
	m4 /= n;
	// Standard errors: 1 / sqrt(n), sqrt(2 / n), sqrt(96 / n); 5 of them
	EXPECT_NEAR(m1, 0.0, 5.0 / std::sqrt(n));
	EXPECT_NEAR(m2, 1.0, 5.0 * std::sqrt(2.0 / n));
	EXPECT_NEAR(m4, 3.0, 5.0 * std::sqrt(96.0 / n));
	EXPECT_LT(largest, 5.8f);
	EXPECT_GT(largest, 4.0f);

	pcg32 a {3, 4};
	pcg32 b {3, 4};
	for (int i = 0; i < 100; ++i)
	{
		EXPECT_EQ(uniform<float>(a), b.next_float());
		EXPECT_EQ(std_normal<float>(a), b.normal_float(0.0f, 1.0f));
		EXPECT_EQ(uniform<double>(a), b.next_double());
		EXPECT_EQ(std_normal<double>(a), b.normal(0.0, 1.0));
	}
}


/**
* RealPair keeps a sum of many small changes to a large value to about
* twice GpuReal's digits: 1e6 changes of order 1 to 1e4 match the same sum
* in double to 1e-6 (each addition loses at most an ulp of lo, about
* 4e-11 in float, and those wander rather than add up), where summing in
* float alone would be off by about 1. It also holds the starting value's
* digits, and gives exactly the double back when nothing is added.
*/
TEST(GpuReal, RealPairSum)
{
	const double start {12345.678901234567};
	EXPECT_EQ(RealPair::from(start).value(), static_cast<GpuReal>(start)
		+ static_cast<double>(static_cast<GpuReal>(start
		- static_cast<double>(static_cast<GpuReal>(start)))));
	EXPECT_NEAR(RealPair::from(start).value(), start, 1e-9);

	pcg32 rng(11, 3);
	RealPair p {RealPair::from(start)};
	double sum {start};
	for (int k = 0; k < 1000000; ++k)
	{
		const GpuReal d {static_cast<GpuReal>(rng.normal(0.0, 1.0))};
		p.add(d);
		sum += static_cast<double>(d);
	}
	EXPECT_NEAR(p.value(), sum, 1e-6);
	EXPECT_LE(std::abs(p.lo), std::abs(p.hi) * 1e-6);
}
