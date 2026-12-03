/**
* @file test_nanbu_angle_cpu.cpp
*
* @brief Tests of Nanbu's scattering angle as 1 - cos chi
*        (Collisions::nanbu_one_minus_cos) and the velocity change
*        (Collisions::nanbu_velocity_change): the same as the cos chi form
*        they replaced, in double; accurate for small angles, where the
*        old form cancelled; float against double for s from 1e-6 to 10;
*        the mean of 1 - cos chi against exp(-s); and the change keeping
*        the relative speed and turning it by chi.
*/
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include <gtest/gtest.h>

#include "collisions_hd.h"
#include "nanbu_angle_test_cases.h"

namespace
{
	/**
	* The form this replaced: cos chi from the inversion, clamped, and
	* 1 - cos chi from that, in double.
	*/
	double old_one_minus_cos(const double s, const double A, double U)
	{
		U = std::max(U, 1.0e-12);
		double c {};
		if (s < 0.02) c = 1.0 + s * std::log(U);
		else if (s > 6.0) c = 2.0 * U - 1.0;
		else c = std::log(std::exp(-A) + 2.0 * U * std::sinh(A)) / A;
		return 1.0 - std::clamp(c, -1.0, 1.0);
	}

	/// Midpoints of n equal parts of [0, 1), as floats
	std::vector<float> u_grid(const int n)
	{
		std::vector<float> u(n);
		for (int k = 0; k < n; ++k)
			u[k] = static_cast<float>((k + 0.5) / n);
		return u;
	}
}


/**
* In double, the new form gives the old one's values, to the old one's
* rounding, in every branch: about 1e-16 of cos chi, divided by A in the
* middle branch (A is about 0.0075 at s = 6).
*/
TEST(NanbuAngle, MatchesOldFormDouble)
{
	for (const double s : {1.0e-4, 0.005, 0.0199, 0.0201, 0.1, 1.0, 4.9,
		5.1, 5.99, 6.01, 8.0})
	{
		const double A {NanbuAngleTest::A_of_s(s)};
		for (const float Uf : u_grid(1000))
		{
			const double U {Uf};
			const double got {Collisions::nanbu_one_minus_cos(s, A, U)};
			EXPECT_NEAR(got, old_one_minus_cos(s, A, U),
				2.0e-15 * (1.0 + 1.0 / A))
				<< "s = " << s << ", U = " << U;
		}
	}
}


/**
* For small angles (U near 1) in the middle branch, the new form matches
* the inversion done in long double, where the old form had lost digits
* to cancellation.
*/
TEST(NanbuAngle, AccurateForSmallAngles)
{
	for (const double s : {0.03, 0.1, 1.0})
	{
		const double A {NanbuAngleTest::A_of_s(s)};
		const long double Al {A};
		for (int k = 10; k <= 40; k += 5)
		{
			const double U {1.0 - std::ldexp(1.0, -k)};
			const long double Ul {U};
			const long double ref {1.0L - std::log(std::exp(-Al)
				+ 2.0L * Ul * std::sinh(Al)) / Al};
			const double got {Collisions::nanbu_one_minus_cos(s, A, U)};
			// The reference keeps about 19 - k * log10(2) digits
			EXPECT_NEAR(got / static_cast<double>(ref), 1.0, 1.0e-6)
				<< "s = " << s << ", 1 - U = 2^-" << k;
		}
	}
}


/**
* Float agrees with double to a few float ulps, for s from 1e-6 to 10,
* including the small angles that cos chi in float would lose.
*/
TEST(NanbuAngle, FloatMatchesDouble)
{
	for (const double s : NanbuAngleTest::s_values())
	{
		const double A {NanbuAngleTest::A_of_s(s)};
		for (const float U : u_grid(2000))
		{
			const double d {Collisions::nanbu_one_minus_cos(s, A,
				static_cast<double>(U))};
			const float f {Collisions::nanbu_one_minus_cos(
				static_cast<float>(s), static_cast<float>(A), U)};
			EXPECT_NEAR(f / d, 1.0, 2.0e-6) << "s = " << s << ", U = " << U;
		}
	}
}


/**
* The mean of 1 - cos chi over U is 1 - exp(-s) (Nanbu's <cos chi> =
* exp(-s)), in float and double: exactly where A is the exact root, and
* to the small-s limit's s / 2 below s = 0.02 and the large-s
* approximation's error above 5.
*/
TEST(NanbuAngle, MeanMatchesExpMinusS)
{
	const std::vector<float> U {u_grid(200000)};
	for (const double s : NanbuAngleTest::s_values())
	{
		const double A {NanbuAngleTest::A_of_s(s)};
		double sum_d {};
		double sum_f {};
		for (const float u : U)
		{
			sum_d += Collisions::nanbu_one_minus_cos(s, A,
				static_cast<double>(u));
			sum_f += Collisions::nanbu_one_minus_cos(static_cast<float>(s),
				static_cast<float>(A), u);
		}
		const double want {-std::expm1(-s)};
		const double mean_d {sum_d / U.size()};
		const double mean_f {sum_f / U.size()};
		// The midpoint rule's error on -log U near 0 is about 1e-5
		double tol {1.0e-4};
		if (s < 0.02) tol += 0.5 * s;
		if (s > 5.0) tol += 0.02;
		EXPECT_NEAR(mean_d / want, 1.0, tol) << "double, s = " << s;
		EXPECT_NEAR(mean_f / mean_d, 1.0, 1.0e-5) << "float, s = " << s;
	}
}


/**
* With mu = 1 the change turns g by chi and keeps its length: g' = g + dv
* has g . g' = |g|^2 (1 - u) and |g'| = |g|, checked through dv itself.
*
* |dv|^2 = 2 u |g|^2 holds to the precision of T for any u. g . dv =
* -u |g|^2 holds to it plus the rounding of h, which is perpendicular to
* g only to about epsilon |g|^2: that leaks epsilon |g|^2 sin chi into
* g . dv, a relative error of about epsilon sqrt(2 / u). It's rounding, so
* it averages away over the random azimuth rather than biasing the
* friction, but for one collision at u = 1e-9 in float it is 0.5%.
*/
template <typename T>
void check_velocity_change(const double rel_tol)
{
	const double g_cases[][3] {{3.0e4, -1.2e4, 5.0e3}, {-2.0e3, 7.0e3,
		1.0e2}, {5.0e3, 0.0, 0.0}, {0.0, 0.0, -4.0e3}};
	for (const auto& g : g_cases)
	{
		const double g_sq {g[0] * g[0] + g[1] * g[1] + g[2] * g[2]};
		for (const double u : {1.0e-9, 1.0e-6, 1.0e-3, 0.3, 1.0, 1.9, 2.0})
		{
			for (const double U_eps : {0.0, 0.1, 0.37, 0.8})
			{
				T dv[3] {};
				Collisions::nanbu_velocity_change(T(g[0]), T(g[1]), T(g[2]),
					T(u), T(1.0), T(U_eps), dv);
				const double g_dot_dv {g[0] * dv[0] + g[1] * dv[1]
					+ g[2] * dv[2]};
				const double dv_sq {static_cast<double>(dv[0]) * dv[0]
					+ static_cast<double>(dv[1]) * dv[1]
					+ static_cast<double>(dv[2]) * dv[2]};
				// g . dv = -u |g|^2
				const double leak {10.0 * std::numeric_limits<T>::epsilon()
					* std::sqrt(2.0 / u)};
				EXPECT_NEAR(-g_dot_dv / g_sq / u, 1.0, rel_tol + leak)
					<< "u = " << u << ", U_eps = " << U_eps;
				// |g + dv|^2 - |g|^2 = 2 g . dv + |dv|^2 = 0, and
				// |dv|^2 = 2 u |g|^2
				EXPECT_NEAR(dv_sq / (2.0 * u * g_sq), 1.0, rel_tol)
					<< "u = " << u << ", U_eps = " << U_eps;
			}
		}
	}
}

TEST(NanbuAngle, VelocityChangeDouble)
{
	check_velocity_change<double>(1.0e-12);
}

TEST(NanbuAngle, VelocityChangeFloat)
{
	check_velocity_change<float>(5.0e-6);
}
