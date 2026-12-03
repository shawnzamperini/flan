#pragma once
/**
* @file nanbu_angle_test_cases.h
*
* @brief A(s) for the Nanbu angle tests, found without the code's table,
*        and the s values the tests sweep.
*/
#include <cmath>
#include <vector>

namespace NanbuAngleTest
{
	/**
	* Nanbu's A(s): the root of coth A - 1/A = exp(-s), by bisection on
	* log A, for 0.01 <= s <= 5, and Nanbu's approximations outside that,
	* as the code does (A = 1/s below, 3 exp(-s) above).
	*
	* @param s Nanbu's s.
	* @return A.
	*/
	inline double A_of_s(const double s)
	{
		if (s < 0.01) return 1.0 / s;
		if (s > 5.0) return 3.0 * std::exp(-s);
		const double target {std::exp(-s)};
		double lo {std::log(1.0e-3)};
		double hi {std::log(1.0e3)};
		for (int i = 0; i < 200; ++i)
		{
			const double mid {0.5 * (lo + hi)};
			const double A {std::exp(mid)};
			// coth A - 1/A increases with A
			if (1.0 / std::tanh(A) - 1.0 / A < target) lo = mid;
			else hi = mid;
		}
		return std::exp(0.5 * (lo + hi));
	}

	/**
	* s from 1e-6 to 10, 4 per decade, avoiding the branch points (0.02,
	* 6) so float and double take the same branch.
	*
	* @return The s values.
	*/
	inline std::vector<double> s_values()
	{
		std::vector<double> s;
		for (int k = 0; k <= 28; ++k)
			s.push_back(1.0e-6 * std::pow(10.0, 0.25 * k + 0.01));
		return s;
	}
}
