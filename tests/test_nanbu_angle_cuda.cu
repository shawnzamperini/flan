/**
* @file test_nanbu_angle_cuda.cu
*
* @brief Nanbu's 1 - cos chi (Collisions::nanbu_one_minus_cos) and the
*        velocity change (Collisions::nanbu_velocity_change) on the GPU,
*        in float and double, against the same functions on the host. The
*        host tests (test_nanbu_angle_cpu) check the functions themselves.
*/
#include <cmath>
#include <vector>

#include <gtest/gtest.h>
#include <cuda_runtime.h>

#include "collisions_hd.h"
#include "nanbu_angle_test_cases.h"

namespace
{
	/// One evaluation: s, A, U for the angle, then g and U_eps for dv
	struct Case
	{
		double s, A, U;
		double g[3];
		double U_eps;
	};

	/// What the kernel returns per case, in both precisions
	struct Result
	{
		double u_d;
		float u_f;
		double dv_d[3];
		float dv_f[3];
	};
}


/**
* Evaluates each case in double and float. dv uses mu = 0.3 and the u of
* the same precision.
*/
__global__ void nanbu_kernel(const Case* cases, Result* out, const int n)
{
	const int i {static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x)};
	if (i >= n) return;
	const Case c {cases[i]};
	Result r {};
	r.u_d = Collisions::nanbu_one_minus_cos(c.s, c.A, c.U);
	r.u_f = Collisions::nanbu_one_minus_cos(static_cast<float>(c.s),
		static_cast<float>(c.A), static_cast<float>(c.U));
	Collisions::nanbu_velocity_change(c.g[0], c.g[1], c.g[2], r.u_d, 0.3,
		c.U_eps, r.dv_d);
	Collisions::nanbu_velocity_change(static_cast<float>(c.g[0]),
		static_cast<float>(c.g[1]), static_cast<float>(c.g[2]), r.u_f, 0.3f,
		static_cast<float>(c.U_eps), r.dv_f);
	out[i] = r;
}


/**
* The device's results match the host's: double to rounding, float to a
* few float ulps (the device's float functions aren't the host's).
*/
TEST(NanbuAngle, DeviceMatchesHost)
{
	std::vector<Case> cases;
	const double g[][3] {{3.0e4, -1.2e4, 5.0e3}, {0.0, 7.0e3, -1.0e2},
		{5.0e3, 0.0, 0.0}};
	int k {};
	for (const double s : NanbuAngleTest::s_values())
	{
		const double A {NanbuAngleTest::A_of_s(s)};
		for (int j = 0; j < 64; ++j, ++k)
		{
			// U from small to near 1, exact in float
			const double U {static_cast<float>((j + 0.5) / 64.0)};
			const double* gk {g[k % 3]};
			cases.push_back({s, A, U, {gk[0], gk[1], gk[2]},
				static_cast<float>((k % 17) / 17.0)});
		}
	}
	const int n {static_cast<int>(cases.size())};

	Case* cases_d {};
	Result* out_d {};
	ASSERT_EQ(cudaMalloc(&cases_d, n * sizeof(Case)), cudaSuccess);
	ASSERT_EQ(cudaMalloc(&out_d, n * sizeof(Result)), cudaSuccess);
	cudaMemcpy(cases_d, cases.data(), n * sizeof(Case),
		cudaMemcpyHostToDevice);
	nanbu_kernel<<<(n + 127) / 128, 128>>>(cases_d, out_d, n);
	ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);
	std::vector<Result> out(n);
	cudaMemcpy(out.data(), out_d, n * sizeof(Result), cudaMemcpyDeviceToHost);
	cudaFree(cases_d);
	cudaFree(out_d);

	for (int i = 0; i < n; ++i)
	{
		const Case& c {cases[i]};
		const double u {Collisions::nanbu_one_minus_cos(c.s, c.A, c.U)};
		double dv[3] {};
		Collisions::nanbu_velocity_change(c.g[0], c.g[1], c.g[2], u, 0.3,
			c.U_eps, dv);
		const double g_mag {std::sqrt(c.g[0] * c.g[0] + c.g[1] * c.g[1]
			+ c.g[2] * c.g[2])};

		EXPECT_NEAR(out[i].u_d / u, 1.0, 1.0e-14)
			<< "double, s = " << c.s << ", U = " << c.U;
		EXPECT_NEAR(out[i].u_f / u, 1.0, 4.0e-6)
			<< "float, s = " << c.s << ", U = " << c.U;
		// dv's components are up to |g| sin chi; compared on that scale
		const double scale {g_mag * std::fmax(u, std::sqrt(u * (2.0 - u)))};
		for (int d = 0; d < 3; ++d)
		{
			EXPECT_NEAR(out[i].dv_d[d], dv[d], 1.0e-13 * scale)
				<< "double, s = " << c.s << ", U = " << c.U << ", d = " << d;
			EXPECT_NEAR(out[i].dv_f[d], dv[d], 1.0e-5 * scale)
				<< "float, s = " << c.s << ", U = " << c.U << ", d = " << d;
		}
	}
}
