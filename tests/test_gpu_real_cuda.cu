/**
* @file test_gpu_real_cuda.cu
*
* @brief Tests of gpu_real.h and pcg32::next_float on the GPU: each
*        FlanMath function in double on the device against the host, in
*        float on the device against double on the host, and next_float
*        drawing the same numbers on the device as on the host.
*/
#include <cmath>
#include <vector>

#include <gtest/gtest.h>
#include <cuda_runtime.h>

#include "gpu_real.h"
#include "gpu_real_test_cases.h"
#include "pcg32.h"


/**
* Evaluates each case in double and in float.
*
* @param cases The cases.
* @param out_d Double results, one per case.
* @param out_f Float results, one per case.
* @param n Number of cases.
*/
__global__ void eval_kernel(const GpuRealTest::Case* cases, double* out_d,
	float* out_f, const int n)
{
	const int i {static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x)};
	if (i >= n) return;
	const GpuRealTest::Case c {cases[i]};
	out_d[i] = GpuRealTest::eval<double>(c.f, c.x, c.y);
	out_f[i] = GpuRealTest::eval<float>(c.f, static_cast<float>(c.x),
		static_cast<float>(c.y));
}


/**
* Draws n floats from one generator.
*
* @param seed Seed of the generator.
* @param seq Stream of the generator.
* @param out The draws.
* @param n Number of draws.
*/
__global__ void next_float_kernel(const std::uint64_t seed,
	const std::uint64_t seq, float* out, const int n)
{
	pcg32 rng {seed, seq};
	for (int i = 0; i < n; ++i) out[i] = rng.next_float();
}


/**
* The device's double functions agree with the host's to rounding (CUDA's
* are within 2 ulps of the exact result, as glibc's are), and its float
* ones with double to a few float ulps.
*/
TEST(GpuReal, DeviceMath)
{
	const std::vector<GpuRealTest::Case> cases {GpuRealTest::cases()};
	const int n {static_cast<int>(cases.size())};
	GpuRealTest::Case* cases_d {};
	double* out_d_d {};
	float* out_f_d {};
	ASSERT_EQ(cudaMalloc(&cases_d, n * sizeof(GpuRealTest::Case)),
		cudaSuccess);
	ASSERT_EQ(cudaMalloc(&out_d_d, n * sizeof(double)), cudaSuccess);
	ASSERT_EQ(cudaMalloc(&out_f_d, n * sizeof(float)), cudaSuccess);
	cudaMemcpy(cases_d, cases.data(), n * sizeof(GpuRealTest::Case),
		cudaMemcpyHostToDevice);
	eval_kernel<<<(n + 127) / 128, 128>>>(cases_d, out_d_d, out_f_d, n);
	ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);
	std::vector<double> out_d(n);
	std::vector<float> out_f(n);
	cudaMemcpy(out_d.data(), out_d_d, n * sizeof(double),
		cudaMemcpyDeviceToHost);
	cudaMemcpy(out_f.data(), out_f_d, n * sizeof(float),
		cudaMemcpyDeviceToHost);
	cudaFree(cases_d);
	cudaFree(out_d_d);
	cudaFree(out_f_d);

	for (int i = 0; i < n; ++i)
	{
		const GpuRealTest::Case& c {cases[i]};
		const double host {GpuRealTest::eval<double>(c.f, c.x, c.y)};
		const double scale {std::fmax(1.0, std::fabs(host))};
		EXPECT_NEAR(out_d[i], host, 1.0e-15 * scale)
			<< "double " << GpuRealTest::func_names[c.f] << "(" << c.x
			<< ", " << c.y << ")";
		EXPECT_NEAR(out_f[i], host, 1.0e-6 * scale)
			<< "float " << GpuRealTest::func_names[c.f] << "(" << c.x
			<< ", " << c.y << ")";
	}
}


/**
* next_float draws the same numbers on the device as on the host.
*/
TEST(GpuReal, DeviceNextFloat)
{
	const int n {1000};
	float* out_d {};
	ASSERT_EQ(cudaMalloc(&out_d, n * sizeof(float)), cudaSuccess);
	next_float_kernel<<<1, 1>>>(99, 3, out_d, n);
	ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);
	std::vector<float> out(n);
	cudaMemcpy(out.data(), out_d, n * sizeof(float), cudaMemcpyDeviceToHost);
	cudaFree(out_d);

	pcg32 rng {99, 3};
	for (int i = 0; i < n; ++i) EXPECT_EQ(out[i], rng.next_float()) << i;
}
