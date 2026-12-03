/**
* Tests for the GPU step of the anomalous diffusion (AnomDiffusion::step_gpu,
* Diffusion::to_device).
*
* The GPU and the CPU call the same step_one (anom_diffusion_hd.h), so with
* the same normals they must move a particle the same way. Each slot gets
* its own generator, copied to the device; the host then replays each
* slot's draws from a copy of the same generator and calls step_one
* itself. The positions must agree to rounding, at points all over the
* straight, turned and bent slabs and the multi-zone SOLEDGE3X test case
* (so the ghost cells and zone faces are covered), and neutrals and dead
* slots must not move or draw. The CPU step's statistics are checked in
* test_anom_diffusion_cpu, so agreeing with step_one covers the GPU's too.
*/

#include <cmath>
#include <cuda_runtime.h>
#include <filesystem>
#include <gtest/gtest.h>
#include <string>
#include <unistd.h>
#include <vector>

#include "anom_diffusion.h"
#include "anom_diffusion_hd.h"
#include "background.h"
#include "constants.h"
#include "options.h"
#include "pcg32.h"
#include "read_bkg.h"
#include "read_s3xe.h"
#include "s3x_test_files.h"
#include "slots.h"
#include "slots_device.h"

#include "anom_diffusion.cuh"
#include "gpu_real_tolerance.h"

namespace
{
	/**
	* Puts n particles at random points of the background's zones, steps
	* them once on the GPU and once on the host, and compares. Slots with
	* i % 7 == 3 are neutral and i % 11 == 5 are dead.
	*/
	void compare_gpu_host(const Background::Background& bkg, const double D_r,
		const double D_b)
	{
		constexpr int n {20000};
		const double dt {1e-7};
		Options::Options opts {};
		opts.set_imp_anom_diff_rad(D_r);
		opts.set_imp_anom_diff_binorm(D_b);
		opts.set_imp_time_step(dt);
		const AnomDiffusion::Diffusion diff {bkg, opts, false};
		const auto& zones {bkg.get_zones()};

		// Particles and their generators
		pcg32 place(2024, 1);
		Slots::Slots slots(n);
		slots.set_mass(183.84 * Constants::amu_to_kg);
		std::vector<pcg32> rngs {};
		for (int i {}; i < n; ++i)
		{
			const int zone {static_cast<int>(place.next_double()
				* zones.get_nzones())};
			double c[3];
			for (int d {}; d < 3; ++d)
			{
				const double lo {zones.get_min(zone, d)};
				const double hi {zones.get_max(zone, d)};
				c[d] = lo + place.next_double() * (hi - lo);
			}
			slots.set_zone(i, zone);
			slots.set_x(i, c[0]);
			slots.set_y(i, c[1]);
			slots.set_z(i, c[2]);
			slots.set_q(i, i % 7 == 3 ? 0 : 1 + i % 5);
			slots.set_state(i, i % 11 == 5 ? 1 : 0);
			rngs.push_back(pcg32(1000 + i, i));
		}
		const Slots::Slots before {slots};

		// GPU step
		Background::Background bkg_copy {bkg};
		Background::BackgroundDevice bkg_d {bkg_copy.to_device(0)};
		Slots::SlotsDevice slots_d {slots.to_device(0)};
		AnomDiffusion::DiffusionDevice diff_d {diff.to_device(0)};
		ASSERT_EQ(diff_d.device_id, 0);
		pcg32* rngs_d {};
		ASSERT_EQ(cudaMalloc(&rngs_d, n * sizeof(pcg32)), cudaSuccess);
		ASSERT_EQ(cudaMemcpy(rngs_d, rngs.data(), n * sizeof(pcg32),
			cudaMemcpyHostToDevice), cudaSuccess);

		AnomDiffusion::step_gpu(slots_d, bkg_d, diff_d.view, dt, rngs_d);
		ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);

		slots = slots.to_host(slots_d);
		std::vector<pcg32> rngs_after(n, pcg32(0, 0));
		ASSERT_EQ(cudaMemcpy(rngs_after.data(), rngs_d, n * sizeof(pcg32),
			cudaMemcpyDeviceToHost), cudaSuccess);
		cudaFree(rngs_d);
		AnomDiffusion::free_diffusion(diff_d);
		EXPECT_EQ(diff_d.device_id, -1);
		Slots::free_slots(slots_d, 0);
		Background::free_bkg(bkg_d, 0);

		// The same on the host, slot by slot, in the device's precision:
		// the fields as GpuReal and the draws from std_normal<GpuReal>
		std::vector<std::vector<GpuReal>> fields_r(AnomDiffusion::num_fields);
		AnomDiffusion::DiffusionViewDevice view {};
		view.D_r = diff.D_r();
		view.D_b = diff.D_b();
		for (int f {}; f < AnomDiffusion::num_fields; ++f)
		{
			const auto& data {diff.field(f).get_data()};
			fields_r[f].assign(data.begin(), data.end());
			view.f[f] = fields_r[f].data();
		}
		const Zones::ZonesView& zv {zones.view()};
		int moved {};
		for (int i {}; i < n; ++i)
		{
			pcg32 rng {rngs[i]};
			const double x0[3] {before.x()[i], before.y()[i], before.z()[i]};
			const double got[3] {slots.x()[i], slots.y()[i], slots.z()[i]};
			GpuReal dc[3] {};
			if (before.state()[i] == 0 && before.q()[i] != 0)
			{
				const GpuReal xi_r {D_r > 0.0 ? std_normal<GpuReal>(rng)
					: GpuReal(0)};
				const GpuReal xi_b {D_b > 0.0 ? std_normal<GpuReal>(rng)
					: GpuReal(0)};
				AnomDiffusion::step_one(view, zv, before.zone()[i], x0[0],
					x0[1], x0[2], dt, xi_r, xi_b, dc);
				++moved;
			}
			for (int d {}; d < 3; ++d)
			{
				// Rounding of x0 + dc, and of dc itself (the device may
				// fuse multiply-adds differently, and its float math
				// functions aren't the host's). In float, dc's terms can
				// cancel to a dc smaller than their roundings, so the
				// floor is a few float roundings of a typical term
				// (about 1e-6 here) rather than of x0's
				const double tol {GpuRealTolerance::by_precision(1e-14, 1e-12)
					* (std::abs(x0[d]) + 1.0)
					+ GpuRealTolerance::by_precision(1e-10, 1e-5)
					* std::abs(dc[d])};
				EXPECT_NEAR(got[d], x0[d] + dc[d], tol) << "slot " << i
					<< " zone " << before.zone()[i] << " coordinate " << d;
			}

			// The device generator drew as many as the host's replay
			EXPECT_EQ(rngs_after[i].next_double(), rng.next_double())
				<< "slot " << i;
		}
		EXPECT_GT(moved, n / 2);
	}
}

TEST(AnomDiffusionCUDA, StraightSlab)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	compare_gpu_host(Background::read_bkg(opts), 0.8, 0.3);
}

TEST(AnomDiffusionCUDA, TurnedSlabRadialOnly)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	opts.set_slab_b_angle(20.0);
	compare_gpu_host(Background::read_bkg(opts), 0.8, 0.0);
}

TEST(AnomDiffusionCUDA, BentSlabBinormalOnly)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	opts.set_slab_major_radius(0.5);
	compare_gpu_host(Background::read_bkg(opts), 0.0, 0.5);
}

TEST(AnomDiffusionCUDA, Soledge3x)
{
	const S3XTest::TestMesh mesh {};
	const std::filesystem::path dir {std::filesystem::temp_directory_path()
		/ ("flan_test_anom_diff_cuda_s3x_" + std::to_string(getpid()))};
	std::filesystem::create_directories(dir);
	const int nphi {mesh.nphi};
	S3XTest::write_case(dir.string(), mesh,
		[nphi](const std::string& path)
		{return S3X::read_mesh(path, nphi).zones;});

	Options::Options opts {};
	opts.set_bkg_source("soledge3x");
	opts.set_s3x_dir(dir.string());
	opts.set_s3x_frame_start(0);
	opts.set_s3x_frame_end(1);
	const auto bkg {Background::read_bkg(opts)};
	std::filesystem::remove_all(dir);
	compare_gpu_host(bkg, 1.0, 0.5);
}
