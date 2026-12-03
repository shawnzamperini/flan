/**
* @file  anom_diffusion.cu
*
* @brief The GPU step of the anomalous diffusion.
*
* GPU version of AnomDiffusion::Diffusion::step_cpu. Both call step_one in
* anom_diffusion_hd.h, so the interpolation and the displacement are the
* same code; only where the normals come from differs (one generator per
* slot here, one per OpenMP thread on the CPU), and the precision: the
* GPU's fields, normals and step are GpuReal (gpu_real.h), added to the
* double position.
*/
#include <cuda_runtime.h>
#include <cstdio>

#include "anom_diffusion.cuh"
#include "anom_diffusion_hd.h"
#include "background_device.h"
#include "pcg32.h"
#include "slots_device.h"
#include "zones_hd.h"

namespace AnomDiffusion
{
	/**
	* Kernel that moves each alive, charged particle by one diffusion step,
	* one thread per live slot. A normal is drawn from the slot's generator
	* only for a coefficient above 0, radial first, as on the CPU. Dead
	* slots and neutrals are skipped.
	*
	* @param[in,out] slots_d Particle slots on the device; x, y and z are
	*        updated.
	* @param zones The zones, on the device.
	* @param d The fields (device pointers) and coefficients.
	* @param dt Time step (s).
	* @param rngs_d One generator per slot.
	*/
	__global__ void step_kernel(Slots::SlotsDevice slots_d,
		const Zones::ZonesView zones, const DiffusionViewDevice d, const double dt,
		pcg32* rngs_d)
	{
		// This thread's slot (the next live one, see slot_of_thread)
		const int i {Slots::slot_of_thread(slots_d)};
		if (i < 0) return;

		// Dead particles and neutrals don't diffuse
		if (slots_d.state[i] > 0 || slots_d.q[i] == 0) return;

		pcg32& rng {rngs_d[i]};
		// The step in GpuReal (std_normal draws in it too), added to the
		// double position
		const GpuReal xi_r {d.D_r > 0.0 ? std_normal<GpuReal>(rng)
			: GpuReal(0)};
		const GpuReal xi_b {d.D_b > 0.0 ? std_normal<GpuReal>(rng)
			: GpuReal(0)};
		GpuReal dc[3];
		step_one(d, zones, slots_d.zone[i], slots_d.x[i], slots_d.y[i],
			slots_d.z[i], dt, xi_r, xi_b, dc);
		slots_d.x[i] += dc[0];
		slots_d.y[i] += dc[1];
		slots_d.z[i] += dc[2];
	}

	/**
	* Launches step_kernel to move every alive, charged particle on the GPU
	* by one diffusion step. Uses blocks of 256 threads, one thread per live
	* slot. The launch is asynchronous, except in DEBUG builds, where it
	* waits for the kernel to finish and prints any error.
	*
	* @param[in,out] slots_d Particle slots on the device.
	* @param bkg_d Background on the device, for its zones.
	* @param d The fields on the device (DiffusionDevice::view).
	* @param dt Time step (s).
	* @param rngs_d One generator per slot.
	*/
	void step_gpu(Slots::SlotsDevice& slots_d,
		const Background::BackgroundDevice& bkg_d, const DiffusionViewDevice& d,
		const double dt, pcg32* rngs_d)
	{
		const int blockSize {256};
		const int gridSize {Slots::num_blocks(slots_d, blockSize)};
		if (gridSize == 0) return;	// no live slots

		step_kernel<<<gridSize, blockSize>>>(slots_d, bkg_d.zones, d, dt,
			rngs_d);

#ifdef DEBUG
		cudaError_t err {cudaDeviceSynchronize()};
		if (err != cudaSuccess)
			printf("AnomDiffusion::step_kernel error: %s\n",
				cudaGetErrorString(err));
#endif
	}
}
