#pragma once

/**
* @file  anom_diffusion.cuh
*
* @brief Header file for anom_diffusion.cu, the GPU step of the anomalous
*        diffusion.
*/
#include <cuda_runtime.h>

#include "anom_diffusion_hd.h"
#include "background_device.h"
#include "pcg32.h"
#include "slots_device.h"


namespace AnomDiffusion
{
	void step_gpu(Slots::SlotsDevice& slots_d,
		const Background::BackgroundDevice& bkg_d, const DiffusionViewDevice& d,
		double dt, pcg32* rngs_d);
}
