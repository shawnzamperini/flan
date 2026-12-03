/**
* @file  openadas_device.h
* @brief Contains structs to hold OpenADAS rate coefficients and the
*        warning counters for device-side access.
*/
#pragma once

#include "gpu_real.h"

namespace OpenADAS
{
	/**
	* Device-side copy of one OpenADAS rate file (ionization or
	* recombination), made by OpenADAS::to_device and freed with free_oa.
	*
	* The values are already converted from the file's log10 units. rates
	* holds one ntemp x ndens table per charge state, one after the other,
	* each indexed by te_index * ndens + ne_index (see get_charge_slice in
	* openadas.cu). In GpuReal, the GPU's working precision (gpu_real.h):
	* OpenADAS::to_device converts them. A rate below float's smallest
	* normal value (1e-38 m^3/s) loses digits or becomes 0, which only
	* happens where the probability it gives is negligible anyway.
	*/
	struct OpenADASDevice
	{
		int device_id;		///< ID of the GPU the arrays are on

		int atomic_number;	///< Atomic number of the element
		int ndens;			///< Number of densities in the table
		int ntemp;			///< Number of temperatures in the table
		int charge_low;		///< Lowest charge in the file (IZ1MIN)
		int charge_high;	///< Highest charge in the file (IZ1MAX)

		// Device pointers
		GpuReal* te;		///< Electron temperatures (eV), size ntemp
		GpuReal* ne;		///< Electron densities (m^-3), size ndens
		GpuReal* rates;		///< Rate coefficients (m^3/s), size ndens *
							///< ntemp * (charge_high - charge_low + 1)

	};  // OpenADASDevice

	/**
	* Device-side counters of how many times the ionization or
	* recombination probability exceeded 1, and of how many particles were
	* killed for exceeding imp_max_time.
	*
	* Allocated once per GPU with alloc_warnings, incremented by
	* ioniz_recomb_kernel (ioniz, recomb) and ImpurityTransport::step_kernel
	* (max_time) every time step, read back with add_warnings_to_host at
	* the end of the run and freed with free_warnings. The boundary fates
	* are kept here too, since they're per-GPU counters with the same life.
	*/
	struct IonizRecombWarningsDevice
	{
		int device_id {};	///< ID of the GPU the counters are on
		int* ioniz {};		///< Single int, number of times the
							///< ionization probability exceeded 1
		int* recomb {};		///< Single int, number of times the
							///< recombination probability exceeded 1
		int* max_time {};	///< Single int, number of particles killed
							///< for exceeding imp_max_time

		/// What happened to the particles at the boundaries
		/// (Boundary::num_fate_indices values, see
		/// Boundary::check_bounds_gpu and add_fates_from_device)
		unsigned long long* fates {};

		/// Counts from the thermal force's skewed sampler, ions then
		/// electrons (2 Collisions::num_skew_counts values, see
		/// Collisions::skew_counts_from_device)
		unsigned long long* skew {};
	};  // IonizRecombWarningsDevice

}  // namespace OpenADAS
