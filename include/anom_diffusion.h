#pragma once
/**
* @file anom_diffusion.h
*
* @brief Anomalous cross-field diffusion of the impurities (host side).
*
* On a steady background, Flan stands in for the turbulent transport
* across the field with a random walk (imp_anom_diff_rad and
* imp_anom_diff_binorm). Diffusion holds what the walk needs in every
* cell, worked out once at the start of a run, and steps the particles on
* the CPU, and copies them to a GPU (to_device) for the kernel in
* cuda/anom_diffusion.cu. The per-particle code is in anom_diffusion_hd.h,
* shared by the two.
*/

#include <array>
#include <cstddef>
#include <vector>

#include "anom_diffusion_hd.h"
#include "background.h"
#include "options.h"
#include "pcg32.h"
#include "slots.h"
#include "vectors.h"

namespace AnomDiffusion
{
	/**
	* Whether the anomalous diffusion is on: either coefficient above 0.
	* With both 0 no Diffusion is made and nothing is called, so runs that
	* don't use it are unchanged, bit for bit.
	*
	* @param opts Simulation options.
	* @return True if imp_anom_diff_rad or imp_anom_diff_binorm is above 0.
	*/
	bool enabled(const Options::Options& opts);

	/**
	* A Diffusion's fields on a GPU (Diffusion::to_device): the view's
	* pointers are device pointers. device_id is -1 for none (e.g., when
	* the diffusion is off), so a default one means "no diffusion".
	*/
	struct DiffusionDevice
	{
		/// Fields on the device, in GpuReal, and coefficients
		DiffusionViewDevice view {};
		int device_id {-1};		///< GPU holding them, -1 for none
	};

	void free_diffusion(DiffusionDevice& diffusion_d);

	/**
	* The per-cell fields of the anomalous diffusion and the CPU step.
	*
	* For each cell of the background, from B at its first time frame
	* (diffusion is for steady backgrounds) and the reciprocal basis:
	*
	* - the radial and binormal unit vectors (radial_dirs);
	* - the geometric drifts div(r r) and div((b x r)(b x r)), which a
	*   random walk along directions that change in space needs to match
	*   the diffusion equation dn/dt = div(D grad_perp n) (see build).
	*
	* All are stored as computational components (see DiffusionView), so
	* the step only interpolates and adds them. Their ghost cells are
	* filled like the background's, so interpolation carries on across
	* zone faces.
	*/
	class Diffusion
	{
	private:
		std::array<Vectors::ZonedVector<double>, num_fields> m_fields {};
		double m_D_r {};
		double m_D_b {};

		// Smallest cell width along r and b x r over the cells (m)
		double m_min_width_r {};
		double m_min_width_b {};

		// Cells where B or the radial coordinate's gradient across it is
		// zero, so there are no directions and no diffusion
		long long m_num_no_dirs {};

		void build(const Background::Background& bkg);

	public:
		/**
		* Works out the fields. With verbose, prints the rms step of each
		* direction against the smallest cell width along it (a warning if
		* the step is above a tenth of it), and warns on a Gkeyll
		* background, which already resolves the turbulent transport.
		*
		* @param bkg The background.
		* @param opts Simulation options: the coefficients, the time step,
		*        and bkg_source.
		* @param report Print the report (under its own heading; only rank
		*        0 prints).
		*/
		Diffusion(const Background::Background& bkg,
			const Options::Options& opts, bool report);

		/// The fields and coefficients for step_one
		DiffusionView view() const;

		/// One of the fields (index in the DiffusionView order)
		const Vectors::ZonedVector<double>& field(int n) const;

		double D_r() const;
		double D_b() const;
		double min_width_r() const;
		double min_width_b() const;
		long long num_no_dirs() const;

		/**
		* Moves every alive, charged particle by one diffusion step
		* (step_one), with standard normals from its thread's generator.
		* A normal is only drawn for a coefficient above 0. Neutrals
		* aren't moved: they aren't carried by the turbulence.
		*
		* @param slots Particle slots; positions are updated.
		* @param bkg The background (for its zones).
		* @param dt Time step (s).
		* @param rngs Random number generators, one per OpenMP thread.
		*/
		void step_cpu(Slots::Slots& slots, const Background::Background& bkg,
			double dt, std::vector<pcg32>& rngs) const;

		/**
		* Copies the fields to a GPU. Free with free_diffusion.
		*
		* @param device_id GPU to copy to.
		* @return The copy (device_id -1 in a build without CUDA).
		*/
		DiffusionDevice to_device(int device_id) const;

		/// Bytes the fields take on a GPU, in GpuReal
		std::size_t device_bytes() const;
	};
}
