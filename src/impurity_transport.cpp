/**
* @file impurity_transport.cpp
* @brief Contains main impurity following loop and wrappers for calling the
*        various steps in following particles.
*/

#include <algorithm>
#include <iomanip>
#include <optional>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <omp.h>
#ifdef __linux__
#include <pthread.h>
#include <sched.h>
#endif
#include <sstream>
#include <thread>
#include <tuple>
#include <vector>

#include "anom_diffusion.h"
#include "background.h"
#include "boris.h"
#include "boundary.h"
#include "collisions.h"
#include "constants.h"
#include "errors.h"
#include "flan_types.h"
#include "impurity_stats.h"
#include "impurity_transport.h"
#include "indices.h"
#include "openadas.h"
#include "options.h"
#include "output.h"
#include "options_device.h"
#include "lifetimes.h"
#include "particle_progress.h"
#include "pcg32.h"
#include "sheath.h"
#include "slots.h"
#include "timer.h"
#include "utilities.h"
#include "vectors.h"

#ifdef USE_CUDA
#include <cuda_runtime.h>
#include "anom_diffusion.cuh"
#include "boris.cuh"
#include "boundary.cuh"
#include "collisions.cuh"
#include "init_rngs.cuh"
#include "impurity_stats.cuh"
#include "impurity_transport.cuh"
#include "openadas.cuh"
#include "slots.cuh"
#endif


namespace ImpurityTransport
{
	/**
	* Finds the background time index and spatial cell indices for every
	* particle in slots (CPU implementation).
	*
	* Time and space are handled differently. The background times are
	* stored at "time centers" rather than on a grid, so the time index is
	* the index of the background time nearest to the particle's time. The
	* spatial coordinates are defined by grid edges, so each spatial index
	* is the index of the cell that contains the particle's x, y and z
	* coordinates. Particles outside the grid are assigned the first or
	* last cell in that dimension.
	*
	* The indices are written back into slots with set_tidx, set_xidx,
	* set_yidx and set_zidx. The loop over particles is parallelized with
	* OpenMP. Every slot is updated, including slots holding dead
	* particles.
	*
	* @param slots Particle slots whose positions are read and whose time
	*              and cell indices are updated.
	* @param bkg Background plasma that provides the time array and the
	*            x, y and z grid edges of the zone each particle is in.
	*/
	void find_containing_cell_cpu(Slots::Slots& slots, 
		const Background::Background& bkg)
	{
		// Variable for the times to avoid repeatedly calling in the loop
		const auto& times = bkg.get_times();

		// Loop through each slot
		#pragma omp parallel for
		for (int i = 0; i < slots.N(); i++)
		{
			// Grid of the zone the particle is in
			const int zone {slots.zone()[i]};
			const auto& grid_x = bkg.get_grid_x(zone);
			const auto& grid_y = bkg.get_grid_y(zone);
			const auto& grid_z = bkg.get_grid_z(zone);

			// We don't have a "time grid" since time is stored at 
			// "time centers", if that helps think about it. So we just find
			// the nearest index for it. The spatial coordinates have a grid
			// so we use that.
			int tidx {Indices::get_nearest_index_cpu(times, slots.t()[i])};

			// Find nearest cell using the grid (unlike time, which uses
			// cell "centers"). 
			int xidx {Indices::get_nearest_cell_index_cpu(grid_x, slots.x()[i])};
			int yidx {Indices::get_nearest_cell_index_cpu(grid_y, slots.y()[i])};
			int zidx {Indices::get_nearest_cell_index_cpu(grid_z, slots.z()[i])};

			slots.set_tidx(i, tidx);
			slots.set_xidx(i, xidx);
			slots.set_yidx(i, yidx);
			slots.set_zidx(i, zidx);
		}
	}

	
	/**
	* Advances every alive particle in slots by one time step (CPU
	* implementation).
	*
	* Each alive particle's time since launch (pt) and background time (t)
	* are increased by dt, and its x, y and z positions are advanced using
	* its current velocity. If the particle's time since launch exceeds the
	* imp_max_time option, the particle is marked dead and max_time_ctr is
	* incremented. The iteration counter of each stepped particle is also
	* incremented. Dead particles are skipped. The loop over particles is
	* parallelized with OpenMP.
	*
	* @param slots Particle slots to advance.
	* @param bkg Background plasma (currently unused).
	* @param opts Simulation options, used for imp_max_time.
	* @param dt Time step (s).
	* @param max_time_ctr Counter of particles that exceeded the maximum
	*                     allowed time. Incremented atomically.
	* @param nsub If given, particles with nsub[i] > 1 were already moved
	*        by Boris::substep_cpu: only their times are advanced.
	*/
	void step_cpu(Slots::Slots& slots, const Background::Background& bkg, 
		const Options::Options& opts, const double dt, int& max_time_ctr,
		const std::vector<int>* nsub = nullptr)
	{

		#pragma omp parallel for
		for (int i=0; i < slots.N(); ++i)
		{
			// Don't step dead particles
			if (slots.state()[i]) continue;

			// Update particle time and time in the background
			slots.set_pt(i, slots.pt()[i] + dt);
			slots.set_t(i, slots.t()[i] + dt);

			// Update curvilinear position, unless sub-stepped near a wall
			if (nsub == nullptr || (*nsub)[i] <= 1)
			{
				slots.set_x(i, slots.x()[i] + slots.vx()[i] * dt);
				slots.set_y(i, slots.y()[i] + slots.vy()[i] * dt);
				slots.set_z(i, slots.z()[i] + slots.vz()[i] * dt);
			}

			// Check if maximum allowed time has been exceeded, setting to
			// dead if so and incrementing counter
			if (slots.pt()[i] > opts.imp_max_time())
			{
				slots.set_state(i, 1);

				#pragma omp atomic
				max_time_ctr++;
			}

			// Update number of iterations (mainly for debugging)
			slots.set_iters(i, slots.iters()[i] + 1);
		}
	}

	
	/**
	* Updates particle charge states from ionization and recombination
	* probabilities (CPU implementation).
	*
	* This is a thin wrapper around OpenADAS::ioniz_recomb, which uses the
	* OpenADAS rate coefficients and the local background plasma to decide
	* whether each particle ionizes or recombines during the time step. The
	* particle charges in slots are modified in place.
	*
	* @param slots Particle slots whose charge states are updated.
	* @param bkg Background plasma that provides the local density and
	*            temperature.
	* @param oa_ioniz OpenADAS ionization rate coefficients (SCD).
	* @param oa_recomb OpenADAS recombination rate coefficients (ACD).
	* @param opts Simulation options, for the charge limit (imp_iz_max_charge).
	* @param dt Time step (s).
	* @param ioniz_warnings Counter of particles whose ionization
	*                       probability exceeded 1.
	* @param recomb_warnings Counter of particles whose recombination
	*                        probability exceeded 1.
	* @param rngs Random number generators, one per OpenMP thread.
	*/
	void ioniz_recomb_cpu(Slots::Slots& slots, 
		const Background::Background& bkg, const OpenADAS::OpenADAS& oa_ioniz,
		const OpenADAS::OpenADAS& oa_recomb, const Options::Options& opts, 
		const double dt, int& ioniz_warnings, int& recomb_warnings, 
		std::vector<pcg32>& rngs)
	{

		// Updates particle charge within
		OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, dt, 
			ioniz_warnings, recomb_warnings, rngs, opts.imp_iz_max_charge());
	}


	/**
	* Applies Coulomb collisions with the background ions and electrons to
	* every particle in slots (CPU implementation).
	*
	* Particle velocities are updated in place with the Nanbu collision
	* model: first collisions with the background ions, then with the
	* electrons.
	*
	* @param slots Particle slots whose velocities are updated.
	* @param bkg Background plasma that provides the ion and electron
	*            properties.
	* @param dt Time step (s).
	* @param opts Simulation options, passed through to the collision
	*             model.
	* @param imp_stats Impurity statistics passed through to the collision
	*                  model.
	* @param rngs Random number generators, one per OpenMP thread.
	*/
	void collision_cpu(Slots::Slots& slots, const Background::Background& bkg, 
		const double dt, const Options::Options& opts, 
		Impurity::Statistics& imp_stats, std::vector<pcg32>& rngs)
	{
		// Update impurity velocity based on Nanbu collision model. Impurity
		// is modified within function. First call is for ions (the false) and
		// second call is for electrons (the true).
		Collisions::nanbu_coll(slots, bkg, opts, false, dt, imp_stats, rngs);

		Collisions::nanbu_coll(slots, bkg, opts, true, dt, imp_stats, rngs);
	}


	// ------------------
	// Wrapper functions
	// ------------------

	/**
	* Finds the background time index and spatial cell indices for every
	* particle, choosing the CPU or GPU implementation.
	*
	* If GPU acceleration is on (use_gpu), find_containing_cell_gpu is called
	* on the device-side slots. Otherwise find_containing_cell_cpu is called
	* on the host-side slots. The GPU branch only exists in CUDA builds.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param bkg Host-side background plasma (used on the CPU path).
	* @param bkg_d Device-side background plasma (used on the GPU path).
	* @param opts Simulation options, used to check whether the GPU is on.
	*/
	void find_containing_cell_wrapper(Slots::Slots& slots, 
		Slots::SlotsDevice& slots_d, const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d, const Options::Options& opts)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0)
		{
			// Defined in impurity_transport.cu
			find_containing_cell_gpu(slots_d, bkg_d);
			return;
		}
#endif

		find_containing_cell_cpu(slots, bkg);
	}


	/**
	* Records the current particle state in the impurity statistics arrays,
	* choosing the CPU or GPU implementation.
	*
	* If GPU acceleration is on (use_gpu), ImpurityStats::record_stats_gpu
	* records into the device-side statistics. Otherwise record_stats_cpu
	* records into the host-side statistics. The GPU branch only exists in
	* CUDA builds.
	*
	* @param imp_stats Host-side impurity statistics (used on the CPU path).
	* @param imp_stats_d Device-side impurity statistics (used on the GPU
	*                    path).
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param opts Simulation options, used to check whether the GPU is on.
	* @param imp_time_step Impurity time step (s).
	*/
	void record_stats_wrapper(Impurity::Statistics& imp_stats, 
		ImpurityStats::StatisticsDevice& imp_stats_d, 
		const Slots::Slots& slots, const Slots::SlotsDevice& slots_d, 
		const Options::Options& opts, const double imp_time_step)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0)
		{
			// Defined in cuda/impurity_stats.cu
			ImpurityStats::record_stats_gpu(imp_stats_d, slots_d, imp_time_step);
			return;
		}
#endif

		// Defined in impurity_stats.cpp
		record_stats_cpu(imp_stats, slots, opts, imp_time_step);
	}


	/**
	* Replaces dead particles in slots with newly launched particles,
	* choosing the CPU or GPU implementation.
	*
	* Dead slots are revived with new particles until either every slot is
	* occupied or there are no particles left to launch. The number of
	* particles launched is subtracted from rem_parts. If GPU acceleration
	* is on (use_gpu), Slots::fill_slots_gpu is called. Otherwise
	* Slots::fill_slots_cpu is called. The GPU branch only exists in CUDA
	* builds.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param rem_parts Number of particles still waiting to be launched.
	*                  Reduced by the number of particles launched.
	* @param bkg Host-side background plasma (used on the CPU path).
	* @param opts Simulation options.
	* @param alive_slots Set to the number of alive particles in slots,
	*                    used for progress printouts.
	* @param rngs Host-side random number generators, one per OpenMP
	*             thread (used on the CPU path).
	* @param rngs_d Device-side random number generators (used on the GPU
	*               path).
	* @param opts_d Device-side simulation options (used on the GPU path).
	* @param bkg_d Device-side background plasma (used on the GPU path).
	* @param source Sputtered source to start particles from, or nullptr
	*               to start them from the imp_*start_opt options (CPU
	*               path).
	* @param source_d The same on the device (GPU path), or nullptr.
	* @param bins Bins of particle age for the lifetimes (CPU path), or
	*        nullptr to keep none.
	* @param tally The lifetimes, added to as slots are refilled (CPU
	*        path), or nullptr.
	*/
	void fill_slots_wrapper(Slots::Slots& slots, Slots::SlotsDevice& slots_d,
		int& rem_parts, const Background::Background& bkg, 
		Options::Options& opts, int& alive_slots, std::vector<pcg32>& rngs,
		pcg32* rngs_d, Options::OptionsDevice* opts_d, 
		const Background::BackgroundDevice& bkg_d,
		const Sputtering::Source* source = nullptr,
		const Sputtering::SourceDevice* source_d = nullptr,
		const Lifetimes::Binning* bins = nullptr,
		Lifetimes::Tally* tally = nullptr)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0) 
		{
			// Defined in cuda/slots.cu. The lifetimes are tallied on the
			// device (Slots::enable_lifetimes_gpu).
			Slots::fill_slots_gpu(slots_d, rem_parts, alive_slots, rngs_d, 
				opts_d, bkg_d, source_d);
			return;
		}
#else
		(void)source_d;
#endif

		// Defined in slots.cpp
		Slots::fill_slots_cpu(slots, rem_parts, alive_slots, bkg, opts, rngs,
			source, bins, tally);
	}


	/**
	* Whether a run fits in a GPU's memory, and if not, a message saying
	* how much it needs. A background too big for one GPU stops the run;
	* keeping only some frames on the device is not done yet. Every GPU holds a whole copy of the background, the
	* statistics and the slots, so adding GPUs doesn't help.
	*
	* The background and statistics dominate for large runs, about 200
	* bytes per cell per frame together. A tenth of the free memory, at
	* least 256 MiB, is kept for the smaller copies (OpenADAS, the
	* sputtering and sheath tables) and CUDA's own work space.
	*
	* @param need What the run needs on each GPU.
	* @param free_bytes Free memory on the GPU (cudaMemGetInfo).
	* @param total_bytes Its total memory.
	* @param device_id The GPU, for the message.
	* @return An empty string if it fits, otherwise the message.
	*/
	std::string gpu_memory_shortfall(const GpuMemoryNeed& need,
		const std::size_t free_bytes, const std::size_t total_bytes,
		const int device_id)
	{
		const std::size_t sum {need.background + need.statistics
			+ need.slots};
		const std::size_t reserve {std::max<std::size_t>(free_bytes / 10,
			std::size_t {256} << 20)};
		if (sum + reserve <= free_bytes) return "";

		auto gib = [](const std::size_t b)
		{
			std::ostringstream os;
			os << std::fixed << std::setprecision(2)
				<< static_cast<double>(b) / (1024.0 * 1024.0 * 1024.0)
				<< " GiB";
			return os.str();
		};
		std::ostringstream msg;
		msg << "This run doesn't fit in GPU " << device_id << "'s memory: it "
			"needs " << gib(sum) << " (background " << gib(need.background)
			<< ", statistics " << gib(need.statistics) << ", particle slots "
			<< gib(need.slots) << "), plus about " << gib(reserve)
			<< " to spare, and the GPU has " << gib(free_bytes) << " free of "
			<< gib(total_bytes) << ". Each GPU holds the whole background "
			"and statistics, so more GPUs don't help. Use fewer background "
			"frames (each frame adds about the same), fewer slots "
			"(slot_cap), or run on the CPU (use_gpu = \"off\").";
		return msg.str();
	}

	/**
	* Works out how many sub-steps each particle needs near a wall this
	* time step (Sheath::Sheath::substeps): 1 for most, more for charged
	* particles that can reach the sheath field.
	*
	* @param slots Particle slots.
	* @param sheath The sheath field.
	* @param dt The time step (s).
	* @param nsub Set to the number of sub-steps of each slot (resized to
	*        the number of slots).
	*/
	void count_substeps_cpu(const Slots::Slots& slots,
		const Sheath::Sheath& sheath, const double dt, std::vector<int>& nsub)
	{
		nsub.assign(slots.N(), 1);
		#pragma omp parallel for
		for (int i = 0; i < slots.N(); ++i)
		{
			if (slots.state()[i] > 0) continue;
			const double q_m {slots.q()[i] * -Constants::charge_e
				/ slots.mass()};
			const double speed {std::sqrt(slots.vX()[i] * slots.vX()[i]
				+ slots.vY()[i] * slots.vY()[i] + slots.vZ()[i]
				* slots.vZ()[i])};
			nsub[i] = sheath.substeps(slots.zone()[i], slots.tidx()[i],
				slots.xidx()[i], slots.yidx()[i], slots.zidx()[i],
				{slots.x()[i], slots.y()[i], slots.z()[i]}, speed, q_m, dt);
		}
	}

	/**
	* Updates particle velocities with the Boris algorithm, choosing the CPU
	* or GPU implementation.
	*
	* If GPU acceleration is on (use_gpu), Boris::update_velocity_gpu is
	* called. Otherwise Boris::update_velocity_cpu is called. The GPU branch
	* only exists in CUDA builds. A negative dt pushes the velocities
	* backward in time, which main_loop uses to offset the starting
	* velocities by half a time step.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param bkg Host-side background plasma (used on the CPU path).
	* @param bkg_d Device-side background plasma (used on the GPU path).
	* @param opts Simulation options.
	* @param dt Time step to advance the velocities by (s).
	* @param sheath If given, the sheath field in front of the walls is
	*        added to the background's (CPU path).
	* @param nsub If given (with sheath), set to each particle's number of
	*        sub-steps near the wall, and those with more than one are
	*        pushed and moved by Boris::substep_cpu. On the GPU path, given
	*        (any vector) to sub-step there too, into slots_d.nsub.
	* @param sheath_d The sheath on this GPU (GPU path), or nullptr.
	*/
	void boris_wrapper(Slots::Slots& slots, 
		Slots::SlotsDevice& slots_d, const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d, const Options::Options& opts,
		const double dt, const Sheath::Sheath* sheath = nullptr,
		std::vector<int>* nsub = nullptr,
		const Sheath::SheathDevice* sheath_d = nullptr)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0) 
		{
			// Defined in cuda/boris.cu
			Boris::update_velocity_gpu(slots_d, bkg_d, dt, sheath_d,
				nsub != nullptr);
			return;
		}
#else
		(void)sheath_d;
#endif

		if (sheath != nullptr && nsub != nullptr)
		{
			count_substeps_cpu(slots, *sheath, dt, *nsub);
			Boris::update_velocity_cpu(slots, bkg, opts, dt, sheath, nsub);
			Boris::substep_cpu(slots, bkg, dt, *sheath, *nsub);
			return;
		}
		Boris::update_velocity_cpu(slots, bkg, opts, dt, sheath);
	}


	/**
	* Checks whether the simulation is finished, choosing the CPU or GPU
	* implementation.
	*
	* The simulation is finished when no particles are waiting to be
	* launched and every particle in slots is dead. If rem_parts is
	* positive, false is returned without checking slots. On the GPU,
	* once fill_slots_gpu has listed the live slots, the host already
	* knows how many there are (SlotsDevice::num_live), and nothing kills
	* a particle between the fill and this check, so no copy from the GPU
	* is needed. Before the first fill, Slots::all_dead_gpu checks the
	* slots on the device, which waits for the GPU. The GPU branch only
	* exists in CUDA builds.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param opts Simulation options, used to check whether the GPU is on.
	* @param rem_parts Number of particles still waiting to be launched.
	* @return True if no particles remain to be launched and every slot is
	*         dead, false otherwise.
	*/
	bool all_dead_wrapper(Slots::Slots& slots, Slots::SlotsDevice& slots_d,
		const Options::Options& opts, int rem_parts)
	{
		// Still particles remaining to be placed into slots, not done yet.
		if (rem_parts > 0) return false;

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0) 
		{
			// The live count from the last fill, or a check on the device
			// if there's no list yet
			if (slots_d.live_indices != nullptr)
				return slots_d.num_live == 0;
			return Slots::all_dead_gpu(slots_d);
		}
#endif

		// For CPU this is just a one-liner. If every entry is not equal
		// to zero (i.e., alive) then they're all dead.
		return std::all_of(slots.state().begin(), slots.state().end(),
			[](int s){return s != 0;});

	}


	/**
	* Checks whether particles have left the time or spatial bounds of the
	* background and handles them, choosing the CPU or GPU implementation.
	*
	* What happens to a particle that crosses a boundary is set by the
	* boundary type options (tbound_type, min_xbound_type, max_xbound_type,
	* etc.) and the zones' face codes. If GPU acceleration is on (use_gpu),
	* Boundary::check_bounds_gpu is called with the same settings
	* (Boundary::make_params). Otherwise Boundary::check_bounds_cpu is
	* called. The GPU branch only exists in CUDA builds.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param bkg Host-side background plasma (used on the CPU path).
	* @param bkg_d Device-side background plasma (used on the GPU path).
	* @param opts Simulation options, which provide the boundary types and
	*             buffers.
	* @param rngs_d Device-side random number generators (used on the GPU
	*               path).
	* @param fates Counts of what happened to particles at the boundaries,
	*              added to on the CPU path only.
	* @param warnings_d Device-side counters, whose fates are added to on
	*        the GPU path.
	* @param deposition Where absorbed particles land on the wall, added to
	*                   if given (CPU path).
	* @param dep_d The same tallies on the device (GPU path), or nullptr.
	* @param self_d Self-sputtering on the device (GPU path), or nullptr.
	*        If a chain reaches sput_self_max_gen there, the run stops as
	*        on the CPU.
	*/
	void check_bounds_wrapper(Slots::Slots& slots, Slots::SlotsDevice& slots_d,
		const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d, 
		const Options::Options& opts, std::vector<pcg32>& rngs, pcg32* rngs_d,
		Boundary::Fates& fates,
		const OpenADAS::IonizRecombWarningsDevice& warnings_d,
		Sputtering::Deposition* deposition = nullptr,
		const Sputtering::DepositionDevice* dep_d = nullptr,
		const Sputtering::SelfDevice* self_d = nullptr)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0)
		{
			// Defined in cuda/boundary.cu. The fates, the deposition and
			// self-sputtering are counted on the GPU (warnings_d.fates,
			// dep_d, self_d) and added to the host's after the run.
			Boundary::check_bounds_gpu(slots_d, bkg_d,
				Boundary::make_params(bkg, opts, bkg_d.chi), rngs_d,
				warnings_d.fates, dep_d, self_d);
			if (self_d != nullptr && Sputtering::avalanche_on_device(*self_d))
			{
				// With this GPU's chains so far, as the CPU's message has
				// its rank's
				const Sputtering::SelfStats st {
					Sputtering::self_stats_from_device(*self_d)};
				Boundary::avalanche_error(opts.sput_self_max_gen(),
					st.chain_multiplication, st.mean_yield, st.mean_energy);
			}
			if (self_d != nullptr
				&& Sputtering::reflect_limit_on_device(*self_d))
			{
				const Sputtering::SelfStats st {
					Sputtering::self_stats_from_device(*self_d)};
				Boundary::reflect_limit_error(opts.sput_reflect_max(),
					st.mean_reflection, st.mean_yield, st.mean_energy);
			}
			return;
		}
#else
		(void)warnings_d;
		(void)dep_d;
		(void)self_d;
#endif

		// Defined in boundary.cpp
		Boundary::check_bounds_cpu(slots, bkg, opts, rngs, fates, deposition);
	}

	
	/**
	* Advances every alive particle by one impurity time step, choosing the
	* CPU or GPU implementation.
	*
	* The time step is the imp_time_step option. If GPU acceleration is on
	* (use_gpu), step_gpu is called. Otherwise step_cpu is called. The GPU
	* branch only exists in CUDA builds. Both paths kill particles that
	* have been followed for longer than the imp_max_time option and count
	* them. The CPU path adds to max_time_ctr directly. The GPU path counts
	* them in warnings_d.max_time on the device, which is added to
	* max_time_ctr with OpenADAS::add_warnings_to_host after the run.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param bkg Host-side background plasma (used on the CPU path).
	* @param bkg_d Device-side background plasma (currently unused).
	* @param opts Simulation options, which provide the time step.
	* @param opts_d Device-side simulation options (used on the GPU path).
	* @param warnings_d Device-side warning counters for this GPU (used on
	*                   the GPU path).
	* @param max_time_ctr Counter of particles that exceeded the maximum
	*                     allowed time (CPU path only).
	* @param nsub If given, the particles sub-stepped near a wall this step
	*        (nsub[i] > 1), which are already moved. On the GPU path, given
	*        if they were sub-stepped there (slots_d.nsub is then set).
	*/
	void step_wrapper(Slots::Slots& slots, Slots::SlotsDevice& slots_d,
		const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d, 
		const Options::Options& opts, const Options::OptionsDevice* opts_d,
		const OpenADAS::IonizRecombWarningsDevice& warnings_d, 
		int& max_time_ctr, const std::vector<int>* nsub = nullptr)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0) 
		{
			// Defined in impurity_transport.cu
			step_gpu(slots_d, opts.imp_time_step(), opts_d, warnings_d.max_time,
				nsub != nullptr);
			return;
		}
#endif

		// Defined above
		step_cpu(slots, bkg, opts, opts.imp_time_step(), max_time_ctr, nsub);
	}


	/**
	* Updates particle charge states from ionization and recombination
	* probabilities, choosing the CPU or GPU implementation.
	*
	* The time step is the imp_time_step option. If GPU acceleration is on
	* (use_gpu), OpenADAS::ioniz_recomb_gpu is called. Otherwise
	* ioniz_recomb_cpu is called. The GPU branch only exists in CUDA builds.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param bkg Host-side background plasma (used on the CPU path).
	* @param bkg_d Device-side background plasma (used on the GPU path).
	* @param oa_ioniz Host-side OpenADAS ionization rate coefficients.
	* @param oa_ioniz_d Device-side OpenADAS ionization rate coefficients.
	* @param oa_recomb Host-side OpenADAS recombination rate coefficients.
	* @param oa_recomb_d Device-side OpenADAS recombination rate
	*                    coefficients.
	* @param opts Simulation options, which provide the time step.
	* @param ioniz_warnings Counter of particles whose ionization
	*                       probability exceeded 1.
	* @param recomb_warnings Counter of particles whose recombination
	*                        probability exceeded 1.
	* @param warnings_d Device-side warning counters (used on the GPU path,
	*                   where ioniz_warnings and recomb_warnings are not
	*                   updated).
	* @param rngs Host-side random number generators, one per OpenMP
	*             thread (used on the CPU path).
	* @param rngs_d Device-side random number generators (used on the GPU
	*               path).
	*/
	void ioniz_recomb_wrapper(Slots::Slots& slots, Slots::SlotsDevice& slots_d,
		const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d, 
		const OpenADAS::OpenADAS& oa_ioniz,
		const OpenADAS::OpenADASDevice& oa_ioniz_d,
		const OpenADAS::OpenADAS& oa_recomb,
		const OpenADAS::OpenADASDevice& oa_recomb_d,
		const Options::Options& opts,
		int& ioniz_warnings, int& recomb_warnings,  
		const OpenADAS::IonizRecombWarningsDevice& warnings_d,
		std::vector<pcg32>& rngs, pcg32* rngs_d)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0) 
		{
			// Defined in openadas.cu
			OpenADAS::ioniz_recomb_gpu(slots_d, bkg_d, oa_ioniz_d, oa_recomb_d, 
				opts.imp_time_step(), warnings_d, rngs_d,
				opts.imp_iz_max_charge());
			return;
		}
#endif

		// Defined above
		ioniz_recomb_cpu(slots, bkg, oa_ioniz, oa_recomb, opts, 
			opts.imp_time_step(), ioniz_warnings, recomb_warnings, rngs);
	}


	/**
	* Applies Coulomb collisions with the background ions and electrons,
	* choosing the CPU or GPU implementation.
	*
	* If GPU acceleration is on (use_gpu), Collisions::collisions_gpu
	* collides with the ions and then the electrons. Otherwise
	* collision_cpu is called, which does the same on the CPU. The GPU
	* branch only exists in CUDA builds.
	*
	* @param slots Host-side particle slots (used on the CPU path).
	* @param slots_d Device-side particle slots (used on the GPU path).
	* @param bkg Host-side background plasma (used on the CPU path).
	* @param bkg_d Device-side background plasma (used on the GPU path).
	* @param opts Simulation options.
	* @param imp_stats Host-side impurity statistics (used on the CPU
	*                  path).
	* @param imp_stats_d Device-side impurity statistics (used on the GPU
	*                    path).
	* @param dt Time step (s).
	* @param rngs Host-side random number generators, one per OpenMP
	*             thread (used on the CPU path).
	* @param rngs_d Device-side random number generators (used on the GPU
	*               path).
	* @param opts_d Device-side simulation options (used on the GPU path).
	* @param skew_d Device-side counters for the thermal force's skewed
	*        sampler (OpenADAS::IonizRecombWarningsDevice::skew, GPU path).
	*/
	void collision_wrapper(Slots::Slots& slots, 
		Slots::SlotsDevice& slots_d, const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d, const Options::Options& opts,
		Impurity::Statistics& imp_stats, 
		ImpurityStats::StatisticsDevice& imp_stats_d, 
		const double dt, std::vector<pcg32>& rngs, pcg32* rngs_d, 
		const Options::OptionsDevice* opts_d, unsigned long long* skew_d)
	{

#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0) 
		{
			// Defined in cuda/collisions.cu: the ions, then the electrons
			Collisions::collisions_gpu(slots_d, bkg_d, dt, imp_stats_d,
				rngs_d, bkg.get_elec_mass_amu(), bkg.get_ion_mass_amu(),
				opts_d, skew_d);
			return;
		}
#else
		(void)skew_d;
#endif

		// The elec/ion distinction is done within
		collision_cpu(slots, bkg, dt, opts, imp_stats, rngs);
	}

	
	/**
	* Turns this rank's warning counters into counted warnings
	* (Output::count_warning) and reports them summed over the ranks
	* (Output::report_counts, which every rank must call).
	*
	* They are: particles that reached imp_max_time, particles whose
	* ionization or recombination probability in a step was above 1 (a
	* sign the time step is too large), and particles that crossed more
	* than Boundary::max_crossings zone faces in one step (a sign the zones
	* aren't connected right, or again of a large time step).
	*
	* @param opts Simulation options, for imp_max_time.
	* @param max_time_ctr Particles that reached imp_max_time.
	* @param ioniz_warnings Particle-steps with an ionization probability
	*        above 1.
	* @param recomb_warnings The same for recombination.
	* @param runaway Particles absorbed for crossing too many zone faces.
	*/
	void count_warnings(const Options::Options& opts, const int max_time_ctr,
		const int ioniz_warnings, const int recomb_warnings,
		const long long runaway)
	{
		Output::count_warning("max_time", max_time_ctr, "{n} particles "
			"reached imp_max_time (" + Output::exact(opts.imp_max_time(), "s")
			+ ") before landing anywhere, so their histories are cut short.");
		Output::count_warning("ionization", ioniz_warnings, "The "
			"ionization probability in a step was above 1 {n} times. Use a "
			"smaller imp_time_step.");
		Output::count_warning("recombination", recomb_warnings, "The "
			"recombination probability in a step was above 1 {n} times. Use "
			"a smaller imp_time_step.");
		Output::count_warning("runaway", runaway, "{n} particles crossed "
			"more than " + std::to_string(Boundary::max_crossings) + " zone "
			"faces in one step and were absorbed. Check the zone "
			"connections, or use a smaller imp_time_step.");
		Output::report_counts();
	}

	/**
	* Moves every alive, charged particle by one anomalous diffusion step,
	* on the GPU (AnomDiffusion::step_gpu) if use_gpu is on and the fields
	* are on the device, otherwise on the CPU
	* (AnomDiffusion::Diffusion::step_cpu).
	*
	* @param slots Host-side particle slots (CPU path).
	* @param slots_d Device-side particle slots (GPU path).
	* @param bkg Host-side background (CPU path).
	* @param bkg_d Device-side background (GPU path).
	* @param opts Simulation options, for use_gpu and the time step.
	* @param rngs One generator per OpenMP thread (CPU path).
	* @param rngs_d One generator per slot (GPU path).
	* @param diffusion The fields on the host, or nullptr (GPU path).
	* @param diffusion_d The fields on the device, or nullptr (CPU path).
	*/
	void anom_diffusion_wrapper(Slots::Slots& slots,
		Slots::SlotsDevice& slots_d, const Background::Background& bkg,
		const Background::BackgroundDevice& bkg_d,
		const Options::Options& opts, std::vector<pcg32>& rngs,
		pcg32* rngs_d, const AnomDiffusion::Diffusion* diffusion,
		const AnomDiffusion::DiffusionDevice* diffusion_d)
	{
#ifdef USE_CUDA
		if (opts.use_gpu_int() > 0 && diffusion_d != nullptr
			&& diffusion_d->device_id >= 0)
		{
			AnomDiffusion::step_gpu(slots_d, bkg_d, diffusion_d->view,
				opts.imp_time_step(), rngs_d);
			return;
		}
#else
		(void)slots_d;
		(void)bkg_d;
		(void)rngs_d;
		(void)diffusion_d;
#endif
		if (diffusion != nullptr)
			diffusion->step_cpu(slots, bkg, opts.imp_time_step(), rngs);
	}

	/**
	* Runs the main particle-following loop until every particle has been
	* launched and followed until it dies.
	*
	* The imp_num particles are split evenly between the MPI ranks, with the
	* remainder going to the last rank. When running on GPUs, each rank's
	* share is split again between its GPUs, with the remainder going to
	* device 0. The slots are then filled, and the starting velocities are
	* pushed back half a time step as the Boris algorithm requires. Each
	* iteration of the loop then:
	*
	* 1. Updates charge states from ionization/recombination (if
	*    imp_iz_recomb is on).
	* 2. Applies collisions (if imp_collisions is on).
	* 3. Updates velocities with the Boris algorithm.
	* 4. Advances particle positions, and adds the anomalous diffusion
	*    step (if imp_anom_diff_rad or imp_anom_diff_binorm is above 0).
	* 5. Checks the time and spatial bounds.
	* 6. Replaces dead particles with new ones.
	* 7. Finds the containing cell of each particle.
	* 8. Records statistics.
	*
	* Each step is timed with a scoped timer. Progress is printed by rank 0
	* and GPU device 0 only.
	*
	* @param slots Host-side particle slots.
	* @param slots_d Device-side particle slots (GPU only).
	* @param bkg Host-side background plasma.
	* @param bkg_d Device-side background plasma (GPU only).
	* @param imp_stats Host-side impurity statistics.
	* @param imp_stats_d Device-side impurity statistics (GPU only).
	* @param oa_ioniz Host-side OpenADAS ionization rate coefficients.
	* @param oa_ioniz_d Device-side OpenADAS ionization rate coefficients
	*                   (GPU only).
	* @param oa_recomb Host-side OpenADAS recombination rate coefficients.
	* @param oa_recomb_d Device-side OpenADAS recombination rate
	*                    coefficients (GPU only).
	* @param opts Simulation options.
	* @param opts_d Device-side simulation options (GPU only).
	* @param timer Timer that accumulates the time spent in each step.
	* @param ioniz_warnings Counter of particles whose ionization
	*                       probability exceeded 1.
	* @param recomb_warnings Counter of particles whose recombination
	*                        probability exceeded 1.
	* @param warnings_d Device-side warning counters (GPU only). On the GPU
	*                   path, ioniz_warnings and recomb_warnings are not
	*                   updated here; the counts are read back at the end of
	*                   the run.
	* @param rngs Host-side random number generators, one per OpenMP
	*             thread (CPU only).
	* @param rngs_d Device-side random number generators (GPU only).
	* @param max_time_ctr Counter of particles that exceeded the maximum
	*                     allowed time.
	* @param source Sputtered source to start particles from, or nullptr
	*               to start them from the imp_*start_opt options (CPU
	*               path; source_d on the GPU).
	* @param deposition Where absorbed particles land on the wall, added to
	*                   if given (CPU path; dep_d on the GPU).
	* @param sheath If given, the sheath field in front of the walls is
	*               added to the push (CPU path; sheath_d on the GPU).
	* @param source_d Sputtered source on the device (GPU only), or
	*                 nullptr.
	* @param dep_d Deposition tallies on the device (GPU only), or nullptr.
	* @param sheath_d The sheath on the device (GPU only), or nullptr.
	* @param self_d Self-sputtering on the device (GPU only), or nullptr.
	* @param diffusion If given, the anomalous diffusion step is taken after
	*        the position step (CPU path; diffusion_d on the GPU).
	* @param diffusion_d The anomalous diffusion's fields on the device (GPU
	*        only), or nullptr.
	* @param progress The progress lines, shared by the GPUs of this rank,
	*        or nullptr for none.
	* @return Counts of what happened to particles at the boundaries (CPU
	*         path only; on the GPU path they're counted on the device, in
	*         warnings_d.fates, and this is all zeros).
	*/
	Boundary::Fates main_loop(Slots::Slots& slots, Slots::SlotsDevice& slots_d,
		const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d, 
		Impurity::Statistics& imp_stats, 
		ImpurityStats::StatisticsDevice& imp_stats_d,
		const OpenADAS::OpenADAS& oa_ioniz, 
		const OpenADAS::OpenADASDevice& oa_ioniz_d, 
		const OpenADAS::OpenADAS& oa_recomb, 
		const OpenADAS::OpenADASDevice& oa_recomb_d, 
		Options::Options& opts, Options::OptionsDevice* opts_d, 
		Timer::Timer& timer, int& ioniz_warnings, int& recomb_warnings, 
		const OpenADAS::IonizRecombWarningsDevice& warnings_d,
		std::vector<pcg32>& rngs, pcg32* rngs_d, int& max_time_ctr,
		const Sputtering::Source* source = nullptr,
		Sputtering::Deposition* deposition = nullptr,
		const Sheath::Sheath* sheath = nullptr,
		const Sputtering::SourceDevice* source_d = nullptr,
		const Sputtering::DepositionDevice* dep_d = nullptr,
		const Sheath::SheathDevice* sheath_d = nullptr,
		const Sputtering::SelfDevice* self_d = nullptr,
		const AnomDiffusion::Diffusion* diffusion = nullptr,
		const AnomDiffusion::DiffusionDevice* diffusion_d = nullptr,
		RunProgress* progress = nullptr)
	{

		// Rank and number of processes
		int rank {};
		int nprocs {};
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
		MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

		// Counts of what happens to particles at the boundaries
		Boundary::Fates fates {};

		// Tracker for number of remaining particles to follow. We divide them
		// evenly between the number of MPI tasks/GPUs
		int parts_per_rank {opts.imp_num() / nprocs};

		// Give last process the remainder.
		if (rank == nprocs - 1) parts_per_rank += opts.imp_num() % nprocs;

		// Assign to remaining particles
		int rem_parts {parts_per_rank};
		
#ifdef USE_CUDA

		if (opts.use_gpu_int() > 0)
		{
			// Now subdivide among GPUs on this rank
			int num_gpus {};
			cudaGetDeviceCount(&num_gpus);

			int parts_per_gpu {rem_parts / num_gpus};
			int extra {rem_parts % num_gpus};

			// Evenly split between GPUs, assigning remainder to first one. I 
			// read somewhere that the first GPU is often the least loaded, but 
			// end of the day not a huge deal where the remainder goes since 
			// the number of GPUs isn't ever that large.
			if (slots_d.device_id == 0) 
				rem_parts = parts_per_gpu + extra;
			else rem_parts = parts_per_gpu;
		}
#endif

		// The progress lines: this device's share, and the lifetimes of its
		// particles for the estimate of the time left (on the CPU tallied
		// here, on the GPU on the device)
		const bool on_gpu {opts.use_gpu_int() > 0};
		const int dev {on_gpu ? slots_d.device_id : 0};
		Lifetimes::Tally tally {};
		const Lifetimes::Binning* bins {progress != nullptr
			? &progress->bins() : nullptr};
		if (progress != nullptr)
		{
			progress->start(dev, rem_parts);
			tally = Lifetimes::Tally {bins->n};
#ifdef USE_CUDA
			if (on_gpu) Slots::enable_lifetimes_gpu(slots_d, *bins);
#endif
		}
		Lifetimes::Tally* cpu_tally {progress != nullptr && !on_gpu
			? &tally : nullptr};

		// Ages of this device's particles, for the progress lines. Returns
		// the oldest live one's.
		const auto scan_ages = [&]()
		{
#ifdef USE_CUDA
			if (on_gpu) return Slots::scan_ages_gpu(slots_d, tally);
#endif
			return Slots::scan_ages_cpu(slots, *bins, tally);
		};

		// Initial fill of slots with particles. alive_slots is used in
		// the progress lines in the loop
		int alive_slots {};
		fill_slots_wrapper(slots, slots_d, rem_parts, bkg, opts, alive_slots, 
			rngs, rngs_d, opts_d, bkg_d, source, source_d, bins, cpu_tally);

		// If for whatever reason the particle is started outside the grid,
		// check bounds to make sure it doesn't cause any chaos.
		check_bounds_wrapper(slots, slots_d, bkg, bkg_d, opts, rngs, rngs_d,
			fates, warnings_d, deposition, dep_d, self_d);

		// Find starting grid index
		find_containing_cell_wrapper(slots, slots_d, bkg, bkg_d, opts);

		// Boris algorithm: The velocity stored in the Slots objects
		// will actually be the velocity at a half timestep earlier, i.e.,
		// at t - dt/2. So we still need to push the particle velocity
		// back by half a time step.
		boris_wrapper(slots, slots_d, bkg, bkg_d, opts, 
			-opts.imp_time_step() / 2.0, sheath, nullptr, sheath_d);

		// Record starting position in statistics arrays
		record_stats_wrapper(imp_stats, imp_stats_d, slots, slots_d, opts, 
			opts.imp_time_step());

		// Sub-steps of each particle near a wall (with the sheath field;
		// on the GPU they're in slots_d.nsub)
		std::vector<int> nsub {};
		const bool substep {sheath != nullptr || (sheath_d != nullptr
			&& sheath_d->device_id >= 0)};

		// Begin loop
		bool all_dead {false};
		while (!all_dead)
		{

			// We create a scope for each step so that we can use a scoped
			// timer to profile the time spent in each step of the loop.
			// A scoped timer is a bit safer because it automatically stops
			// when it goes out of scope.

#ifdef DEBUG
			Output::debug("Wrapper called: Ionization/recombination");
#endif

			// Check for ionization/recombination
			if (opts.imp_iz_recomb_int() > 0)
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::IonRec));
				ioniz_recomb_wrapper(slots, slots_d, bkg, bkg_d, oa_ioniz,
					oa_ioniz_d, oa_recomb, oa_recomb_d, opts, ioniz_warnings,
					recomb_warnings, warnings_d, rngs, rngs_d);
			}

			// Variance reduction
			// To-do

#ifdef DEBUG
			Output::debug("Wrapper called: Collisions");
#endif

			// Collision update
			if (opts.imp_collisions_int() > 0)
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::Coll));
				collision_wrapper(slots, slots_d, bkg, bkg_d, opts,
					imp_stats, imp_stats_d, opts.imp_time_step(), rngs, rngs_d,
					opts_d, warnings_d.skew);
			}

#ifdef DEBUG
			Output::debug("Wrapper called: Boris");
#endif

			// Update velocity (Boris).
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::Boris));
				boris_wrapper(slots, slots_d, bkg, bkg_d, opts, 
					opts.imp_time_step(), sheath, substep ? &nsub : nullptr,
					sheath_d);
			}

#ifdef DEBUG
			Output::debug("Wrapper called: Step");
#endif

			// Perform particle step
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::Step));
				step_wrapper(slots, slots_d, bkg, bkg_d, opts, opts_d, 
					warnings_d, max_time_ctr, substep ? &nsub : nullptr);
			}

			// Anomalous diffusion across the field. After the position
			// step, so the Boris push before it had positions that match
			// the cell indices, and before the bounds check, which handles
			// any face or zone the step crosses.
			if (diffusion != nullptr || (diffusion_d != nullptr
				&& diffusion_d->device_id >= 0))
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::Diffusion));
				anom_diffusion_wrapper(slots, slots_d, bkg, bkg_d, opts,
					rngs, rngs_d, diffusion, diffusion_d);
			}

#ifdef DEBUG
			Output::debug("Wrapper called: Bounds");
#endif

			// Bounds checking
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::Bounds));
				check_bounds_wrapper(slots, slots_d, bkg, bkg_d, opts, rngs, 
					rngs_d, fates, warnings_d, deposition, dep_d, self_d);
			}

#ifdef DEBUG
			Output::debug("Wrapper called: Fill slots");
#endif

			// Replace dead particles
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::FillSlots));
				fill_slots_wrapper(slots, slots_d, rem_parts, bkg, opts, 
					alive_slots, rngs, rngs_d, opts_d, bkg_d, source, source_d,
					bins, cpu_tally);
			}

#ifdef DEBUG
			Output::debug("Wrapper called: Find cell");
#endif

			// Update particle indices
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::FindCell));
				find_containing_cell_wrapper(slots, slots_d, bkg, bkg_d, opts);
			}

#ifdef DEBUG
			Output::debug("Wrapper called: Record statistics");
#endif

			// Record statistics
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::Record));
				record_stats_wrapper(imp_stats, imp_stats_d, slots, slots_d, 
					opts, opts.imp_time_step());
			}

			// Progress, for this rank only (no MPI communication). When a
			// line is due, the slots are scanned for their ages.
			if (progress != nullptr && progress->pass(dev, rem_parts,
				alive_slots))
			{
				const double oldest {scan_ages()};
				progress->post(dev, tally, oldest);
			}

#ifdef DEBUG
			Output::debug("Wrapper called: All dead");
#endif

			// Check if all the particles in slots are dead. If this happens
			// after fill_slots, it means there were no more alive particles
			// to swap in and all the remaining ones are dead. So we're done.
			// On the GPU this uses the live count from the fill, so it
			// doesn't wait for the GPU (all_dead_wrapper).
			{
				Timer::ScopedTimer t(timer.acc(Timer::Section::AllDead));
				all_dead = all_dead_wrapper(slots, slots_d, opts, rem_parts);
			}

			// Intermittent save
			// To-do

		}  // while (!all_dead)

		// The last of the lifetimes, then the final line once every device
		// is done
		if (progress != nullptr)
		{
			scan_ages();
			progress->finish(dev, tally);
		}

		return fates;
	}  // main_loop

#ifdef USE_CUDA

	/**
	* Pins the worker thread for one GPU to its own share of the cores.
	*
	* With OpenMP thread binding on (OMP_PROC_BIND, as in the Perlmutter
	* job scripts), the thread that starts the workers is bound to a single
	* core, and a std::thread starts with its creator's binding. Every GPU
	* worker would then share that one core, and since each spends most of
	* a step waiting on its GPU in cudaMemcpy, which keeps a core busy,
	* they slow each other down. Each worker is given the OpenMP place
	* (OMP_PLACES) at dev / num_gpus of the way through the list, the way
	* OMP_PROC_BIND=spread places threads. Without binding (no places),
	* the threads are left free to run anywhere.
	*
	* @param t The worker's thread.
	* @param dev Its GPU.
	* @param num_gpus Number of GPU workers.
	*/
	void pin_gpu_worker([[maybe_unused]] std::thread& t,
		[[maybe_unused]] const int dev, [[maybe_unused]] const int num_gpus)
	{
#ifdef __linux__
		const int nplaces {omp_get_num_places()};
		if (nplaces <= 0) return;
		const int place {dev * nplaces / num_gpus};
		std::vector<int> procs (omp_get_place_num_procs(place));
		omp_get_place_proc_ids(place, procs.data());
		cpu_set_t set;
		CPU_ZERO(&set);
		for (const int p : procs) CPU_SET(p, &set);
		pthread_setaffinity_np(t.native_handle(), sizeof(set), &set);
#endif
	}

	/**
	* Runs main_loop on a single GPU from its own host thread.
	*
	* follow_impurities starts one of these per GPU so the GPUs run
	* concurrently. The thread first selects the GPU given by
	* slots_d.device_id, then calls main_loop with that GPU's device-side
	* data. An empty host-side RNG vector is passed because it is not used
	* on the GPU path. Only defined in CUDA builds.
	*
	* @param slots Host-side particle slots.
	* @param slots_d Device-side particle slots for this GPU.
	* @param bkg Host-side background plasma.
	* @param bkg_d Device-side background plasma for this GPU.
	* @param imp_stats Host-side impurity statistics.
	* @param imp_stats_d Device-side impurity statistics for this GPU.
	* @param oa_ioniz Host-side OpenADAS ionization rate coefficients.
	* @param oa_ioniz_d Device-side OpenADAS ionization rate coefficients
	*                   for this GPU.
	* @param oa_recomb Host-side OpenADAS recombination rate coefficients.
	* @param oa_recomb_d Device-side OpenADAS recombination rate
	*                    coefficients for this GPU.
	* @param opts Simulation options.
	* @param timer Timer for this GPU.
	* @param ioniz_warnings Counter of particles whose ionization
	*                       probability exceeded 1.
	* @param recomb_warnings Counter of particles whose recombination
	*                        probability exceeded 1.
	* @param warnings_d Device-side ionization/recombination warning
	*                   counters for this GPU.
	* @param rngs_d Device-side random number generators for this GPU.
	* @param opts_d Device-side simulation options for this GPU.
	* @param max_time_ctr Counter of particles that exceeded the maximum
	*                     allowed time.
	* @param source_d Sputtered source on this GPU, or nullptr.
	* @param dep_d Deposition tallies on this GPU, or nullptr.
	* @param sheath_d The sheath on this GPU, or nullptr.
	* @param self_d Self-sputtering on this GPU, or nullptr.
	* @param diffusion_d The anomalous diffusion's fields on this GPU, or
	*        nullptr.
	* @param progress The progress lines, shared by this rank's GPUs.
	*/
	void gpu_worker(Slots::Slots& slots, Slots::SlotsDevice& slots_d,
		const Background::Background& bkg, 
		const Background::BackgroundDevice& bkg_d,
		Impurity::Statistics& imp_stats, 
		ImpurityStats::StatisticsDevice& imp_stats_d,
		const OpenADAS::OpenADAS& oa_ioniz, 
		const OpenADAS::OpenADASDevice& oa_ioniz_d, 
		const OpenADAS::OpenADAS& oa_recomb, 
		const OpenADAS::OpenADASDevice& oa_recomb_d, 
		Options::Options& opts, Timer::Timer& timer, int& ioniz_warnings, 
		int& recomb_warnings, 
		const OpenADAS::IonizRecombWarningsDevice& warnings_d,
		pcg32* rngs_d, Options::OptionsDevice* opts_d,
		int& max_time_ctr, const Sputtering::SourceDevice* source_d,
		const Sputtering::DepositionDevice* dep_d,
		const Sheath::SheathDevice* sheath_d,
		const Sputtering::SelfDevice* self_d,
		const AnomDiffusion::DiffusionDevice* diffusion_d,
		RunProgress* progress)
	{
		// Not used, so just dummying
		std::vector<pcg32> rngs;

		cudaSetDevice(slots_d.device_id);   // THIS THREAD USES THIS GPU
		main_loop(slots, slots_d, bkg, bkg_d, imp_stats, imp_stats_d, oa_ioniz, 
			oa_ioniz_d, oa_recomb, oa_recomb_d, opts, opts_d, timer, 
			ioniz_warnings, recomb_warnings, warnings_d, rngs, rngs_d, 
			max_time_ctr, nullptr, nullptr, nullptr, source_d, dep_d,
			sheath_d, self_d, nullptr, diffusion_d, progress);
	}

#endif

	/**
	* Follows every impurity particle through the background plasma and
	* returns the accumulated statistics.
	*
	* This is the top-level driver for impurity transport. It sets up the
	* impurity statistics arrays, loads the OpenADAS rate coefficients (one
	* MPI rank at a time, to avoid every rank reading the same files at
	* once) and allocates the particle slots, with min(slot_cap, imp_num)
	* slots. All slots start dead so the first fill launches particles into
	* them.
	*
	* On GPUs, the data is copied to each GPU, a random number generator is
	* set up for each GPU thread, and gpu_worker runs main_loop on every GPU
	* concurrently. The statistics and timers from each GPU are then combined
	* and the device memory is freed. On CPUs, one random number generator
	* is created per OpenMP thread and main_loop is called directly. If GPU
	* acceleration was requested in a build without CUDA, it is turned off.
	*
	* If the seed option is negative, random number generators are seeded
	* from the clock so each run is different. Otherwise the seed option is
	* used. In both cases the MPI rank is added to the seed so each rank
	* gets a different sequence.
	*
	* @param bkg Background plasma to follow the particles through.
	* @param opts Simulation options. use_gpu may be turned off if Flan was
	*             built without GPU support.
	* @param timer Timer that accumulates the time spent in each step.
	* @param source Sputtered source to start particles from, or nullptr
	*        (the default) to start them from the imp_*start_opt options.
	* @param deposition If given, where absorbed particles land on the wall
	*        is added to it.
	* @param fates_out If given, set to what happened to the particles,
	*        summed over every rank, on rank 0.
	* @param sheath If given, the sheath field in front of the walls is
	*        added to the push, with near-wall sub-steps.
	* @return Impurity statistics accumulated from every particle followed
	*         on this rank.
	*/
	Impurity::Statistics follow_impurities(Background::Background& bkg, 
		Options::Options& opts, Timer::Timer& timer,
		const Sputtering::Source* source, Sputtering::Deposition* deposition,
		Boundary::Fates* fates_out, const Sheath::Sheath* sheath)
	{
		
#ifdef DEBUG
		Output::debug("Debug build: the GPU synchronizes after each wrapper "
			"call, and each call is printed.");
#endif

		// An lcfs z boundary splits the domain into core (x < lcfs_x) and
		// SOL (x >= lcfs_x), assuming x increases outward. lcfs_x defaults
		// to 0.0, so make sure it was actually set to something inside the
		// domain. Otherwise every particle would be treated as all core or
		// all SOL. The bound types only apply to single-zone backgrounds
		// (SOLEDGE3X takes its faces from the mesh), so the x range is that
		// of zone 0.
		if ((opts.min_zbound_type_int() == 3 || opts.max_zbound_type_int() == 3)
			&& bkg.get_zones().get_nzones() == 1)
		{
			const double x_min {static_cast<double>(bkg.get_x_min(0))};
			const double x_max {static_cast<double>(bkg.get_x_max(0))};
			if (opts.lcfs_x() <= x_min || opts.lcfs_x() >= x_max)
			{
				std::ostringstream msg;
				msg << "lcfs_x = " << opts.lcfs_x() << " is not inside the "
					<< "background x range (" << x_min << ", " << x_max 
					<< "), but the z boundaries are lcfs. Set lcfs_x to the "
					<< "x coordinate of the last closed flux surface.";
				Errors::fatal_error(msg.str());
			}
		}

		// Rank and number of processes
		int rank {};
		int nprocs {};
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
		MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

		// Anomalous diffusion, if on: the fields are worked out here, on
		// the host, and copied to each GPU below
		std::optional<AnomDiffusion::Diffusion> diffusion {};
		if (AnomDiffusion::enabled(opts))
		{
			diffusion.emplace(bkg, opts, rank == 0);
		}

		// Initialize particle statistics vectors, all contained within a
		// Statistics object. 
		Impurity::Statistics imp_stats {bkg};

		// Load OpenADAS data needed for ionization/recombination rates if
		// ionization/recombination is on. Believe it or not, this is the
		// preferred way to do this in C++.
		// We only want one MPI process to do this at a time since it involves
		// reading the ADAS files, and having different processes all reading
		// the same file could cause slow downs. Really minor impact though.
		OpenADAS::OpenADAS oa_ioniz {};
		OpenADAS::OpenADAS oa_recomb {};
		for (int r {}; r < nprocs; r++)
		{
			if (rank == r)
			{
				oa_ioniz = opts.imp_iz_recomb_int() == 1 
					? OpenADAS::OpenADAS(opts.openadas_root(), 
					opts.openadas_year(), opts.imp_atom_num(), "scd") 
					: OpenADAS::OpenADAS();
				oa_recomb = opts.imp_iz_recomb_int() == 1 
					? OpenADAS::OpenADAS(opts.openadas_root(), 
					opts.openadas_year(), opts.imp_atom_num(), "acd") 
					: OpenADAS::OpenADAS();
			}

			// Everyone waits before next rank runs
			MPI_Barrier(MPI_COMM_WORLD);
		}

		// What the rates are and the range of their tables, since outside
		// it they're held at the table's edge
		if (opts.imp_iz_recomb_int() == 1)
		{
			const auto& te {oa_ioniz.te()};
			const auto& ne {oa_ioniz.ne()};
			Output::section("Atomic data");
			Output::field("Rates", "OpenADAS year " + std::to_string(
				opts.openadas_year()) + " for " + Output::element(
				opts.imp_atom_num()) + ": ionization (" + Output::file_name(
				oa_ioniz.path()) + "), recombination (" + Output::file_name(
				oa_recomb.path()) + ")");
			if (!te.empty() && !ne.empty())
			{
				using Output::exact;
				Output::field("Table range", Output::together("Te = "
					+ exact(te.front()) + " to " + exact(te.back(), "eV"))
					+ ", " + Output::together("ne = " + exact(ne.front())
					+ " to " + exact(ne.back(), "m^-3")));
			}
			Output::field("Directory", Output::together(
				opts.openadas_root()), Output::Level::verbose);
		}

		// Used to keep track of when the ionization/recombination probability
		// is greater than 1 (from too large a time step).
		int ioniz_warnings {};
		int recomb_warnings {};

		// Counter to see how many particles exceed the maximum alotted time
		// (in plasma time)
		int max_time_ctr {};

		// Slot capacity, 2^20 seems reasonable but can be adjusted. The larger
		// the better (probably). The motivation for this is to alleviate 
		// memory pressure, since you could theoretically want to follow
		// millions or billions of particles, and allocating them all at once
		// is wasteful and could cause you to run out of memory.
		//constexpr int slot_cap = 1048576;  
		int nslots {std::min(opts.slot_cap(), opts.imp_num())};
		Output::section("Following impurities");
		Output::field("Slots", Output::count(nslots) + " particles followed "
			"at once (slot_cap)", Output::Level::verbose);
		Slots::Slots slots {nslots};

		// All particles assumed to have same mass and atomic number.
		slots.set_mass(opts.imp_mass_amu() * Constants::amu_to_kg);
		slots.set_Z(opts.imp_atom_num());

		// Set all particles to dead so that we can pass through the slot
		// filling logic that will assign initial conditions. pt < 0 says
		// there was no particle in the slot, so it has no lifetime to
		// tally (see Lifetimes).
		for (int i {}; i < slots.N(); ++i)
		{
			slots.set_state(i, 1);
			slots.set_pt(i, -1.0);
		}

		// This rank's share of the particles, as main_loop splits them
		std::int64_t rank_parts {opts.imp_num() / nprocs};
		if (rank == nprocs - 1) rank_parts += opts.imp_num() % nprocs;
		if (nprocs > 1)
		{
			Output::info("Progress of rank 0, which follows "
				+ Output::count(rank_parts) + " of the "
				+ Output::count(opts.imp_num()) + " particles.");
		}
		const Lifetimes::Binning life_bins {Lifetimes::make_binning(
			opts.imp_time_step(), opts.imp_max_time())};

#ifdef USE_CUDA

		// Get number of GPUs
		int num_gpus {};
		if (opts.use_gpu_int() > 0)
		{
			// A GPU that can't be seen (none on the node, or the driver
			// unavailable for a moment) would otherwise give 0 GPUs and a
			// run that follows no particles but finishes normally
			Errors::check_cuda(cudaGetDeviceCount(&num_gpus),
				"use_gpu is on, but counting the GPUs");
			if (num_gpus < 1)
			{
				Errors::fatal_error("use_gpu is on, but no GPU was found.");
			}
		}

		if (opts.use_gpu_int() > 0)
		{

			Output::debug("Copying the data to the GPUs.");

			// Create device-side structs on each GPU if using GPUs
			std::vector<Slots::SlotsDevice> gpu_slots;
			std::vector<ImpurityStats::StatisticsDevice> gpu_stats;
			std::vector<Background::BackgroundDevice> gpu_bkgs;
			std::vector<OpenADAS::OpenADASDevice> gpu_oa_izs;
			std::vector<OpenADAS::OpenADASDevice> gpu_oa_rcs;
			std::vector<Options::OptionsDevice*> gpu_opts;
			std::vector<pcg32*> gpu_rngs;
			std::vector<OpenADAS::IonizRecombWarningsDevice> gpu_warnings;
			std::vector<Timer::Timer> gpu_timers;
			std::vector<Sputtering::SourceDevice> gpu_sources(num_gpus);
			std::vector<Sputtering::DepositionDevice> gpu_deps(num_gpus);
			std::vector<Sheath::SheathDevice> gpu_sheaths(num_gpus);
			std::vector<Sputtering::SelfDevice> gpu_selfs(num_gpus);
			std::vector<AnomDiffusion::DiffusionDevice> gpu_diffs(num_gpus);
			Sputtering::SelfSource* self {deposition != nullptr
				? deposition->self() : nullptr};

			// Stop before copying anything if the run won't fit on a GPU.
			// Each slot has about 25 arrays of 8 bytes or less, an index,
			// its sub-step count, a 16-byte generator and 96 bytes of
			// plasma values for the collisions: 384 bytes is above that.
			GpuMemoryNeed need {};
			need.background = bkg.device_bytes()
				+ (diffusion ? diffusion->device_bytes() : 0);
			need.statistics = imp_stats.device_bytes();
			need.slots = static_cast<std::size_t>(slots.N()) * 384;
			for (int dev = 0; dev < num_gpus; dev++)
			{
				std::size_t free_bytes {};
				std::size_t total_bytes {};
				Errors::check_cuda(cudaSetDevice(dev), "follow_impurities");
				Errors::check_cuda(cudaMemGetInfo(&free_bytes, &total_bytes),
					"follow_impurities");
				const std::string shortfall {gpu_memory_shortfall(need,
					free_bytes, total_bytes, dev)};
				if (!shortfall.empty()) Errors::fatal_error(shortfall);
				if (dev == 0)
				{
					using Output::bytes;
					Output::field("GPU memory", bytes(need.background)
						+ " background, " + bytes(need.statistics)
						+ " statistics, " + bytes(need.slots) + " slots, on "
						"each GPU (" + bytes(free_bytes) + " free of "
						+ bytes(total_bytes) + ")", Output::Level::verbose);
				}
			}

			for (int dev = 0; dev < num_gpus; dev++) 
			{
				// The sputtered source and the deposition tallies, if
				// there are any: each GPU starts its atoms from its own
				// copy of the source and tallies its own landings
				if (source != nullptr)
					gpu_sources[dev] = source->to_device(dev, opts.imp_num());
				if (deposition != nullptr)
					gpu_deps[dev] = deposition->to_device(dev);
				if (self != nullptr)
					gpu_selfs[dev] = self->to_device(dev, &gpu_deps[dev]);
				if (sheath != nullptr)
					gpu_sheaths[dev] = sheath->to_device(dev);
				if (diffusion)
					gpu_diffs[dev] = diffusion->to_device(dev);

				gpu_slots.push_back(slots.to_device(dev));
				gpu_stats.push_back(imp_stats.to_device(dev));
				gpu_bkgs.push_back(bkg.to_device(dev));
				gpu_oa_izs.push_back(oa_ioniz.to_device(dev));
				gpu_oa_rcs.push_back(oa_recomb.to_device(dev));
				gpu_warnings.push_back(OpenADAS::alloc_warnings(dev));

				// Note that we are storing OptionsDevice* here. It's treated
				// differently since there aren't arrays to be copied, so 
				// instead of copying a struct of multiple device-side pointers
				// each kernel call, we copy a single pointer to a device-side
				// struct. I think this optimization is negligible, but
				// whatever had to pick something.
				gpu_opts.push_back(opts.to_device(dev));

				// Initialize RNGs for each GPU thread. Uses the just
				// allocated slots on the GPU. gpu_rngs is a vector of PCG32
				// arrays. 
				// If seed is negative (default), initialize the base seed from the
				// clock so each run is different. MPI ranks are distinguished 
				// through the seed, threads are distinguished through the 
				// PCG stream, and GPU are distinguished by the number (dev).
				uint64_t seed {};
				if (opts.seed() < 0)
				{
					// Nanoseconds since epoch, mixed with rank and thread ID
					seed = static_cast<uint64_t>(
						std::chrono::high_resolution_clock::now().time_since_epoch()
						.count()) + rank * num_gpus + dev;
				}
				else
				{
						seed = static_cast<uint64_t>(opts.seed()) + rank 
							* num_gpus + dev;
				}

				gpu_rngs.push_back(init_rngs_cuda(gpu_slots[dev], seed));

				// Each GPU gets it own timer
				gpu_timers.push_back(Timer::Timer());
			}

			// The progress lines, which the GPUs' threads share
			RunProgress progress(rank_parts, opts.print_interval(), num_gpus,
				life_bins, opts.imp_max_time());

			// Spawn threads to launch main_loop on each available GPU
			std::vector<std::thread> threads;
			for (int dev = 0; dev < num_gpus; dev++) 
			{

				// Start a GPU worker on each thread. std::ref is used here 
				// because std::thread copies by default, which isn't necessary
				// or desirable for these larger objects.
				threads.emplace_back(gpu_worker, std::ref(slots), 
					std::ref(gpu_slots[dev]), std::ref(bkg), 
					std::ref(gpu_bkgs[dev]), std::ref(imp_stats), 
					std::ref(gpu_stats[dev]), 
					std::ref(oa_ioniz), std::ref(gpu_oa_izs[dev]), 
					std::ref(oa_recomb), std::ref(gpu_oa_rcs[dev]), 
					std::ref(opts), std::ref(gpu_timers[dev]), 
					std::ref(ioniz_warnings), std::ref(recomb_warnings), 
					std::ref(gpu_warnings[dev]),
					std::ref(gpu_rngs[dev]), std::ref(gpu_opts[dev]), 
					std::ref(max_time_ctr),
					source != nullptr ? &gpu_sources[dev] : nullptr,
					deposition != nullptr ? &gpu_deps[dev] : nullptr,
					sheath != nullptr ? &gpu_sheaths[dev] : nullptr,
					self != nullptr ? &gpu_selfs[dev] : nullptr,
					diffusion ? &gpu_diffs[dev] : nullptr, &progress);
				pin_gpu_worker(threads.back(), dev, num_gpus);
			}

			// Wait for all threads to finish
			for (auto& t : threads) {
				t.join();
			}

			Boundary::Fates gpu_fates {};
			for (int dev = 0; dev < num_gpus; dev++) 
			{
				// Reduce GPU stats
				imp_stats.add_stats_device(gpu_stats[dev], dev);

				// Combine timers into initial one
				timer.merge(gpu_timers[dev]);

				// Free memory of device-side structs
				Slots::free_slots(gpu_slots[dev], dev);
				Impurity::free_stats(gpu_stats[dev], dev);
				Background::free_bkg(gpu_bkgs[dev], dev);
				OpenADAS::free_oa(gpu_oa_izs[dev], dev);
				OpenADAS::free_oa(gpu_oa_rcs[dev], dev);
				Options::free_opts(gpu_opts[dev], dev);
				free_rngs(gpu_rngs[dev], dev);

				// Add up the warnings from each GPU and free the counters.
				// Done here, after the threads have joined, so that only one
				// thread ever writes to ioniz_warnings/recomb_warnings.
				OpenADAS::add_warnings_to_host(gpu_warnings[dev], 
					ioniz_warnings, recomb_warnings, max_time_ctr);
				Boundary::add_fates_from_device(gpu_warnings[dev].fates, dev,
					gpu_fates);
				Collisions::add_skew_counts(Collisions::skew_counts_from_device(
					gpu_warnings[dev].skew, dev));
				OpenADAS::free_warnings(gpu_warnings[dev]);

				// Where this GPU's atoms landed on the wall
				if (deposition != nullptr)
					deposition->add_from_device(gpu_deps[dev]);
				Sputtering::free_deposition(gpu_deps[dev]);
				Sputtering::free_source(gpu_sources[dev]);
				Sheath::free_sheath(gpu_sheaths[dev]);
				AnomDiffusion::free_diffusion(gpu_diffs[dev]);

				// And what it self-sputtered
				if (self != nullptr) self->add_from_device(gpu_selfs[dev]);
				Sputtering::free_self(gpu_selfs[dev]);
			}

			count_warnings(opts, max_time_ctr, ioniz_warnings,
				recomb_warnings, gpu_fates.runaway);

			// Sum the fates over the ranks, as on the CPU
			gpu_fates.max_time = max_time_ctr;
			const Boundary::Fates total {Boundary::reduce_fates(gpu_fates)};
			if (fates_out != nullptr) *fates_out = total;
			return imp_stats;
		}

#endif

		// Dummy device-side structs. They're not used in CPU-only simulations.
		Slots::SlotsDevice slots_d {};
		ImpurityStats::StatisticsDevice imp_stats_d {};
		Background::BackgroundDevice bkg_d {};
		OpenADAS::OpenADASDevice oa_ioniz_d {};
		OpenADAS::OpenADASDevice oa_recomb_d {};
		OpenADAS::IonizRecombWarningsDevice warnings_d {};
		Options::OptionsDevice* opts_d {};
		pcg32* rngs_d {};

		// Vector of PCG32 RNGs, one per OpenMP thread per MPI rank. We want
		// to pass these through all the various functions that need random
		// numbers. It's important that each thread has its own RNG to avoid
		// overlapping sequences. 
		std::vector<pcg32> rngs;
		int nthreads = omp_get_max_threads();
		rngs.reserve(nthreads);

		for (int tid = 0; tid < nthreads; ++tid)
		{
			uint64_t seed {};
			uint64_t stream {static_cast<uint64_t>(tid)}; // unique per thread
			
			// If seed is negative (default), initialize the base seed from the
			// clock so each run is different. MPI ranks are distinguished 
			// through the seed, while threads are distinguished through the 
			// PCG stream.
			if (opts.seed() < 0)
			{
				// Nanoseconds since epoch, mixed with rank and thread ID
				seed = static_cast<uint64_t>(
					std::chrono::high_resolution_clock::now().time_since_epoch()
					.count()) + rank;
			}
			else
			{
					seed = static_cast<uint64_t>(opts.seed()) + rank;
			}
		
			rngs.push_back(pcg32(seed, stream));
		}

		RunProgress progress(rank_parts, opts.print_interval(), 1, life_bins,
			opts.imp_max_time());
		const Boundary::Fates fates {main_loop(slots, slots_d, bkg, bkg_d,
			imp_stats, imp_stats_d, oa_ioniz, oa_ioniz_d, oa_recomb,
			oa_recomb_d, opts, opts_d, timer, ioniz_warnings, recomb_warnings,
			warnings_d, rngs, rngs_d, max_time_ctr, source, deposition,
			sheath, nullptr, nullptr, nullptr, nullptr,
			diffusion ? &*diffusion : nullptr, nullptr, &progress)};

		count_warnings(opts, max_time_ctr, ioniz_warnings, recomb_warnings,
			fates.runaway);

		// Sum the fates over the ranks, with the particles that ran out of
		// time (counted separately while following them)
		Boundary::Fates with_time {fates};
		with_time.max_time = max_time_ctr;
		const Boundary::Fates total {Boundary::reduce_fates(with_time)};
		if (fates_out != nullptr) *fates_out = total;

		return imp_stats;
	}  // follow_impurities
}  // namespace ImpurityTransport
