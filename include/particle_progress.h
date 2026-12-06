#pragma once

/**
* @file  particle_progress.h
*
* @brief Progress lines printed while the particles are followed, with an
*        estimate of the time left.
*
* A line is printed each time another 1 / print_interval of the particles
* has finished, and also when a few minutes have passed without one, so
* a slow tail (the long-lived particles, once the promptly redeposited
* ones are done) still shows the run is going:
*
*      10%     2,000 / 20,000   0:00:01 elapsed
*      50%    10,000 / 20,000   0:00:03 elapsed   ~4 s left
*      90%    18,212 / 20,000   0:09:10 elapsed   ~2 min left
*             1,788 in flight, oldest at 61% of imp_max_time
*
* The time left comes from the particle-steps left and the loop passes
* until the last particle dies (Lifetimes::estimate, from the lifetimes
* so far), at the recent cost of a pass, fitted as a part per pass and a
* part per live particle (RunProgress::time_left). Once the slots drain,
* the passes matter as well as the steps. It is only shown once a tenth
* of the particles have finished, since before that the lifetimes say
* little, and it is good to about a factor of two until the long-lived
* particles are old enough to show how long they live.
*
* One RunProgress per MPI rank, shared by the threads that drive the
* GPUs (or the one CPU loop): each calls pass() once per loop pass. When
* a line is due, every device scans its slots for the ages of its live
* particles (Slots::scan_ages_cpu or scan_ages_gpu) and posts them; the
* line is printed when the last one has, so the estimate uses them all.
* Only rank 0 prints, its own particles (a count over the ranks would
* need communication inside the loop).
*/
#include <cstdint>
#include <deque>
#include <mutex>
#include <vector>

#include "lifetimes.h"

class RunProgress
{
public:
	/// Seconds without a line before one is printed anyway
	static constexpr double heartbeat {120.0};

	/// Share of the particles finished before the time left is shown
	static constexpr double estimate_after {0.1};

	/**
	* @param total Particles this rank follows.
	* @param num_prints Lines over the run (print_interval).
	* @param num_devices GPUs (or 1 for the CPU) following them.
	* @param bins Bins of particle age.
	* @param max_time imp_max_time (s).
	*/
	RunProgress(std::int64_t total, int num_prints, int num_devices,
		const Lifetimes::Binning& bins, double max_time);

	/// The bins of particle age the devices tally into
	const Lifetimes::Binning& bins() const {return m_bins;}

	/// Device dev starts following its `assigned` particles
	void start(int dev, std::int64_t assigned);

	/**
	* A loop pass on device dev, after the slots are refilled.
	*
	* @param dev The device.
	* @param rem_parts Its particles not started yet.
	* @param alive Its live particles.
	* @return True if it should scan its slots and post() now.
	*/
	bool pass(int dev, int rem_parts, int alive);

	/// Device dev's lifetimes, from a scan, and its oldest live pt (s)
	void post(int dev, const Lifetimes::Tally& tally, double oldest);

	/// Device dev has finished, with these lifetimes
	void finish(int dev, const Lifetimes::Tally& tally);

private:
	struct Device
	{
		bool started {};
		bool done {};
		bool posted {};
		std::int64_t assigned {};
		std::int64_t rem {};
		std::int64_t alive {};
		double steps {};		///< Particle-steps done
		double passes {};		///< Loop passes done
		Lifetimes::Tally tally {};
		double oldest {};
	};

	struct Sample
	{
		double time {};
		double steps {};	///< Particle-steps done over the devices
		double passes {};	///< Loop passes done per device
	};

	std::int64_t finished() const;
	std::int64_t unstarted() const;
	void maybe_print();
	void print(bool heartbeat_line);
	double time_left(const Lifetimes::Estimate& est) const;

	std::mutex m_mutex {};
	std::int64_t m_total {};
	int m_num_prints {};
	Lifetimes::Binning m_bins {};
	double m_max_time {};
	std::vector<Device> m_devices {};
	std::deque<Sample> m_samples {};
	double m_start {};
	double m_last_line {};
	int m_next {1};				///< Next line, of num_prints
	bool m_pending {};			///< A line is due once all have posted
	bool m_heartbeat {};		///< The line due is for the time passed
	std::int64_t m_printed {-1};	///< Finished at the last line
};
