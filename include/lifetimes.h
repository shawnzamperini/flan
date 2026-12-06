/**
* @file  lifetimes.h
*
* @brief How long the particles live, in steps, and from that an estimate
*        of the work left in the main loop, for the progress lines.
*
* Particles don't all take the same time. Many are promptly redeposited
* within a few steps; the few that get into the plasma are followed for
* many more, some up to imp_max_time. The ones that finish first are the
* short ones, so the time per finished particle so far gives too low an
* estimate of the time left, and more so toward the end, when only the
* long-lived ones are left.
*
* Instead, the particles' lifetimes are tallied in bins of age (in steps,
* log-spaced): a particle adds one to its bin when it dies (when its slot
* is refilled, or at a scan of the slots, see Slots::scan_ages_cpu), and
* at a progress update the ages of the live particles are binned too.
* Those are lifetimes known only to be longer than the age so far
* (censored, in survival analysis). estimate() fits a hazard (the chance
* of dying per step) that is constant within each bin to both, the usual
* piecewise-exponential model, which isn't biased toward the short-lived
* the way the finished ones alone are. From it:
*
*   - a particle not yet started takes the mean lifetime;
*   - a live particle of age a takes the mean remaining lifetime given
*     that it has lived to a;
*   - past the oldest age seen, the hazard is taken as that of the last
*     decade of ages seen, and every particle stops at imp_max_time.
*
* The sum is the particle-steps left. How long they take is up to the
* caller (RunProgress), from the rate at which steps are being done.
*
* Binning is used on the GPU too, so it is plain data with FLAN_HD
* functions.
*/
#ifndef FLAN_LIFETIMES_H
#define FLAN_LIFETIMES_H

#include <cmath>
#include <vector>

#include "host_device.h"

namespace Lifetimes
{
	/// Most bins. imp_max_time is 1e10 s by default, which at 1e-9 s per
	/// step is 19 decades.
	inline constexpr int max_bins {200};

	/**
	* Bins of particle age in steps: bin 0 holds the ages that round to 0
	* steps (particles killed before their first step), and bin b >= 1
	* holds ages from 10^((b - 1) / per_decade) up to 10^(b / per_decade)
	* steps. The last bin also takes everything past it.
	*/
	struct Binning
	{
		double dt {1.0};			///< Time step (s): age in steps = pt / dt
		double per_decade {10.0};	///< Bins per decade of age
		int n {1};					///< Number of bins
		double max_steps {1.0};		///< imp_max_time in steps

		/**
		* The bin of a particle of age pt.
		*
		* The age is rounded to whole steps first, since pt adds up dt
		* once per step and so is a whole number of steps up to rounding.
		*
		* @param pt Particle time (s), at least 0.
		* @return The bin, 0 to n - 1.
		*/
		FLAN_HD int index(const double pt) const
		{
			const double steps {floor(pt / dt + 0.5)};
			if (steps < 1.0) return 0;
			const int b {1 + static_cast<int>(floor(per_decade
				* log10(steps) + 1e-9))};
			return b < n ? b : n - 1;
		}
	};

	/**
	* The bins for a run.
	*
	* @param dt Time step (s).
	* @param max_time imp_max_time (s).
	* @return Ten bins per decade up to imp_max_time, fewer per decade if
	*         that would be more than max_bins.
	*/
	Binning make_binning(double dt, double max_time);

	/// Lower edge of bin b, in steps
	double lower_edge(const Binning& bins, int b);

	/// Upper edge of bin b, in steps (max_steps for the last)
	double upper_edge(const Binning& bins, int b);

	/// What estimate() works out
	struct Estimate
	{
		double mean_life {};	///< Mean lifetime of a particle (steps)
		double steps_left {};	///< Particle-steps left over the particles
								///< not started and the live ones
		double passes_left {};	///< Steps until the last live particle
								///< dies (the median of that), which on
								///< the GPU bounds the time left by the
								///< number of loop passes
		bool finite {};			///< False if the lifetimes have no end in
								///< sight (no deaths in the last decade
								///< of ages and no imp_max_time to stop
								///< at), so there's no estimate
	};

	/**
	* The lifetimes so far, per bin: the number of particles that died in
	* it and the sum of their ages, and the same for the live particles
	* (whose lifetimes are only known to be longer). Ages in steps.
	*/
	struct Tally
	{
		std::vector<double> dead;		///< Particles that died
		std::vector<double> dead_age;	///< Sum of their ages
		std::vector<double> live;		///< Live particles
		std::vector<double> live_age;	///< Sum of their ages

		/// A tally of n empty bins
		explicit Tally(int n = 0)
			: dead(n, 0.0), dead_age(n, 0.0), live(n, 0.0), live_age(n, 0.0)
		{}

		/// Adds a particle of age `steps` (in bin b) to the dead or live
		void add(int b, double steps, bool died)
		{
			(died ? dead : live)[b] += 1.0;
			(died ? dead_age : live_age)[b] += steps;
		}

		/// Adds another tally (e.g., another GPU's) to this one
		void add(const Tally& other);
	};

	/**
	* Estimates the work left from the lifetimes so far (see the file's
	* comment).
	*
	* @param bins The binning.
	* @param tally The lifetimes so far.
	* @param unstarted Particles not started yet.
	* @return The estimate.
	*/
	Estimate estimate(const Binning& bins, const Tally& tally,
		double unstarted);
}

#endif
