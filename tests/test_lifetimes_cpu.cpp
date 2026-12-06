/**
* @file test_lifetimes_cpu.cpp
*
* @brief Tests of the lifetime binning and the estimate of the work left
*        in the main loop (lifetimes.h), on synthetic runs whose true
*        work left is known.
*/
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

#include <gtest/gtest.h>

#include "lifetimes.h"

namespace
{
	/**
	* A run of particles with known lifetimes (in steps) through a fixed
	* number of slots, as the main loop does it: each pass ages every live
	* particle by a step, the ones that reach their lifetime die, and
	* dead slots are refilled while there are particles to start.
	*/
	class SyntheticRun
	{
	public:
		SyntheticRun(std::vector<int> lifetimes, const int slots,
			const Lifetimes::Binning& bins)
			: m_life {std::move(lifetimes)}, m_slots {slots}, m_bins {bins},
			m_tally(bins.n)
		{
			fill();
		}

		/// Runs until at least `fraction` of the particles have finished
		void run_until(const double fraction)
		{
			const auto target {static_cast<std::size_t>(std::ceil(fraction
				* static_cast<double>(m_life.size())))};
			while (m_finished < target && !m_live.empty())
			{
				for (Live& p : m_live) ++p.age;
				std::vector<Live> still {};
				for (const Live& p : m_live)
				{
					if (p.age >= m_life[p.index])
					{
						m_tally.add(m_bins.index(p.age * m_bins.dt), p.age,
							true);
						++m_finished;
					}
					else still.push_back(p);
				}
				m_live = std::move(still);
				fill();
			}
		}

		/// The estimate from the run so far
		Lifetimes::Estimate estimate() const
		{
			Lifetimes::Tally tally {m_tally};
			for (const Live& p : m_live)
				tally.add(m_bins.index(p.age * m_bins.dt), p.age, false);
			return Lifetimes::estimate(m_bins, tally,
				static_cast<double>(m_life.size() - m_next));
		}

		/// The true particle-steps left
		double true_steps_left() const
		{
			double s {};
			for (const Live& p : m_live) s += m_life[p.index] - p.age;
			for (std::size_t i {m_next}; i < m_life.size(); ++i)
				s += m_life[i];
			return s;
		}

		/// The true passes until the last live particle dies
		double true_passes_left() const
		{
			int most {};
			for (const Live& p : m_live)
				most = std::max(most, m_life[p.index] - p.age);
			return most;
		}

		/// The true mean lifetime
		double true_mean() const
		{
			double s {};
			for (const int l : m_life) s += l;
			return s / static_cast<double>(m_life.size());
		}

	private:
		struct Live
		{
			std::size_t index {};
			int age {};
		};

		void fill()
		{
			while (static_cast<int>(m_live.size()) < m_slots
				&& m_next < m_life.size())
			{
				m_live.push_back({m_next++, 0});
			}
		}

		std::vector<int> m_life {};
		int m_slots {};
		Lifetimes::Binning m_bins {};
		Lifetimes::Tally m_tally {};
		std::vector<Live> m_live {};
		std::size_t m_next {};
		std::size_t m_finished {};
	};

	/// Lifetimes from a mix of exponentials, at least one step, capped
	std::vector<int> mixed_lifetimes(const int n,
		const std::vector<std::pair<double, double>>& shares_and_means,
		const int max_steps, const std::uint64_t seed)
	{
		std::mt19937_64 rng {seed};
		std::uniform_real_distribution<double> u {0.0, 1.0};
		std::vector<int> life(static_cast<std::size_t>(n));
		for (int& l : life)
		{
			double pick {u(rng)};
			double mean {shares_and_means.back().second};
			for (const auto& [share, m] : shares_and_means)
			{
				if (pick < share)
				{
					mean = m;
					break;
				}
				pick -= share;
			}
			const double x {-mean * std::log(1.0 - u(rng))};
			l = std::clamp(static_cast<int>(std::ceil(x)), 1, max_steps);
		}
		return life;
	}

	/// Checks the estimate at several points of a run against the truth
	void check_run(const std::vector<int>& life, const int slots,
		const int max_steps, const double tolerance,
		const std::vector<double>& at)
	{
		const Lifetimes::Binning bins {Lifetimes::make_binning(1e-9,
			max_steps * 1e-9)};
		SyntheticRun run(life, slots, bins);
		for (const double f : at)
		{
			run.run_until(f);
			const Lifetimes::Estimate est {run.estimate()};
			const double truth {run.true_steps_left()};
			ASSERT_TRUE(est.finite);
			EXPECT_NEAR(est.steps_left, truth, tolerance * truth)
				<< "at " << f << " finished";
		}
	}
}

/// Ages go to the right bins, and the bins reach imp_max_time
TEST(LifetimesCPU, Binning)
{
	const Lifetimes::Binning bins {Lifetimes::make_binning(1e-9, 2e-5)};
	EXPECT_DOUBLE_EQ(bins.per_decade, 10.0);
	EXPECT_DOUBLE_EQ(bins.max_steps, 20000.0);
	EXPECT_GE(Lifetimes::upper_edge(bins, bins.n - 1), bins.max_steps);
	EXPECT_LT(Lifetimes::lower_edge(bins, bins.n - 1), bins.max_steps);

	EXPECT_EQ(bins.index(0.0), 0);
	EXPECT_EQ(bins.index(0.4e-9), 0);
	EXPECT_EQ(bins.index(1e-9), 1);
	EXPECT_EQ(bins.index(10e-9), 11);	// 10 steps starts a decade
	EXPECT_EQ(bins.index(9.9999999e-9), 11);	// rounded to 10 steps
	EXPECT_EQ(bins.index(1.0), bins.n - 1);	// past imp_max_time

	// Each age is inside its bin's edges
	for (const double steps : {1.0, 2.0, 3.0, 17.0, 999.0, 19999.0})
	{
		const int b {bins.index(steps * 1e-9)};
		EXPECT_LE(Lifetimes::lower_edge(bins, b), steps) << steps;
		EXPECT_GT(Lifetimes::upper_edge(bins, b), steps) << steps;
	}

	// The default imp_max_time (1e10 s) fits in max_bins
	const Lifetimes::Binning wide {Lifetimes::make_binning(1e-9, 1e10)};
	EXPECT_LE(wide.n, Lifetimes::max_bins);
	EXPECT_GE(Lifetimes::upper_edge(wide, wide.n - 1), wide.max_steps);
}

/// All lifetimes complete: the mean lifetime is the mean of the data
TEST(LifetimesCPU, MeanFromCompleteData)
{
	const std::vector<int> life {mixed_lifetimes(50000, {{1.0, 300.0}},
		100000, 1)};
	const Lifetimes::Binning bins {Lifetimes::make_binning(1e-9, 1e-4)};
	SyntheticRun run(life, 50000, bins);
	run.run_until(1.0);
	const Lifetimes::Estimate est {run.estimate()};
	EXPECT_NEAR(est.mean_life, run.true_mean(), 0.03 * run.true_mean());
	EXPECT_DOUBLE_EQ(est.steps_left, 0.0);
}

/// One exponential population
TEST(LifetimesCPU, Exponential)
{
	check_run(mixed_lifetimes(20000, {{1.0, 200.0}}, 100000, 2), 2000,
		100000, 0.1, {0.2, 0.5, 0.8, 0.95});
}

/// Promptly redeposited particles and long-lived ones, where the time
/// per finished particle so far would be far too low. Until the
/// long-lived ones have lived a good part of their lifetime, the data
/// can't tell a 3000-step time constant from some living to
/// imp_max_time, and the fit keeps both open, so early on (up to halfway,
/// when they are a few percent of their lifetime old) the estimate is
/// high. It is checked from 80% finished, within a factor of two there.
TEST(LifetimesCPU, TwoPopulations)
{
	const std::vector<int> life {mixed_lifetimes(20000, {{0.85, 3.0},
		{0.15, 3000.0}}, 20000, 3)};
	check_run(life, 2000, 20000, 0.6, {0.8});
	check_run(life, 2000, 20000, 0.35, {0.95});

	// The naive estimate (mean lifetime of the finished ones) is far off
	const Lifetimes::Binning bins {Lifetimes::make_binning(1e-9, 2e-5)};
	SyntheticRun run(life, 2000, bins);
	run.run_until(0.5);
	const Lifetimes::Estimate est {run.estimate()};
	EXPECT_GT(est.steps_left, 0.8 * run.true_steps_left());
}

/// Many particles followed up to imp_max_time. Likewise, until some have
/// reached it, nothing says they would.
TEST(LifetimesCPU, Cap)
{
	check_run(mixed_lifetimes(20000, {{0.7, 50.0}, {0.3, 1e9}}, 5000, 4),
		2000, 5000, 0.15, {0.5, 0.8, 0.95});
}

/// Once every particle has started, the passes left track the
/// longest-lived of the live ones
TEST(LifetimesCPU, PassesLeft)
{
	const int max_steps {20000};
	const std::vector<int> life {mixed_lifetimes(20000, {{0.85, 3.0},
		{0.15, 3000.0}}, max_steps, 5)};
	const Lifetimes::Binning bins {Lifetimes::make_binning(1e-9,
		max_steps * 1e-9)};
	SyntheticRun run(life, 20000, bins);
	for (const double f : {0.9, 0.97, 0.995})
	{
		run.run_until(f);
		const Lifetimes::Estimate est {run.estimate()};
		const double truth {run.true_passes_left()};
		EXPECT_GT(est.passes_left, 0.5 * truth) << f;
		EXPECT_LT(est.passes_left, 2.0 * truth) << f;
	}
}

/// No particles seen yet: no estimate
TEST(LifetimesCPU, NoData)
{
	const Lifetimes::Binning bins {Lifetimes::make_binning(1e-9, 1e-5)};
	const Lifetimes::Estimate est {Lifetimes::estimate(bins,
		Lifetimes::Tally {bins.n}, 100.0)};
	EXPECT_FALSE(est.finite);
}
