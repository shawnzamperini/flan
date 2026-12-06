/**
* @file  lifetimes.cpp
*
* @brief The binning of particle lifetimes and the estimate of the work
*        left in the main loop (see lifetimes.h).
*/
#include <algorithm>
#include <cmath>
#include <vector>

#include "lifetimes.h"

namespace Lifetimes
{
	Binning make_binning(const double dt, const double max_time)
	{
		Binning bins {};
		bins.dt = dt > 0.0 ? dt : 1.0;
		bins.max_steps = std::max(1.0, std::floor(max_time / bins.dt + 0.5));
		const double decades {std::max(std::log10(bins.max_steps), 0.1)};
		bins.per_decade = std::min(10.0, (max_bins - 2) / decades);

		// Enough bins that the last one reaches max_steps
		bins.n = std::max(2, 1 + static_cast<int>(std::ceil(bins.per_decade
			* decades - 1e-9)));
		bins.n = std::min(bins.n, max_bins);
		return bins;
	}

	double lower_edge(const Binning& bins, const int b)
	{
		if (b <= 0) return 0.0;
		return std::min(std::pow(10.0, (b - 1) / bins.per_decade),
			bins.max_steps);
	}

	double upper_edge(const Binning& bins, const int b)
	{
		if (b >= bins.n - 1) return std::max(bins.max_steps,
			lower_edge(bins, b));
		if (b <= 0) return 1.0;
		return std::min(std::pow(10.0, b / bins.per_decade),
			bins.max_steps);
	}

	void Tally::add(const Tally& other)
	{
		auto sum = [](std::vector<double>& a, const std::vector<double>& b)
		{
			if (a.size() < b.size()) a.resize(b.size(), 0.0);
			for (std::size_t i {}; i < b.size(); ++i) a[i] += b[i];
		};
		sum(dead, other.dead);
		sum(dead_age, other.dead_age);
		sum(live, other.live);
		sum(live_age, other.live_age);
	}

	/**
	* See lifetimes.h for the model.
	*
	* The survival curve is a mix of exponentials, S(a) = sum_k w_k
	* exp(-l_k a), with fixed rates l_k (time constants three per decade
	* from 1 step to imp_max_time, and a rate of 0 for particles that only
	* stop at imp_max_time), so the hazard can only fall with age, as it
	* does when promptly redeposited particles die out and long-lived ones
	* are left. The weights w_k are the maximum-likelihood ones, found by
	* expectation-maximization: a particle that died at age t counts
	* l_k exp(-l_k t) under component k, a live one of age a (or one that
	* died in the last bin, mostly at imp_max_time) exp(-l_k a). The ages
	* are the mean age of the particles in each bin.
	*
	* With imp_max_time M, from age a a particle under component k lives
	* g_k(a) = (1 - exp(-l_k (M - a))) / l_k more steps (M - a for l_k =
	* 0). A particle not started lives sum_k w_k g_k(0); a live one of age
	* a, sum_k p_k g_k(a), with p_k proportional to w_k exp(-l_k a), the
	* weights given that it has lived to a.
	*
	* The steps until the last live particle dies (on the GPU, a bound on
	* the loop passes left) are the q for which the expected number of
	* live particles still alive q steps from now falls to one half.
	*/
	Estimate estimate(const Binning& bins, const Tally& tally,
		const double unstarted)
	{
		Estimate est {};
		const int n {bins.n};
		auto at = [](const std::vector<double>& v, const int b)
		{
			return b < static_cast<int>(v.size()) ? v[b] : 0.0;
		};
		const double max_steps {upper_edge(bins, n - 1)};

		// The particles as (count, mean age), one per bin and kind: died
		// (in the last bin, taken as stopped at imp_max_time, which counts
		// as surviving to that age), or alive
		struct Group
		{
			double count {};
			double age {};
			bool died {};
			bool live {};
		};
		std::vector<Group> groups {};
		for (int b {}; b < n; ++b)
		{
			const double d {at(tally.dead, b)};
			if (d > 0.0)
			{
				groups.push_back({d, at(tally.dead_age, b) / d, b < n - 1,
					false});
			}
			const double c {at(tally.live, b)};
			if (c > 0.0)
				groups.push_back({c, at(tally.live_age, b) / c, false,
					true});
		}
		if (groups.empty()) return est;

		// The rates: time constants three per decade up to imp_max_time,
		// and 0
		std::vector<double> rate {0.0};
		const int per {3};
		const int num_tau {1 + static_cast<int>(std::ceil(per
			* std::log10(std::max(max_steps, 1.0))))};
		for (int j {}; j < num_tau; ++j)
			rate.push_back(std::pow(10.0, -static_cast<double>(j) / per));
		const std::size_t K {rate.size()};

		// Each group's likelihood under each component
		std::vector<double> like(groups.size() * K);
		for (std::size_t g {}; g < groups.size(); ++g)
		for (std::size_t k {}; k < K; ++k)
		{
			const double surv {std::exp(-rate[k] * groups[g].age)};
			like[g * K + k] = groups[g].died ? rate[k] * surv : surv;
		}

		// Expectation-maximization for the weights
		std::vector<double> w(K, 1.0 / static_cast<double>(K));
		std::vector<double> next(K);
		double total {};
		for (const Group& g : groups) total += g.count;
		for (int iter {}; iter < 1000; ++iter)
		{
			std::fill(next.begin(), next.end(), 0.0);
			for (std::size_t g {}; g < groups.size(); ++g)
			{
				double sum {};
				for (std::size_t k {}; k < K; ++k)
					sum += w[k] * like[g * K + k];
				if (!(sum > 0.0)) continue;
				const double scale {groups[g].count / sum};
				for (std::size_t k {}; k < K; ++k)
					next[k] += scale * w[k] * like[g * K + k];
			}
			double norm {};
			for (const double x : next) norm += x;
			if (!(norm > 0.0)) break;
			double change {};
			for (std::size_t k {}; k < K; ++k)
			{
				const double x {next[k] / norm};
				change = std::max(change, std::abs(x - w[k]));
				w[k] = x;
			}
			if (change < 1e-7) break;
		}

		// Steps left from age a under component k
		auto more = [&](const std::size_t k, const double a)
		{
			const double span {std::max(0.0, max_steps - a)};
			return rate[k] > 0.0 ? -std::expm1(-rate[k] * span) / rate[k]
				: span;
		};
		for (std::size_t k {}; k < K; ++k)
			est.mean_life += w[k] * more(k, 0.0);

		// The live ones: the weights given their age
		std::vector<std::vector<double>> post {};
		std::vector<const Group*> live {};
		double live_steps {};
		for (const Group& g : groups)
		{
			if (!g.live) continue;
			std::vector<double> p(K);
			double sum {};
			for (std::size_t k {}; k < K; ++k)
			{
				p[k] = w[k] * std::exp(-rate[k] * g.age);
				sum += p[k];
			}
			if (!(sum > 0.0)) continue;
			double left {};
			for (std::size_t k {}; k < K; ++k)
			{
				p[k] /= sum;
				left += p[k] * more(k, g.age);
			}
			live_steps += g.count * left;
			post.push_back(std::move(p));
			live.push_back(&g);
		}
		est.steps_left = unstarted * est.mean_life + live_steps;
		est.finite = std::isfinite(est.steps_left);

		// When the last live one dies: q on a log grid, 20 per decade
		if (!live.empty())
		{
			const int per_q {20};
			const int last {static_cast<int>(std::ceil(per_q
				* std::log10(std::max(max_steps, 1.0)))) + 1};
			est.passes_left = max_steps;
			for (int i {}; i <= last; ++i)
			{
				const double q {std::pow(10.0, static_cast<double>(i)
					/ per_q)};
				double alive {};
				for (std::size_t g {}; g < live.size(); ++g)
				{
					if (live[g]->age + q >= max_steps) continue;
					double surv {};
					for (std::size_t k {}; k < K; ++k)
						surv += post[g][k] * std::exp(-rate[k] * q);
					alive += live[g]->count * surv;
				}
				if (alive <= 0.5)
				{
					est.passes_left = q;
					break;
				}
			}
		}
		return est;
	}
}
