/**
* @file  particle_progress.cpp
*
* @brief The progress lines printed while the particles are followed
*        (see particle_progress.h).
*/
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include "output.h"
#include "particle_progress.h"

RunProgress::RunProgress(const std::int64_t total, const int num_prints,
	const int num_devices, const Lifetimes::Binning& bins,
	const double max_time)
	: m_total {total}, m_num_prints {num_prints}, m_bins {bins},
	m_max_time {max_time},
	m_devices(static_cast<std::size_t>(std::max(num_devices, 1))),
	m_start {Output::elapsed()}, m_last_line {Output::elapsed()}
{
	m_samples.push_back({m_start, 0.0, 0.0});
}

void RunProgress::start(const int dev, const std::int64_t assigned)
{
	std::lock_guard<std::mutex> lock {m_mutex};
	Device& d {m_devices.at(static_cast<std::size_t>(dev))};
	d.started = true;
	d.assigned = assigned;
	d.rem = assigned;
	d.tally = Lifetimes::Tally {m_bins.n};
}

/// Particles finished over the devices that have started
std::int64_t RunProgress::finished() const
{
	std::int64_t n {};
	for (const Device& d : m_devices)
		if (d.started) n += d.assigned - d.rem - d.alive;
	return n;
}

/// Particles not started, including those of devices yet to start
std::int64_t RunProgress::unstarted() const
{
	std::int64_t started {};
	for (const Device& d : m_devices)
		if (d.started) started += d.assigned - d.rem;
	return m_total - started;
}

/**
* Records the pass and decides whether a line is due: the next
* 1 / num_prints of the particles has finished, or heartbeat seconds have
* passed since the last line. Once one is, each device is asked to scan
* (by its next pass returning true) before the line is printed.
*
* The steps and passes done are sampled every half second, for the rates
* behind the time left.
*/
bool RunProgress::pass(const int dev, const int rem_parts, const int alive)
{
	std::lock_guard<std::mutex> lock {m_mutex};
	Device& d {m_devices.at(static_cast<std::size_t>(dev))};
	d.rem = rem_parts;
	d.alive = alive;
	d.steps += alive;
	d.passes += 1.0;

	const double now {Output::elapsed()};
	if (now - m_samples.back().time >= 0.5)
	{
		Sample s {now, 0.0, 0.0};
		int running {};
		for (const Device& e : m_devices)
		{
			s.steps += e.steps;
			if (!e.started) continue;
			s.passes += e.passes;
			++running;
		}
		s.passes /= std::max(running, 1);
		m_samples.push_back(s);
		while (m_samples.size() > 2 && m_samples.front().time
			< now - 2.0 * heartbeat) m_samples.pop_front();
	}

	if (!m_pending)
	{
		const std::int64_t done {finished()};
		const bool next_share {m_num_prints > 0 && m_total > 0
			&& m_next <= m_num_prints && done * m_num_prints
			>= static_cast<std::int64_t>(m_next) * m_total};
		const bool quiet_long {now - m_last_line >= heartbeat};
		if (next_share || quiet_long)
		{
			m_pending = true;
			m_heartbeat = !next_share;
			for (Device& e : m_devices) e.posted = e.done || !e.started;
		}
	}
	return m_pending && !d.posted;
}

void RunProgress::post(const int dev, const Lifetimes::Tally& tally,
	const double oldest)
{
	std::lock_guard<std::mutex> lock {m_mutex};
	Device& d {m_devices.at(static_cast<std::size_t>(dev))};
	d.tally = tally;
	d.oldest = oldest;
	d.posted = true;
	maybe_print();
}

/**
* The device has no particles left. Prints the line that was due if this
* device was the last to post for it, and the final line (100%) once
* every device has finished, unless the last line already said 100%.
*/
void RunProgress::finish(const int dev, const Lifetimes::Tally& tally)
{
	std::lock_guard<std::mutex> lock {m_mutex};
	Device& d {m_devices.at(static_cast<std::size_t>(dev))};
	d.tally = tally;
	d.rem = 0;
	d.alive = 0;
	d.oldest = 0.0;
	d.done = true;
	d.posted = true;
	maybe_print();

	const bool all_done {std::all_of(m_devices.begin(), m_devices.end(),
		[](const Device& e) {return e.done;})};
	if (all_done && m_printed < m_total) print(false);
}

/// Prints the line that is due once every running device has posted
void RunProgress::maybe_print()
{
	if (!m_pending) return;
	for (const Device& e : m_devices) if (!e.posted) return;
	print(m_heartbeat);
	m_pending = false;
}

/**
* The time the estimated work will take, from the recent cost of a loop
* pass.
*
* A pass costs a part per pass (work over every slot, and on the GPU the
* launches and the waits on the host) and a part per live particle in it,
* t = a + b alive. The two are fitted by least squares to the passes,
* steps and time between the samples of the last while (a fifth of the
* run, 5 s to heartbeat). The part per pass is held to at most the
* cheapest pass seen. When the number alive hasn't changed enough to
* tell the two apart, or the fit gives a negative part, the time is all
* per step, since the work in a pass is mostly the live particles'. The
* time left is then a passes_left + b steps_left, with passes_left the
* passes until the last particle finishes, or, while particles wait to
* start, at least the steps left over the number alive now.
*
* @param est The estimated work left.
* @return The time left (s), or a negative number if there's too little
*         to go on.
*/
double RunProgress::time_left(const Lifetimes::Estimate& est) const
{
	if (!est.finite || m_samples.size() < 3) return -1.0;
	const double now {m_samples.back().time};
	const double window {std::clamp(0.2 * (now - m_start), 5.0, heartbeat)};

	// Sums for the least squares fit of dt = a dpasses + b dsteps, and the
	// range of the number alive (steps per pass) over the window
	double pp {}, ps {}, ss {}, tp {}, ts {};
	double fewest {HUGE_VAL}, most {}, cheapest {HUGE_VAL};
	for (std::size_t i {1}; i < m_samples.size(); ++i)
	{
		const Sample& s0 {m_samples[i - 1]};
		const Sample& s1 {m_samples[i]};
		if (s1.time < now - window) continue;
		const double dt {s1.time - s0.time};
		const double dp {s1.passes - s0.passes};
		const double ds {s1.steps - s0.steps};
		pp += dp * dp;
		ps += dp * ds;
		ss += ds * ds;
		tp += dt * dp;
		ts += dt * ds;
		if (dp > 0.0)
		{
			fewest = std::min(fewest, ds / dp);
			most = std::max(most, ds / dp);
			cheapest = std::min(cheapest, dt / dp);
		}
	}
	if (!(pp > 0.0 && ss > 0.0)) return -1.0;

	// Both parts only if the number alive changed enough (by a third or
	// more) to tell them apart, and both come out positive. Otherwise the
	// time is all per step, since the work in a pass is mostly the live
	// particles' (the GPU kernels run over the live slots only): taking
	// it per pass while the slots are full would charge the nearly empty
	// passes at the end as much as full ones.
	double a {}, b {ts / ss};
	const double det {pp * ss - ps * ps};
	if (most > 0.0 && most - fewest >= most / 3.0 && det > 1e-9 * pp * ss)
	{
		const double fit_a {(tp * ss - ts * ps) / det};
		const double fit_b {(ts * pp - tp * ps) / det};
		// The part per pass can't be more than the cheapest pass; a noisy
		// fit that says so is held to it, and the rest put on the steps
		if (fit_a >= 0.0 && fit_b >= 0.0)
		{
			a = std::min(fit_a, cheapest);
			b = std::max(0.0, (ts - a * ps) / ss);
		}
	}

	// While particles wait, the slots stay full: the passes are the steps
	// left over the slots
	double alive {};
	for (const Device& d : m_devices) alive += static_cast<double>(d.alive);
	const double passes {std::max(est.passes_left, unstarted() > 0
		&& alive > 0.0 ? est.steps_left / alive : 0.0)};
	return a * passes + b * est.steps_left;
}

/**
* Prints a progress line, and for a line printed because time has passed,
* with every particle started, how many are still in flight and how old
* the oldest is.
*
* @param heartbeat_line Whether the line is for the time passed (rather
*        than for another share of the particles finished).
*/
void RunProgress::print(const bool heartbeat_line)
{
	const double now {Output::elapsed()};
	const double elapsed {now - m_start};
	const std::int64_t done {finished()};
	const std::int64_t waiting {unstarted()};
	std::int64_t in_flight {};
	double oldest {};
	for (const Device& d : m_devices)
	{
		in_flight += d.alive;
		oldest = std::max(oldest, d.oldest);
	}

	// The share is rounded down, so 100% means every particle
	const std::string share {std::to_string(m_total > 0 ? done * 100
		/ m_total : 100) + "%"};
	const std::string total {Output::count(m_total)};
	char buf[160];
	std::snprintf(buf, sizeof(buf), "  %4s  %*s / %s   %s elapsed",
		share.c_str(), static_cast<int>(total.size()) + 2,
		Output::count(done).c_str(), total.c_str(),
		Output::clock(elapsed).c_str());
	std::string line {buf};

	// The time left, from the work left at the recent cost of a pass
	if (done < m_total && done >= estimate_after * m_total)
	{
		Lifetimes::Tally all {m_bins.n};
		for (const Device& d : m_devices) all.add(d.tally);
		const Lifetimes::Estimate est {Lifetimes::estimate(m_bins, all,
			static_cast<double>(waiting))};

		const double left {time_left(est)};
		if (left > 0.0)
		{
			// Past a hundred times the run so far, the estimate is mostly
			// a guess at a tail nothing has reached yet
			if (left < 100.0 * std::max(elapsed, 60.0))
				line += "   " + Output::about(left) + " left";
		}
	}
	Output::raw(Output::Level::normal, line);

	if (heartbeat_line && waiting == 0 && in_flight > 0)
	{
		// The count right-aligned under the count of finished ones
		const std::string n {Output::count(in_flight)};
		const std::size_t end {10 + total.size()};
		std::string flight {std::string(end > n.size() ? end - n.size()
			: 1, ' ') + n + " in flight, oldest "};
		const double of_max {m_max_time > 0.0 ? oldest / m_max_time : 0.0};
		if (of_max >= 0.01)
			flight += "at " + Output::percent(of_max) + " of imp_max_time";
		else flight += "followed for " + Output::num(oldest, "s");
		Output::raw(Output::Level::normal, flight);
	}

	m_last_line = now;
	m_printed = done;
	if (m_num_prints > 0 && m_total > 0)
	{
		m_next = static_cast<int>(std::min<std::int64_t>(done * m_num_prints
			/ m_total + 1, m_num_prints + 1));
	}
}
