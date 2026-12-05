/**
* @file  timer.cpp
*
* @brief Timers for measuring how long each section of the code takes.
*
* Each Section has its own Accumulator holding the total time and number of
* calls. A section is timed either with a ScopedTimer, which times until it
* goes out of scope, or with Timer::start and Timer::stop. A summary of every
* section is printed at the end of the simulation.
*/
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "output.h"
#include "timer.h"


namespace Timer
{
	// ---------------------------------------------------------------
	// ScopedTimer
	// ---------------------------------------------------------------

	/**
	* Starts timing a section.
	*
	* If the section is already being timed, an error is printed and the
	* section is marked as not running, so neither this timer nor the one
	* already running records a duration.
	*
	* @param acc Accumulator of the section to time, from Timer::acc.
	*/
	ScopedTimer::ScopedTimer(Accumulator& acc)
		: m_acc(acc)
	{
		if (m_acc.running)
		{
			Output::warn("A timer was started while already running (a "
				"programming error); that time isn't counted.");
			m_acc.running = false;
			return;
		}
		m_acc.running = true;
		m_acc.start = std::chrono::steady_clock::now();
	}

	/**
	* Stops timing the section, adding the elapsed time to its total and
	* incrementing its number of calls.
	*/
	ScopedTimer::~ScopedTimer()
	{
		// If the constructor above bailed out due to a re-entrancy error, don't
		// record a bogus (or negative) duration.
		if (!m_acc.running) return;

		auto dur {std::chrono::steady_clock::now() - m_acc.start};
		m_acc.total_us += std::chrono::duration<double, std::micro>(dur)
			.count();
		m_acc.calls++;
		m_acc.running = false;
	}

	// ---------------------------------------------------------------
	// Timer
	// ---------------------------------------------------------------

	/**
	* Returns the accumulator for a section. Use with ScopedTimer.
	*
	* @param s Section to get the accumulator for.
	* @return Reference to the section's accumulator.
	*/
	Accumulator& Timer::acc(Section s)
	{
		return m_acc[static_cast<std::size_t>(s)];
	}

	/**
	* Returns the accumulator for a section, read-only.
	*
	* @param s Section to get the accumulator for.
	* @return Const reference to the section's accumulator.
	*/
	const Accumulator& Timer::acc(Section s) const
	{
		return m_acc[static_cast<std::size_t>(s)];
	}

	/**
	* Starts timing a section manually, for cases where scoping a
	* ScopedTimer isn't convenient. Prefer ScopedTimer where possible.
	*
	* If the section is already being timed, an error is printed and the
	* running timer is left alone.
	*
	* @param s Section to start timing.
	*/
	void Timer::start(Section s)
	{
		Accumulator& a {acc(s)};
		if (a.running)
		{
			Output::warn(std::string {"The timer for "} + section_name(s)
				+ " was started while already running (a programming "
				"error).");
			return;
		}
		a.running = true;
		a.start = std::chrono::steady_clock::now();
	}

	/**
	* Stops timing a section started with start, adding the elapsed time to
	* its total and incrementing its number of calls.
	*
	* If the section was not started, an error is printed.
	*
	* @param s Section to stop timing.
	*/
	void Timer::stop(Section s)
	{
		Accumulator& a {acc(s)};
		if (!a.running)
		{
			Output::warn(std::string {"The timer for "} + section_name(s)
				+ " was stopped without being started (a programming "
				"error).");
			return;
		}
		auto dur {std::chrono::steady_clock::now() - a.start};
		a.total_us += std::chrono::duration<double, std::micro>(dur).count();
		a.calls++;
		a.running = false;
	}

	/**
	* Adds another Timer's total times and number of calls into this one,
	* e.g., to combine the timers from each GPU.
	*
	* @param other Timer to merge into this one.
	*/
	void Timer::merge(const Timer& other)
	{
		// Sum every field for every section. Because this loops over the
		// full array instead of naming fields individually, adding a new
		// Section can never be silently forgotten here (this was the bug
		// in the old hand-written operator+).
		bool timed_loop {};
		for (std::size_t i = 0; i < m_acc.size(); ++i)
		{
			if (other.m_acc[i].calls > 0) timed_loop = true;
			m_acc[i].total_us += other.m_acc[i].total_us;
			m_acc[i].calls += other.m_acc[i].calls;
			// Deliberately don't merge `running`/`start` -- those describe
			// live, in-progress timing state and don't make sense summed
			// across Timer instances.
		}
		if (timed_loop) ++m_merged;
	}

	/**
	* @param s Section.
	* @return Its total time (s).
	*/
	double Timer::seconds(Section s) const
	{
		return acc(s).total_us * 1e-6;
	}

	/**
	* Returns the name of a section as printed in the summary.
	*
	* @param s Section to get the name of.
	* @return Name of the section, or "Unknown".
	*/
	const char* Timer::section_name(Section s)
	{
		switch (s)
		{
			case Section::Total:     return "Total";
			case Section::Read:      return "Read background";
			case Section::Imp:       return "Following impurities";
			case Section::Boris:     return "Boris algorithm";
			case Section::IonRec:    return "Ionization/recombination";
			case Section::Step:      return "Position update";
			case Section::Diffusion: return "Anomalous diffusion";
			case Section::Coll:      return "Collisions";
			case Section::Bounds:    return "Boundary conditions";
			case Section::FillSlots: return "Filling slots";
			case Section::FindCell:  return "Updating cell indices";
			case Section::Record:    return "Recording statistics";
			case Section::AllDead:   return "Checking particle state";
			case Section::Save:      return "Saving";
			default:                 return "Unknown";
		}
	}

	/**
	* Prints the Timing section, at verbose: the time of each section
	* that ran and its share of the total, nested as the sections are,
	* and for the routines of the main loop the number of calls and the
	* time per call:
	*
	*   Total                           6.23 s  100.0%
	*     Read background               6.8 ms    0.1%
	*     Following impurities          5.98 s   96.0%
	*       Boris algorithm             142 ms    2.3%   9,972 x 14.2 us
	*
	* With GPUs, the loop routines are the mean over the GPUs (which run
	* them at the same time), and since the kernels run asynchronously a
	* routine's time is mostly that of waiting for the ones before it.
	*/
	void Timer::print_summary() const
	{
		if (!Output::shown(Output::Level::verbose)) return;

		// (section, depth, whether it is a main loop routine)
		struct Row
		{
			Section section;
			int depth;
			bool loop;
		};
		const std::vector<Row> rows
		{
			{Section::Total,     0, false},
			{Section::Read,      1, false},
			{Section::Imp,       1, false},
			{Section::IonRec,    2, true},
			{Section::Coll,      2, true},
			{Section::Boris,     2, true},
			{Section::Step,      2, true},
			{Section::Diffusion, 2, true},
			{Section::Bounds,    2, true},
			{Section::FillSlots, 2, true},
			{Section::FindCell,  2, true},
			{Section::Record,    2, true},
			{Section::AllDead,   2, true},
			{Section::Save,      1, false},
		};
		const double total {seconds(Section::Total)};
		const double per {static_cast<double>(std::max(m_merged, 1))};

		struct Line
		{
			std::string label, time, share, calls;
		};
		std::vector<Line> lines {};
		std::size_t label_width {}, time_width {};
		for (const Row& r : rows)
		{
			const Accumulator& a {acc(r.section)};
			if (a.calls == 0) continue;
			const double t {a.total_us * 1e-6 / (r.loop ? per : 1.0)};
			Line line {std::string(static_cast<std::size_t>(2 * r.depth),
				' ') + section_name(r.section), Output::duration(t),
				total > 0.0 ? Output::percent(t / total, 1) : "", ""};
			if (r.loop)
			{
				const double calls {static_cast<double>(a.calls) / per};
				line.calls = Output::count(std::llround(calls)) + " x "
					+ Output::duration(t / calls);
			}
			label_width = std::max(label_width, line.label.size());
			time_width = std::max(time_width, line.time.size());
			lines.push_back(std::move(line));
		}

		// What the sections above don't cover: setting up the wall, the
		// source and the atomic data, and the results
		double covered {};
		for (const Section s : {Section::Read, Section::Imp, Section::Save})
			covered += seconds(s);
		if (total > 0.0 && total - covered > 0.0)
		{
			Line other {"  Setup and results", Output::duration(total
				- covered), Output::percent((total - covered) / total, 1),
				""};
			label_width = std::max(label_width, other.label.size());
			time_width = std::max(time_width, other.time.size());
			// After Read background, when it ran (setup comes next)
			const bool read {acc(Section::Read).calls > 0};
			lines.insert(lines.begin() + (read ? 2 : 1), std::move(other));
		}

		Output::section("Timing", Output::Level::verbose);
		std::string table {};
		for (const Line& l : lines)
		{
			char buf[200];
			std::snprintf(buf, sizeof(buf), "  %-*s  %*s  %6s%s%s\n",
				static_cast<int>(label_width), l.label.c_str(),
				static_cast<int>(time_width), l.time.c_str(), l.share.c_str(),
				l.calls.empty() ? "" : "   ", l.calls.c_str());
			table += buf;
		}
		Output::raw(Output::Level::verbose, table);
		if (m_merged > 0)
		{
			std::string note {m_merged > 1 ? "The loop routines are the mean "
				"over " + std::to_string(m_merged) + " GPUs. " : ""};
			Output::detail(note + "The GPU kernels run asynchronously, so a "
				"routine's time is mostly the wait for those launched before "
				"it.");
		}
	}
}
