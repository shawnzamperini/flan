/**
* @file  output.cpp
*
* @brief What Flan prints while it runs. See output.h for the conventions.
*/
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <unistd.h>

#include "output.h"

namespace Output
{
	namespace
	{
		/// A counted warning: its total so far and its text
		struct Counted
		{
			std::int64_t n {};
			std::string text {};
		};

		/// Everything the module keeps between calls
		struct State
		{
			int rank {-1};
			Level level {Level::normal};
			std::ostream* stream {nullptr};
			std::vector<std::string> warnings {};
			std::map<std::string, Counted> counted {};
			bool holding {false};
			std::string held {};
			std::mutex mutex {};
		};

		/// The module's state. A function-local static, so it is built
		/// before its first use whatever the order of static
		/// initialization.
		State& state()
		{
			static State s {};
			return s;
		}

		/// When the program started (when the library was loaded)
		const std::chrono::steady_clock::time_point program_start
			{std::chrono::steady_clock::now()};

		/// ANSI codes for the warning and error labels
		constexpr const char* yellow {"\033[1;33m"};
		constexpr const char* red {"\033[1;31m"};
		constexpr const char* plain {"\033[0m"};

		/// The stream written to
		std::ostream& out()
		{
			State& s {state()};
			return s.stream != nullptr ? *s.stream : std::cout;
		}

		/**
		* The rank, asked of MPI the first time if set_rank wasn't called.
		*
		* @return This process's rank, or 0 if MPI isn't running.
		*/
		int rank()
		{
			State& s {state()};
			if (s.rank < 0)
			{
				int initialized {};
				MPI_Initialized(&initialized);
				int r {};
				if (initialized) MPI_Comm_rank(MPI_COMM_WORLD, &r);
				s.rank = r;
			}
			return s.rank;
		}

		/**
		* Whether to color the warning label: only when writing to a
		* terminal, and never with NO_COLOR set (https://no-color.org).
		*/
		bool use_color()
		{
			return state().stream == nullptr && isatty(STDOUT_FILENO)
				&& std::getenv("NO_COLOR") == nullptr;
		}

		/// Writes text in one piece, so threads don't interleave lines
		/// (or keeps it, while held)
		void write(const std::string& text)
		{
			State& s {state()};
			std::lock_guard<std::mutex> lock {s.mutex};
			if (s.holding) s.held += text;
			else out() << text << std::flush;
		}

		/**
		* Wraps text at word boundaries.
		*
		* The first line starts with `prefix` (counted in its width), the
		* others with `hang` spaces. A newline in text starts a new line
		* (at the hang). A word wider than a line is put on a line of its
		* own rather than split, since splitting a file path or a number
		* would make it unreadable. Runs of spaces become one. Words joined
		* by no_break (see together) count as one word, and are printed
		* with spaces.
		*
		* @param prefix Start of the first line, e.g., indentation and a
		*        label.
		* @param hang Indentation of the lines after the first.
		* @param text Text to wrap.
		* @param max_width Widest line, in characters.
		* @return The wrapped lines, each ending in a newline.
		*/
		std::string wrap_prefixed(const std::string& prefix, int hang,
			const std::string& text, int max_width)
		{
			std::string result {};
			std::string line {prefix};
			bool line_has_word {false};
			const std::string indent(static_cast<std::size_t>(
				std::max(hang, 0)), ' ');

			const auto end_line = [&]()
			{
				// Trailing spaces would make the line look wider than it
				// is in an editor
				while (!line.empty() && line.back() == ' ') line.pop_back();
				std::replace(line.begin(), line.end(), no_break, ' ');
				result += line + '\n';
				line = indent;
				line_has_word = false;
			};

			std::istringstream paragraphs {text};
			std::string paragraph {};
			bool first_paragraph {true};
			while (std::getline(paragraphs, paragraph))
			{
				if (!first_paragraph) end_line();
				first_paragraph = false;

				std::istringstream words {paragraph};
				std::string word {};
				while (words >> word)
				{
					const std::size_t need {line.size()
						+ (line_has_word ? 1 : 0) + word.size()};
					if (line_has_word
						&& need > static_cast<std::size_t>(max_width))
					{
						end_line();
					}
					if (line_has_word) line += ' ';
					line += word;
					line_has_word = true;
				}
			}
			end_line();
			return result;
		}

		/// "1 warning" or "3 warnings"
		std::string plural(std::size_t n, const std::string& noun)
		{
			return count(static_cast<std::int64_t>(n)) + " " + noun
				+ (n == 1 ? "" : "s");
		}
	}

	// ------------------------------------------------------------------
	// Set-up
	// ------------------------------------------------------------------

	/**
	* Sets the MPI rank. Only rank 0 prints, apart from fatal errors.
	*
	* If this isn't called, the rank is asked of MPI the first time it is
	* needed (0 if MPI isn't running, as in the unit tests).
	*
	* @param r This process's rank in MPI_COMM_WORLD.
	*/
	void set_rank(int r) {state().rank = r;}

	/**
	* Sets the verbosity, from the verbosity input option.
	*
	* @param l The level: messages above it aren't printed.
	*/
	void set_level(Level l) {state().level = l;}

	/// @return The verbosity.
	Level level() {return state().level;}

	/**
	* Whether a message at a level is printed by this rank.
	*
	* Use this to skip work that only builds a message (e.g., a table)
	* when it won't be printed.
	*
	* @param at The message's level.
	* @return True on rank 0 if the verbosity is at least `at`.
	*/
	bool shown(Level at)
	{
		return rank() == 0 && static_cast<int>(at)
			<= static_cast<int>(state().level);
	}

	/**
	* Sends the output somewhere other than std::cout, e.g., a string
	* stream in a unit test.
	*
	* @param os The stream, or nullptr for std::cout.
	*/
	void set_stream(std::ostream* os) {state().stream = os;}

	/**
	* Clears the warnings and counts, and sets the level back to normal
	* and the rank to 0. The stream is left as it is. For the unit tests,
	* which use the module many times in one process.
	*/
	void reset()
	{
		State& s {state()};
		std::lock_guard<std::mutex> lock {s.mutex};
		s.rank = 0;
		s.level = Level::normal;
		s.warnings.clear();
		s.counted.clear();
		s.holding = false;
		s.held.clear();
	}

	/// @return Seconds since the program started.
	double elapsed()
	{
		return std::chrono::duration<double>(
			std::chrono::steady_clock::now() - program_start).count();
	}

	/**
	* Holds back everything printed from now on, until take_held, so it
	* can be printed after something that has to come first. For example,
	* the warnings from checking the options are printed after the options
	* themselves, though the checks have to run first. Warnings are still
	* kept for the list at the end as they happen.
	*/
	void hold()
	{
		std::lock_guard<std::mutex> lock {state().mutex};
		state().holding = true;
	}

	/**
	* Stops holding, and returns what hold held back, to be printed with
	* raw (at Level::quiet, since it was already filtered by level).
	*
	* @return The held lines, empty if none.
	*/
	std::string take_held()
	{
		State& s {state()};
		std::lock_guard<std::mutex> lock {s.mutex};
		s.holding = false;
		std::string text {};
		text.swap(s.held);
		return text;
	}

	// ------------------------------------------------------------------
	// Writing
	// ------------------------------------------------------------------

	/**
	* Wraps text to a width, at word boundaries.
	*
	* A newline in text starts a new line. A word wider than a line (a
	* long file path, say) is put on a line of its own, not split.
	*
	* @param text Text to wrap.
	* @param first_indent Spaces before the first line.
	* @param hang_indent Spaces before the other lines.
	* @param max_width Widest line, in characters.
	* @return The wrapped lines, each ending in a newline.
	*/
	std::string wrap(const std::string& text, int first_indent,
		int hang_indent, int max_width)
	{
		return wrap_prefixed(std::string(static_cast<std::size_t>(
			std::max(first_indent, 0)), ' '), hang_indent, text,
			max_width);
	}

	/**
	* Starts a section of the output: a blank line, then a heading rule
	* with the section's name and the time since the program started,
	*
	*   -- Background ------------------------------------------ 0:00:01
	*
	* The time is when the section starts, so how long each stage took
	* can be read from the headings while the run is still going.
	*
	* @param name The section's name, e.g., "Background".
	* @param at Level the section is printed at.
	*/
	void section(const std::string& name, Level at)
	{
		if (!shown(at)) return;
		const std::string left {"-- " + name + " "};
		const std::string right {" " + clock(elapsed())};
		const int fill {std::max(2, width - static_cast<int>(left.size()
			+ right.size()))};
		write("\n" + left + std::string(static_cast<std::size_t>(fill),
			'-') + right + "\n");
	}

	/**
	* Prints a message at a level, wrapped and indented.
	*
	* @param at Level the message is printed at.
	* @param text The message. A newline in it starts a new line.
	* @param indent Spaces before each line (2 puts it under a section).
	*/
	void message(Level at, const std::string& text, int indent)
	{
		if (!shown(at)) return;
		write(wrap(text, indent, indent));
	}

	/// A message at normal level. See message.
	void info(const std::string& text, int indent)
		{message(Level::normal, text, indent);}

	/// A message at verbose level. See message.
	void detail(const std::string& text, int indent)
		{message(Level::verbose, text, indent);}

	/// A message at debug level. See message.
	void debug(const std::string& text, int indent)
		{message(Level::debug, text, indent);}

	/**
	* Prints a label and a value, the value starting at value_column so
	* the values in a section line up:
	*
	*   Impurity      W, 20,000 particles, sputtered source
	*
	* A long value is wrapped under itself. A label too long for its
	* column pushes the value to the right of it.
	*
	* @param label Short name of the value, e.g., "Time step".
	* @param value The value with its unit, e.g., "1.00e-9 s".
	* @param at Level the line is printed at.
	*/
	void field(const std::string& label, const std::string& value,
		Level at)
	{
		if (!shown(at)) return;
		std::string prefix {"  " + label};
		if (static_cast<int>(prefix.size()) + 2 > value_column)
			prefix += "  ";
		else prefix.resize(static_cast<std::size_t>(value_column), ' ');
		write(wrap_prefixed(prefix, value_column, value, width));
	}

	/**
	* Prints lines as they are, for tables already laid out by the
	* caller. A newline is added if the text doesn't end in one.
	*
	* @param at Level the lines are printed at.
	* @param text The lines.
	*/
	void raw(Level at, const std::string& text)
	{
		if (!shown(at)) return;
		std::string lines {text};
		std::replace(lines.begin(), lines.end(), no_break, ' ');
		if (lines.empty() || lines.back() != '\n') lines += '\n';
		write(lines);
	}

	/**
	* Prints a warning and keeps it for the list at the end of the run.
	*
	* Warnings are printed at every verbosity, quiet included. Say what's
	* wrong and, if there is one, what to do about it. Only rank 0 prints
	* and keeps it, so call it with the same text on every rank (or only
	* on rank 0).
	*
	*   Warning: 2,737 particles reached imp_max_time (2.00e-5 s) before
	*            landing anywhere.
	*
	* @param text The warning, without "Warning:".
	*/
	void warn(const std::string& text)
	{
		if (!shown(Level::quiet)) return;
		const std::string label {"Warning:"};
		std::string lines {wrap_prefixed("  " + label + " ",
			2 + static_cast<int>(label.size()) + 1, text, width)};
		if (use_color())
		{
			lines = "  " + std::string(yellow) + label + plain
				+ lines.substr(2 + label.size());
		}
		write(lines);
		std::lock_guard<std::mutex> lock {state().mutex};
		state().warnings.push_back(text);
	}

	/**
	* Counts a warning that can happen many times, e.g., once per
	* particle, instead of printing it each time.
	*
	* Nothing is printed until report_counts, which sums the counts over
	* the ranks. Thread-safe, and any rank may call it.
	*
	* @param key Identifies the warning; the counts of calls with the same
	*        key are added.
	* @param n How many times it happened (added to the count).
	* @param text The warning, with "{n}" where the total goes, e.g.,
	*        "{n} particles reached imp_max_time."
	*/
	void count_warning(const std::string& key, std::int64_t n,
		const std::string& text)
	{
		State& s {state()};
		std::lock_guard<std::mutex> lock {s.mutex};
		Counted& c {s.counted[key]};
		c.n += n;
		c.text = text;
	}

	/**
	* Sums the counted warnings over the ranks and prints the ones that
	* happened, as warnings, then clears the counts.
	*
	* Every rank in comm must call it (when MPI is running), since the
	* counts are gathered on rank 0. A rank only knows the warnings it
	* counted itself, so each sends its keys, counts and texts.
	*
	* @param comm The communicator to sum over.
	*/
	void report_counts(MPI_Comm comm)
	{
		State& s {state()};
		std::map<std::string, Counted> totals {};
		{
			std::lock_guard<std::mutex> lock {s.mutex};
			totals = s.counted;
			s.counted.clear();
		}

		int initialized {};
		MPI_Initialized(&initialized);
		int nranks {1};
		if (initialized) MPI_Comm_size(comm, &nranks);
		if (nranks > 1)
		{
			// Serialize as key \x1f count \x1f text \x1e. The separators
			// are ASCII unit and record separators, which no message uses.
			std::string mine {};
			for (const auto& [key, c] : totals)
			{
				mine += key + '\x1f' + std::to_string(c.n) + '\x1f'
					+ c.text + '\x1e';
			}
			int my_size {static_cast<int>(mine.size())};
			int my_rank {};
			MPI_Comm_rank(comm, &my_rank);
			std::vector<int> sizes(static_cast<std::size_t>(nranks));
			MPI_Gather(&my_size, 1, MPI_INT, sizes.data(), 1, MPI_INT, 0,
				comm);
			std::vector<int> offsets(static_cast<std::size_t>(nranks));
			std::string all {};
			if (my_rank == 0)
			{
				int total {};
				for (int r {}; r < nranks; ++r)
				{
					offsets[static_cast<std::size_t>(r)] = total;
					total += sizes[static_cast<std::size_t>(r)];
				}
				all.resize(static_cast<std::size_t>(total));
			}
			MPI_Gatherv(mine.data(), my_size, MPI_CHAR, all.data(),
				sizes.data(), offsets.data(), MPI_CHAR, 0, comm);
			if (my_rank != 0) return;

			totals.clear();
			std::istringstream records {all};
			std::string record {};
			while (std::getline(records, record, '\x1e'))
			{
				const std::size_t a {record.find('\x1f')};
				const std::size_t b {record.find('\x1f', a + 1)};
				Counted& c {totals[record.substr(0, a)]};
				c.n += std::stoll(record.substr(a + 1, b - a - 1));
				c.text = record.substr(b + 1);
			}
		}

		for (const auto& [key, c] : totals)
		{
			if (c.n == 0) continue;
			std::string text {c.text};
			const std::size_t at {text.find("{n}")};
			if (at != std::string::npos) text.replace(at, 3, count(c.n));
			warn(text);
		}
	}

	/// @return The warnings printed so far, in order (rank 0).
	const std::vector<std::string>& warnings() {return state().warnings;}

	/**
	* Lists the run's warnings again under a heading of their own, so
	* they can be found at the end of a long log. Prints nothing if there
	* were none, or at quiet, where the log is short enough that the
	* warnings printed as they happened haven't scrolled away.
	*/
	void print_warning_list()
	{
		const std::vector<std::string>& list {state().warnings};
		if (list.empty() || !shown(Level::normal)) return;
		section(plural(list.size(), "warning"));
		std::string lines {};
		for (const std::string& w : list) lines += wrap("- " + w, 2, 4);
		write(lines);
	}

	/**
	* The text of a fatal error: "Error:" (with the rank, if given) and
	* the message, wrapped under itself.
	*
	* @param msg What went wrong.
	* @param r The rank, or -1 to leave it out.
	* @param color Whether to color the label.
	* @param wrapped Whether to wrap the message; if not, it is one line.
	* @return The lines, each ending in a newline.
	*/
	std::string error_text(const std::string& msg, int r, bool color,
		bool wrapped)
	{
		const std::string label {r >= 0 ? "Error (rank "
			+ std::to_string(r) + "):" : "Error:"};
		std::string lines {wrapped ? wrap_prefixed(label + " ",
			static_cast<int>(label.size()) + 1, msg, width)
			: label + " " + msg + "\n"};
		if (color)
			lines = std::string(red) + label + plain
				+ lines.substr(label.size());
		return lines;
	}

	/**
	* Sets up the progress of a stage.
	*
	* @param total Number of steps.
	* @param each Print every step at normal, not only slow ones.
	*/
	Progress::Progress(int total, bool each)
		: m_total {total}, m_each {each}, m_last {elapsed()}
	{}

	/**
	* Starts the next step: prints its line if the verbosity and the time
	* since the last line say so (see the class).
	*
	* @param name What the step does or reads, e.g., "plasma_00001.h5".
	*/
	void Progress::step(const std::string& name)
	{
		++m_done;
		const double now {elapsed()};
		const bool print {shown(Level::verbose) || (shown(Level::normal)
			&& (m_each || now - m_last >= quiet_time))};
		if (!print) return;
		m_last = now;

		const std::string total {std::to_string(m_total)};
		std::string done {std::to_string(m_done)};
		done.insert(0, total.size() > done.size()
			? total.size() - done.size() : 0, ' ');
		const std::string left {"  [" + done + "/" + total + "] " + name};
		const std::string right {clock(now)};
		const int gap {std::max(2, width - static_cast<int>(left.size()
			+ right.size()))};
		write(left + std::string(static_cast<std::size_t>(gap), ' ')
			+ right + "\n");
	}

	// ------------------------------------------------------------------
	// Numbers
	// ------------------------------------------------------------------

	/**
	* Formats a number to a number of significant figures, in fixed
	* notation from 0.001 to 99,999 and as 1.23e19 outside that. The
	* exponent has no "+" or leading zeros, which reads better and is
	* still understood by Python's float() and C++'s std::stod.
	*
	* @param x The number.
	* @param sig Significant figures (at least 1).
	* @return e.g., "107", "56.8", "0.00250", "1.31e19", "2.50e-7".
	*/
	std::string num(double x, int sig)
	{
		if (std::isnan(x)) return "nan";
		if (std::isinf(x)) return x > 0 ? "inf" : "-inf";
		if (x == 0.0) return "0";
		sig = std::max(sig, 1);

		// Round first, then look at the exponent, so 99999.6 becomes 1.00e5
		// and not 100000
		char buf[64];
		std::snprintf(buf, sizeof(buf), "%.*e", sig - 1, x);
		const char* e_at {std::strchr(buf, 'e')};
		const int exponent {std::atoi(e_at + 1)};
		if (exponent >= -3 && exponent < 5)
		{
			std::snprintf(buf, sizeof(buf), "%.*f",
				std::max(0, sig - 1 - exponent), x);
			return buf;
		}
		return std::string(static_cast<const char*>(buf), e_at) + "e"
			+ std::to_string(exponent);
	}

	/**
	* A number and its unit, separated by a space.
	*
	* @param x The number.
	* @param unit The unit, e.g., "eV".
	* @param sig Significant figures.
	* @return e.g., "107 eV".
	*/
	std::string num(double x, const std::string& unit, int sig)
		{return num(x, sig) + no_break + unit;}

	/**
	* A number written as briefly as it can be without losing digits (up
	* to 6 significant figures), for echoing input values as the user
	* likely typed them. The exponent is short, as in num.
	*
	* @param x The number.
	* @return e.g., "0.03", "5e-9", "183.84", "1e19", "20000".
	*/
	std::string exact(double x)
	{
		if (!std::isfinite(x)) return num(x);
		char buf[64];
		std::snprintf(buf, sizeof(buf), "%.6g", x);
		std::string s {buf};
		const std::size_t e {s.find('e')};
		if (e == std::string::npos) return s;
		return s.substr(0, e) + "e" + std::to_string(std::atoi(
			s.c_str() + e + 1));
	}

	/**
	* An input value and its unit, kept together when wrapped.
	*
	* @param x The number.
	* @param unit The unit, e.g., "eV".
	* @return e.g., "5e-9 s".
	*/
	std::string exact(double x, const std::string& unit)
		{return exact(x) + no_break + unit;}

	/**
	* Joins the words of text so wrapping keeps them on one line, e.g.,
	* "B = 2.00 T" (they are printed with spaces). For short phrases only:
	* a phrase longer than a line is printed past the line's end.
	*
	* @param text The phrase.
	* @return The phrase with its spaces replaced by no_break.
	*/
	std::string together(const std::string& text)
	{
		std::string joined {text};
		std::replace(joined.begin(), joined.end(), ' ', no_break);
		return joined;
	}

	/**
	* A whole number with commas between groups of three digits.
	*
	* @param n The number.
	* @return e.g., "20,000".
	*/
	std::string count(std::int64_t n)
	{
		const bool negative {n < 0};
		std::string digits {std::to_string(negative ? -n : n)};
		std::string result {};
		const int len {static_cast<int>(digits.size())};
		for (int i {}; i < len; ++i)
		{
			if (i > 0 && (len - i) % 3 == 0) result += ',';
			result += digits[static_cast<std::size_t>(i)];
		}
		return negative ? "-" + result : result;
	}

	/**
	* A fraction as a percentage. A share that would round to 0% or 100%
	* without being either is shown as "<1%" or ">99%", since "0%" for
	* something that happened (or "100%" for something that didn't always)
	* would mislead.
	*
	* @param fraction The fraction, e.g., 0.86.
	* @param decimals Decimal places.
	* @return e.g., "86%", "<1%", "99.9%".
	*/
	std::string percent(double fraction, int decimals)
	{
		if (!std::isfinite(fraction)) return num(fraction) + "%";
		decimals = std::max(decimals, 0);
		const double p {100.0 * fraction};
		const double step {std::pow(10.0, -decimals)};
		char buf[64];
		if (p > 0.0 && p < 0.5 * step)
		{
			std::snprintf(buf, sizeof(buf), "<%.*f%%", decimals, step);
		}
		else if (p < 100.0 && p >= 100.0 - 0.5 * step)
		{
			std::snprintf(buf, sizeof(buf), ">%.*f%%", decimals,
				100.0 - step);
		}
		else std::snprintf(buf, sizeof(buf), "%.*f%%", decimals, p);
		return buf;
	}

	/**
	* A time span in the unit that suits it.
	*
	* @param seconds The span.
	* @return e.g., "15.9 us", "1.26 ms", "6.23 s", "4 min 10 s",
	*         "2 h 05 min".
	*/
	std::string duration(double seconds)
	{
		if (!std::isfinite(seconds)) return num(seconds) + " s";
		const double s {std::abs(seconds)};
		const std::string sign {seconds < 0.0 ? "-" : ""};
		if (s == 0.0) return "0 s";
		if (s < 1e-3) return sign + num(s * 1e6) + " us";
		if (s < 1.0) return sign + num(s * 1e3) + " ms";
		if (s < 59.95) return sign + num(s) + " s";
		char buf[64];
		const long long whole {std::llround(s)};
		if (whole < 3600)
		{
			std::snprintf(buf, sizeof(buf), "%lld min %lld s", whole / 60,
				whole % 60);
		}
		else
		{
			const long long minutes {std::llround(s / 60.0)};
			std::snprintf(buf, sizeof(buf), "%lld h %02lld min",
				minutes / 60, minutes % 60);
		}
		return sign + buf;
	}

	/**
	* A rough time span, for an estimate such as the time left: two
	* significant figures in the largest unit that keeps the number at
	* least 1, after a tilde, so it doesn't read as exact.
	*
	* @param seconds The time span (s).
	* @return e.g., "~5 s", "~45 s", "~4.5 min", "~12 h", "~3 days".
	*/
	std::string about(double seconds)
	{
		if (!std::isfinite(seconds)) return "~?";
		seconds = std::max(seconds, 1.0);
		double value {seconds};
		const char* unit {"s"};
		if (seconds >= 2.0 * 86400.0)
		{
			value = seconds / 86400.0;
			unit = "days";
		}
		else if (seconds >= 3600.0)
		{
			value = seconds / 3600.0;
			unit = "h";
		}
		else if (seconds >= 60.0)
		{
			value = seconds / 60.0;
			unit = "min";
		}
		char buf[48];
		std::snprintf(buf, sizeof(buf), "~%.2g %s", value, unit);
		return buf;
	}

	/**
	* A time span as hours, minutes and seconds.
	*
	* @param seconds The span (rounded to the second).
	* @return e.g., "0:04:10", "12:00:00".
	*/
	std::string clock(double seconds)
	{
		const long long total {std::isfinite(seconds)
			? std::llround(std::max(seconds, 0.0)) : 0};
		char buf[64];
		std::snprintf(buf, sizeof(buf), "%lld:%02lld:%02lld", total / 3600,
			(total / 60) % 60, total % 60);
		return buf;
	}

	/**
	* A size in bytes, in decimal units (1 kB = 1000 B).
	*
	* @param n The size.
	* @return e.g., "512 B", "3.40 MB", "1.23 GB".
	*/
	std::string bytes(double n)
	{
		if (!std::isfinite(n) || n < 999.5)
			return num(std::round(n), 3) + " B";
		constexpr const char* units[] {"kB", "MB", "GB", "TB", "PB"};
		int u {-1};
		while (n >= 999.5 && u < 4)
		{
			n /= 1000.0;
			++u;
		}
		return num(n) + " " + units[u];
	}

	/**
	* A range of numbers, for a summary of something that varies over the
	* elements of a surface or the frames of a background. When both ends
	* print the same (e.g., a steady slab), it's one number, so a range
	* isn't implied where there's none.
	*
	* @param lo Smallest value.
	* @param hi Largest value.
	* @param unit Unit after the numbers, or "" for none.
	* @param sig Significant figures, as in num.
	* @return e.g., "0.304 to 223 V", or "56.8 V".
	*/
	std::string range(double lo, double hi, const std::string& unit,
		int sig)
	{
		const std::string a {num(lo, sig)};
		const std::string b {unit.empty() ? num(hi, sig)
			: num(hi, unit, sig)};
		if (a == num(hi, sig)) return b;
		return a + " to " + b;
	}

	/**
	* A file's name without its directory, which is enough to say which
	* file a message is about without a long path wrapping over lines.
	*
	* @param path The file's path.
	* @return The part after the last '/', or the whole path without one.
	*/
	std::string file_name(const std::string& path)
	{
		const std::size_t slash {path.find_last_of('/')};
		return slash == std::string::npos ? path : path.substr(slash + 1);
	}

	/**
	* The chemical symbol of an element, for messages such as "W, 20,000
	* particles".
	*
	* @param atom_num Atomic number.
	* @return The symbol, or "Z = <atom_num>" past the table.
	*/
	std::string element(int atom_num)
	{
		static const char* const symbols[] {"H", "He", "Li", "Be", "B",
			"C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
			"Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co",
			"Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb",
			"Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
			"In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce",
			"Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er",
			"Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt",
			"Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra",
			"Ac", "Th", "Pa", "U"};
		constexpr int known {static_cast<int>(sizeof(symbols)
			/ sizeof(symbols[0]))};
		if (atom_num >= 1 && atom_num <= known)
			return symbols[atom_num - 1];
		return "Z = " + std::to_string(atom_num);
	}

}  // namespace Output
