/**
* @file  output.h
*
* @brief What Flan prints while it runs: sections, wrapped messages,
*        aligned fields, warnings and number formats.
*
* Every message to the user goes through here, so the whole run's output
* looks the same: lines no wider than Output::width, a heading for each
* stage of the run, label/value lines whose values line up, numbers with
* units and a sensible number of digits, and one style for warnings.
*
* Only MPI rank 0 prints, so a message can be written without checking
* the rank. Each message has a level, and is printed only if the run's
* verbosity (the verbosity input option) is at least that level:
*
*   - quiet:   the banner, warnings, errors, the output file and the
*              total time
*   - normal:  what a user needs (the default)
*   - verbose: details that help check a run (e.g., file paths, the
*              timing of each routine)
*   - debug:   details that only help when debugging Flan
*
* Warnings are printed where they happen and listed again at the end of
* the run (print_warning_list), since an early one has scrolled away by
* then. Warnings that can happen many times (once per particle, say) are
* counted with count_warning instead, summed over the MPI ranks by
* report_counts and printed once.
*
* Writes are serialized with a mutex, so OpenMP threads and the threads
* that drive the GPUs don't interleave their lines.
*/
#ifndef FLAN_OUTPUT_H
#define FLAN_OUTPUT_H

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

#include "mpi.h"

namespace Output
{
	/// How much is printed. Each level includes the ones below it.
	enum class Level : int
	{
		quiet = 0,
		normal = 1,
		verbose = 2,
		debug = 3,
	};

	/// Widest line Flan prints, in characters. Below 80 so the output
	/// reads comfortably in a terminal, an editor or a batch log.
	inline constexpr int width {72};

	/// Column where a field's value starts (see field)
	inline constexpr int value_column {16};

	/// Joins words that wrapping must not split (see together). The
	/// ASCII unit separator, which no message uses otherwise.
	inline constexpr char no_break {'\x1f'};

	// ------------------------------------------------------------------
	// Set-up
	// ------------------------------------------------------------------

	/// Sets the MPI rank. Only rank 0 prints (apart from errors).
	void set_rank(int rank);

	/// Sets the verbosity. It is normal until this is called.
	void set_level(Level level);

	/// The verbosity.
	Level level();

	/// Whether a message at this level is printed (by this rank).
	bool shown(Level at);

	/// Sends the output to os instead of std::cout (nullptr for
	/// std::cout again). For the unit tests.
	void set_stream(std::ostream* os);

	/// Clears the warnings, counts and section times, and sets the level
	/// back to normal and the rank to 0. For the unit tests.
	void reset();

	/// Seconds since the program started.
	double elapsed();

	/// Holds back what is printed from now on, until take_held.
	void hold();

	/// Stops holding and returns what was held back (unprinted).
	std::string take_held();

	// ------------------------------------------------------------------
	// Writing
	// ------------------------------------------------------------------

	/// Wraps text to at most `max_width` characters per line.
	std::string wrap(const std::string& text, int first_indent,
		int hang_indent, int max_width = width);

	/// Starts a section: a heading with the time since the start.
	void section(const std::string& name, Level at = Level::normal);

	/// A message, wrapped, indented under the current section.
	void info(const std::string& text, int indent = 2);

	/// A message at verbose level.
	void detail(const std::string& text, int indent = 2);

	/// A message at debug level.
	void debug(const std::string& text, int indent = 2);

	/// A message at the given level.
	void message(Level at, const std::string& text, int indent = 2);

	/// An aligned "label  value" line, the value wrapped under itself.
	void field(const std::string& label, const std::string& value,
		Level at = Level::normal);

	/// Lines printed as they are (tables), at the given level.
	void raw(Level at, const std::string& text);

	/// A warning, printed now and listed again at the end of the run.
	void warn(const std::string& text);

	/// Adds n to a warning that is counted rather than printed each time.
	void count_warning(const std::string& key, std::int64_t n,
		const std::string& text);

	/// Sums the counted warnings over the ranks and prints them as
	/// warnings. Collective over comm when MPI is running.
	void report_counts(MPI_Comm comm = MPI_COMM_WORLD);

	/// The warnings printed so far (rank 0), in order.
	const std::vector<std::string>& warnings();

	/// Lists the warnings of the run under a heading of their own.
	void print_warning_list();

	/// The text of a fatal error, wrapped, with its label.
	std::string error_text(const std::string& msg, int rank = -1,
		bool color = false, bool wrapped = true);

	/**
	* Progress through the steps of a stage that may take a while, such as
	* reading a background's files. Call step at the start of each step;
	* it prints a line naming the step, its number and the time since
	* the start,
	*
	*   [ 3/14] ion temperature                                  0:00:12
	*
	* At verbose every step is printed. At normal, every step is printed
	* if `each` is set (for a few big steps, e.g., one per file), and
	* otherwise only a step that starts at least `quiet_time` seconds
	* after the last line printed, so a stage that's quick prints nothing
	* and a slow one shows it is still going.
	*/
	class Progress
	{
	public:
		/// Seconds without a line before a step is printed at normal
		static constexpr double quiet_time {5.0};

		/**
		* @param total Number of steps.
		* @param each Print every step at normal.
		*/
		Progress(int total, bool each);

		/// Starts the next step, called `name`.
		void step(const std::string& name);

	private:
		int m_total {};
		int m_done {};
		bool m_each {};
		double m_last {};
	};

	// ------------------------------------------------------------------
	// Numbers
	// ------------------------------------------------------------------

	/// A number to `sig` significant figures, fixed or as 1.23e19.
	std::string num(double x, int sig = 3);

	/// A number followed by a unit, kept together when wrapped. The
	/// result holds no_break, so print it through this module's writers
	/// (not straight to a stream).
	std::string num(double x, const std::string& unit, int sig = 3);

	/// A number as short as it can be written exactly (an input value):
	/// 0.03, 5e-9, 183.84.
	std::string exact(double x);

	/// An input value and its unit, kept together when wrapped.
	std::string exact(double x, const std::string& unit);

	/// Text whose words wrapping keeps on one line: "B = 2.00 T".
	std::string together(const std::string& text);

	/// A whole number with thousands separators: 20,000.
	std::string count(std::int64_t n);

	/// A fraction as a percentage: 0.86 -> "86%".
	std::string percent(double fraction, int decimals = 0);

	/// A time span with its unit: 15.9 us, 6.23 s, 4 min 10 s.
	std::string duration(double seconds);

	/// A rough time span, for an estimate: ~5 s, ~4.5 min, ~12 h.
	std::string about(double seconds);

	/// A clock time span: 0:04:10.
	std::string clock(double seconds);

	/// A size in bytes: 3.40 MB.
	std::string bytes(double n);

	/// The chemical symbol of an element: 74 -> "W".
	std::string element(int atom_num);

	/// A range of numbers, "0.304 to 223 V", or one number if both ends
	/// print the same: "56.8 V".
	std::string range(double lo, double hi, const std::string& unit = "",
		int sig = 3);

	/// A file's name without its directory: "/a/b/scd50_w.dat" ->
	/// "scd50_w.dat". Messages name files this way, and give the full
	/// path at verbose.
	std::string file_name(const std::string& path);

}  // namespace Output

#endif
