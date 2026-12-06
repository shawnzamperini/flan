/**
* @file test_output_cpu.cpp
*
* @brief Tests of the Output module: wrapping, levels, rank 0 only,
*        sections, fields, warnings and the number formats, and the
*        verbosity option.
*/
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "options.h"
#include "output.h"

namespace
{
	/// Splits text into its lines (without the newlines)
	std::vector<std::string> lines_of(const std::string& text)
	{
		std::vector<std::string> lines {};
		std::istringstream in {text};
		std::string line {};
		while (std::getline(in, line)) lines.push_back(line);
		return lines;
	}

	/// Sends the module's output to a string for each test
	class OutputCPU : public ::testing::Test
	{
	protected:
		std::ostringstream m_out {};

		void SetUp() override
		{
			Output::reset();
			Output::set_stream(&m_out);
		}

		void TearDown() override
		{
			Output::set_stream(nullptr);
			Output::reset();
		}
	};

	/// A long text with a long word in it
	const std::string long_text {"The sputtered source is made from the "
		"ion flux onto every wall element, with yields from "
		"/a/very/long/path/to/some/directory/with/the/yield/tables/"
		"D_on_W.h5 and impact energies from the sheath, and this sentence "
		"keeps going so that it needs several lines."};
}

/// No line is wider than asked, the indents are as asked, words aren't
/// split, and the text is all there in order
TEST_F(OutputCPU, WrapWidthAndIndent)
{
	for (const int w : {30, 50, Output::width})
	{
		const std::string wrapped {Output::wrap(long_text, 2, 6, w)};
		const auto lines {lines_of(wrapped)};
		ASSERT_GT(lines.size(), 2u);
		std::string joined {};
		for (std::size_t i {}; i < lines.size(); ++i)
		{
			const std::string& l {lines[i]};
			const bool long_word {l.find("/a/very") != std::string::npos};
			if (!long_word) EXPECT_LE(static_cast<int>(l.size()), w) << l;
			const std::size_t indent {i == 0 ? 2u : 6u};
			EXPECT_EQ(l.find_first_not_of(' '), indent) << l;
			EXPECT_NE(l.back(), ' ');
			joined += (i == 0 ? "" : " ") + l.substr(indent);
		}
		EXPECT_EQ(joined, long_text);
	}
}

/// A newline in the text starts a new line at the hang
TEST_F(OutputCPU, WrapNewlines)
{
	EXPECT_EQ(Output::wrap("one two\nthree", 2, 4), "  one two\n    three\n");
	EXPECT_EQ(Output::wrap("", 2, 4), "\n");
}

/// Messages are printed only at or below the verbosity
TEST_F(OutputCPU, Levels)
{
	Output::info("normal message");
	Output::detail("verbose message");
	Output::debug("debug message");
	EXPECT_NE(m_out.str().find("normal message"), std::string::npos);
	EXPECT_EQ(m_out.str().find("verbose message"), std::string::npos);
	EXPECT_EQ(m_out.str().find("debug message"), std::string::npos);

	m_out.str("");
	Output::set_level(Output::Level::verbose);
	Output::detail("verbose message");
	Output::debug("debug message");
	EXPECT_NE(m_out.str().find("verbose message"), std::string::npos);
	EXPECT_EQ(m_out.str().find("debug message"), std::string::npos);

	// Quiet leaves out normal messages, but not warnings
	m_out.str("");
	Output::set_level(Output::Level::quiet);
	Output::info("normal message");
	Output::section("Background");
	Output::warn("something is off");
	EXPECT_EQ(m_out.str().find("normal message"), std::string::npos);
	EXPECT_EQ(m_out.str().find("Background"), std::string::npos);
	EXPECT_NE(m_out.str().find("Warning: something is off"),
		std::string::npos);
	EXPECT_TRUE(Output::shown(Output::Level::quiet));
	EXPECT_FALSE(Output::shown(Output::Level::normal));
}

/// Only rank 0 prints or keeps warnings
TEST_F(OutputCPU, RankZeroOnly)
{
	Output::set_rank(1);
	Output::info("from rank 1");
	Output::warn("warning on rank 1");
	Output::field("Label", "value");
	EXPECT_TRUE(m_out.str().empty());
	EXPECT_TRUE(Output::warnings().empty());
	EXPECT_FALSE(Output::shown(Output::Level::quiet));
}

/// A section heading is a rule the full width, with the name and time
TEST_F(OutputCPU, Section)
{
	Output::section("Background");
	const auto lines {lines_of(m_out.str())};
	ASSERT_EQ(lines.size(), 2u);
	EXPECT_TRUE(lines[0].empty());
	EXPECT_EQ(static_cast<int>(lines[1].size()), Output::width);
	EXPECT_EQ(lines[1].rfind("-- Background ---", 0), 0u);
	EXPECT_EQ(lines[1].substr(lines[1].size() - 8), " 0:00:00");
}

/// Field values start at value_column and wrap under themselves
TEST_F(OutputCPU, FieldAlignment)
{
	Output::field("Impurity", "W, 20,000 particles");
	Output::field("Source", long_text);
	Output::field("A label too long", "value");
	const auto lines {lines_of(m_out.str())};
	ASSERT_GT(lines.size(), 3u);
	const auto col {static_cast<std::size_t>(Output::value_column)};
	EXPECT_EQ(lines[0], "  Impurity" + std::string(col - 10, ' ')
		+ "W, 20,000 particles");
	for (std::size_t i {1}; i + 1 < lines.size(); ++i)
	{
		EXPECT_EQ(lines[i].find_first_not_of(' '), i == 1 ? 2u : col)
			<< lines[i];
		EXPECT_EQ(lines[i].substr(col).front() != ' ', true);
	}
	EXPECT_EQ(lines.back(), "  A label too long  value");
}

/// Warnings are printed with their label, wrapped under the text, and
/// listed again at the end
TEST_F(OutputCPU, WarningsAndList)
{
	Output::warn(long_text);
	Output::warn("second one");
	auto lines {lines_of(m_out.str())};
	EXPECT_EQ(lines[0].rfind("  Warning: The sputtered", 0), 0u);
	EXPECT_EQ(lines[1].find_first_not_of(' '), 11u);
	ASSERT_EQ(Output::warnings().size(), 2u);

	m_out.str("");
	Output::print_warning_list();
	lines = lines_of(m_out.str());
	EXPECT_EQ(lines[1].rfind("-- 2 warnings ---", 0), 0u);
	EXPECT_EQ(lines[2].rfind("  - The sputtered", 0), 0u);
	EXPECT_EQ(lines[3].find_first_not_of(' '), 4u);
	EXPECT_EQ(lines.back(), "  - second one");
}

/// No list when there were no warnings
TEST_F(OutputCPU, NoWarningList)
{
	Output::print_warning_list();
	EXPECT_TRUE(m_out.str().empty());
}

/// At quiet, the warnings print as they happen, but not again at the end
TEST_F(OutputCPU, NoWarningListWhenQuiet)
{
	Output::set_level(Output::Level::quiet);
	Output::warn("a warning");
	EXPECT_NE(m_out.str().find("Warning: a warning"), std::string::npos);
	m_out.str("");
	Output::print_warning_list();
	EXPECT_TRUE(m_out.str().empty());
}

/// Counted warnings are summed, printed once with the total, and those
/// that never happened are left out
TEST_F(OutputCPU, CountedWarnings)
{
	for (int i {}; i < 3; ++i)
	{
		Output::count_warning("max_time", 1000, "{n} particles reached "
			"imp_max_time.");
	}
	Output::count_warning("never", 0, "{n} never happened.");
	EXPECT_TRUE(m_out.str().empty());
	Output::report_counts();
	EXPECT_EQ(m_out.str(), "  Warning: 3,000 particles reached "
		"imp_max_time.\n");
	ASSERT_EQ(Output::warnings().size(), 1u);

	// The counts start again from zero
	m_out.str("");
	Output::report_counts();
	EXPECT_TRUE(m_out.str().empty());
}

/// A fatal error's text: label, rank, wrapping
TEST_F(OutputCPU, ErrorText)
{
	EXPECT_EQ(Output::error_text("Bad input.", -1), "Error: Bad input.\n");
	EXPECT_EQ(Output::error_text("Bad input.", 3),
		"Error (rank 3): Bad input.\n");
	const auto lines {lines_of(Output::error_text(long_text, 0))};
	ASSERT_GT(lines.size(), 2u);
	EXPECT_EQ(lines[1].find_first_not_of(' '), 16u);
	EXPECT_EQ(Output::error_text(long_text, -1, false, false),
		"Error: " + long_text + "\n");
}

/// Phrases joined with together (and numbers with their units) aren't
/// split by wrapping, and are printed with spaces
TEST_F(OutputCPU, Together)
{
	const std::string text {"aaaa bbbb " + Output::together("B = 2 T")
		+ " " + Output::num(3.0, "eV")};
	EXPECT_EQ(Output::wrap(text, 0, 2, 12), "aaaa bbbb\n  B = 2 T\n"
		"  3.00 eV\n");
	Output::field("Values", text);
	Output::raw(Output::Level::normal, Output::num(1.0, "s"));
	EXPECT_EQ(m_out.str().find(Output::no_break), std::string::npos);
	EXPECT_NE(m_out.str().find("1.00 s"), std::string::npos);
}

/// Held-back output comes out where it's printed, in order, and is
/// still counted as a warning when it happens
TEST_F(OutputCPU, Hold)
{
	Output::hold();
	Output::warn("held warning");
	EXPECT_TRUE(m_out.str().empty());
	EXPECT_EQ(Output::warnings().size(), 1u);
	const std::string held {Output::take_held()};
	Output::info("first");
	Output::raw(Output::Level::quiet, held);
	EXPECT_EQ(m_out.str(), "  first\n  Warning: held warning\n");
	EXPECT_TRUE(Output::take_held().empty());
}

/// Input values as typed
TEST_F(OutputCPU, Exact)
{
	EXPECT_EQ(Output::exact(0.03), "0.03");
	EXPECT_EQ(Output::exact(5e-9), "5e-9");
	EXPECT_EQ(Output::exact(1e19), "1e19");
	EXPECT_EQ(Output::exact(183.84), "183.84");
	EXPECT_EQ(Output::exact(20000.0), "20000");
	EXPECT_EQ(Output::exact(1.95033e-5), "1.95033e-5");
	EXPECT_EQ(Output::together(Output::exact(2.0, "T")), "2"
		+ std::string(1, Output::no_break) + "T");
	EXPECT_EQ(Output::element(74), "W");
	EXPECT_EQ(Output::element(1), "H");
	EXPECT_EQ(Output::element(200), "Z = 200");
}

/// Numbers to three significant figures, fixed or with a short exponent
TEST_F(OutputCPU, Num)
{
	EXPECT_EQ(Output::num(0.0), "0");
	EXPECT_EQ(Output::num(106.783), "107");
	EXPECT_EQ(Output::num(56.7833), "56.8");
	EXPECT_EQ(Output::num(0.0025), "0.00250");
	EXPECT_EQ(Output::num(20000.0), "20000");
	EXPECT_EQ(Output::num(99999.6), "1.00e5");
	EXPECT_EQ(Output::num(1.30734e19), "1.31e19");
	EXPECT_EQ(Output::num(1.95084e-07), "1.95e-7");
	EXPECT_EQ(Output::num(-2.5e-5), "-2.50e-5");
	EXPECT_EQ(Output::num(3.14159, 5), "3.1416");
	EXPECT_EQ(Output::num(1e-9, "s"), std::string("1.00e-9")
		+ Output::no_break + "s");
	EXPECT_EQ(Output::num(1.0 / 0.0), "inf");
	EXPECT_DOUBLE_EQ(std::stod(Output::num(1.30734e19)), 1.31e19);
}

/// Counts, percentages, times and sizes
TEST_F(OutputCPU, OtherFormats)
{
	EXPECT_EQ(Output::count(0), "0");
	EXPECT_EQ(Output::count(999), "999");
	EXPECT_EQ(Output::count(20000), "20,000");
	EXPECT_EQ(Output::count(-1234567), "-1,234,567");

	EXPECT_EQ(Output::percent(0.86), "86%");
	EXPECT_EQ(Output::percent(0.0), "0%");
	EXPECT_EQ(Output::percent(1.0), "100%");
	EXPECT_EQ(Output::percent(0.001), "<1%");
	EXPECT_EQ(Output::percent(0.999), ">99%");
	EXPECT_EQ(Output::percent(0.4567, 1), "45.7%");
	EXPECT_EQ(Output::percent(0.9996, 1), ">99.9%");

	EXPECT_EQ(Output::duration(0.0), "0 s");
	EXPECT_EQ(Output::duration(15.9055e-6), "15.9 us");
	EXPECT_EQ(Output::duration(1.26e-3), "1.26 ms");
	EXPECT_EQ(Output::duration(6.23), "6.23 s");
	EXPECT_EQ(Output::duration(250.0), "4 min 10 s");
	EXPECT_EQ(Output::duration(7500.0), "2 h 05 min");

	EXPECT_EQ(Output::clock(0.4), "0:00:00");
	EXPECT_EQ(Output::clock(250.0), "0:04:10");
	EXPECT_EQ(Output::clock(43200.0), "12:00:00");

	EXPECT_EQ(Output::bytes(512.0), "512 B");
	EXPECT_EQ(Output::bytes(3.4e6), "3.40 MB");
	EXPECT_EQ(Output::bytes(999.7e3), "1.00 MB");
	EXPECT_EQ(Output::bytes(1.234e9), "1.23 GB");
}

/// Ranges collapse to one number when both ends print the same, and file
/// names drop their directory
TEST_F(OutputCPU, RangeAndFileName)
{
	const std::string nb(1, Output::no_break);
	EXPECT_EQ(Output::range(0.304065, 223.052, "V"), "0.304 to 223" + nb
		+ "V");
	EXPECT_EQ(Output::range(56.7833, 56.7834, "V"), "56.8" + nb + "V");
	EXPECT_EQ(Output::range(1e12, 3e12), "1.00e12 to 3.00e12");
	EXPECT_EQ(Output::range(2.0, 2.0), "2.00");

	EXPECT_EQ(Output::file_name("/a/b/scd50_w.dat"), "scd50_w.dat");
	EXPECT_EQ(Output::file_name("plasma_00000.h5"), "plasma_00000.h5");
	EXPECT_EQ(Output::file_name("dir/"), "");
}

/// Rough time spans for estimates: two significant figures, the unit
/// that keeps the number at least 1
TEST_F(OutputCPU, About)
{
	EXPECT_EQ(Output::about(0.2), "~1 s");
	EXPECT_EQ(Output::about(4.6), "~4.6 s");
	EXPECT_EQ(Output::about(45.2), "~45 s");
	EXPECT_EQ(Output::about(270.0), "~4.5 min");
	EXPECT_EQ(Output::about(720.0), "~12 min");
	EXPECT_EQ(Output::about(5400.0), "~1.5 h");
	EXPECT_EQ(Output::about(3.0 * 86400.0), "~3 days");
}

/// The verbosity option and its control integer, the values of
/// Output::Level
TEST(OutputOptionCPU, Verbosity)
{
	Options::Options opts {};
	EXPECT_EQ(opts.verbosity(), "normal");
	EXPECT_EQ(opts.verbosity_int(),
		static_cast<int>(Output::Level::normal));
	const std::vector<std::pair<std::string, Output::Level>> cases {
		{"quiet", Output::Level::quiet},
		{"normal", Output::Level::normal},
		{"verbose", Output::Level::verbose},
		{"debug", Output::Level::debug}};
	for (const auto& [name, level] : cases)
	{
		opts.set_verbosity(name);
		EXPECT_EQ(opts.verbosity(), name);
		EXPECT_EQ(opts.verbosity_int(), static_cast<int>(level));
	}
	EXPECT_EXIT(opts.set_verbosity("loud"), ::testing::ExitedWithCode(1),
		"verbosity not recognized: loud");
}
