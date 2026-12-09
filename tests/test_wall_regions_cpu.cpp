/*
* Tests for the wall regions (wall_regions.cpp): reading the regions
* file, the checks on it, and the coverage of a surface element, the
* share of its segment x toroidal extent inside the regions.
*/

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <numbers>
#include <random>
#include <string>
#include <unistd.h>

#include "wall_regions.h"

namespace
{
	constexpr double pi {std::numbers::pi};
	constexpr double deg {pi / 180.0};

	// Writes a regions file to a temporary path, removed after each test
	class WallRegionsTest : public testing::Test
	{
	protected:
		std::string m_path {(std::filesystem::temp_directory_path()
			/ ("flan_test_wall_regions_" + std::to_string(getpid())
			+ ".txt")).string()};

		void TearDown() override {std::filesystem::remove(m_path);}

		WallRegions::Regions read(const std::string& text) const
		{
			std::ofstream(m_path) << text;
			return WallRegions::Regions(m_path);
		}

		// Writes text and expects reading it to stop with msg
		void expect_error(const std::string& text, const std::string& msg)
		{
			std::ofstream(m_path) << text;
			EXPECT_EXIT(WallRegions::Regions {m_path},
				testing::ExitedWithCode(EXIT_FAILURE), msg) << text;
		}
	};

	// The unit square [0, 1] x [0, 1] as a region of coverage c
	std::string square(const double c = 1.0, const double r0 = 0.0,
		const double z0 = 0.0, const double size = 1.0)
	{
		const double r1 {r0 + size};
		const double z1 {z0 + size};
		return "region\ncoverage " + std::to_string(c) + "\n"
			+ std::to_string(r0) + " " + std::to_string(z0) + "\n"
			+ std::to_string(r1) + " " + std::to_string(z0) + "\n"
			+ std::to_string(r1) + " " + std::to_string(z1) + "\n"
			+ std::to_string(r0) + " " + std::to_string(z1) + "\nend\n";
	}

	// Coverage of a segment with no toroidal extent
	double seg(const WallRegions::Regions& w, const double R0,
		const double Z0, const double R1, const double Z1)
	{
		return w.coverage(R0, Z0, R1, Z1, 0.0, 0.0, true);
	}
}

// What the file says ends up in the regions: names, defaults, comments,
// a closing vertex dropped, a leading + accepted
TEST_F(WallRegionsTest, Reads)
{
	const WallRegions::Regions w {read(
		"# Wall regions\n"
		"outside 0.25   # the rest\n"
		"\n"
		"region outer target\n"
		"phi -30 +30\n"
		"0 0\n1 0\n1 1\n0 1\n0 0   # closed\n"
		"end\n"
		"region\n"
		"coverage 0.5\n"
		"2 0\n3 0\n2.5 1e0\n"
		"end\n")};
	EXPECT_EQ(w.path(), m_path);
	EXPECT_EQ(w.outside(), 0.25);
	ASSERT_EQ(w.regions().size(), 2u);

	const auto& a {w.regions()[0]};
	EXPECT_EQ(a.name, "outer target");
	EXPECT_EQ(a.coverage, 1.0);
	EXPECT_TRUE(a.has_phi);
	EXPECT_EQ(a.phi_lo, -30.0);
	EXPECT_EQ(a.phi_hi, 30.0);
	EXPECT_EQ(a.R, (std::vector<double> {0, 1, 1, 0}));
	EXPECT_EQ(a.Z, (std::vector<double> {0, 0, 1, 1}));

	const auto& b {w.regions()[1]};
	EXPECT_EQ(b.name, "region 2");
	EXPECT_EQ(b.coverage, 0.5);
	EXPECT_FALSE(b.has_phi);
	EXPECT_EQ(b.Z, (std::vector<double> {0, 0, 1}));
}

// Segments inside, outside, half in and across a square
TEST_F(WallRegionsTest, Square)
{
	const WallRegions::Regions w {read(square())};
	EXPECT_DOUBLE_EQ(seg(w, 0.25, 0.5, 0.75, 0.5), 1.0);
	EXPECT_DOUBLE_EQ(seg(w, 2.0, 0.5, 3.0, 0.5), 0.0);
	EXPECT_DOUBLE_EQ(seg(w, 0.5, 0.5, 1.5, 0.5), 0.5);
	EXPECT_DOUBLE_EQ(seg(w, 1.5, 0.5, 0.5, 0.5), 0.5);
	EXPECT_DOUBLE_EQ(seg(w, -1.0, 0.25, 2.0, 0.25), 1.0 / 3.0);

	// From (0.5, 0) to (1.5, 1), out through the right side: in while
	// R < 1, half of it
	EXPECT_DOUBLE_EQ(seg(w, 0.5, 0.0, 1.5, 1.0), 0.5);

	// Through two corners, (-1, -1) to (2, 2): in the middle third
	EXPECT_NEAR(seg(w, -1.0, -1.0, 2.0, 2.0), 1.0 / 3.0, 1e-14);

	// A segment of zero length is a point
	EXPECT_EQ(seg(w, 0.5, 0.5, 0.5, 0.5), 1.0);
	EXPECT_EQ(seg(w, 1.5, 0.5, 1.5, 0.5), 0.0);
}

// A concave polygon (a U) that a segment goes in, out and back into
TEST_F(WallRegionsTest, Concave)
{
	const WallRegions::Regions w {read("region U\n"
		"0 0\n3 0\n3 2\n2 2\n2 1\n1 1\n1 2\n0 2\nend\n")};
	EXPECT_NEAR(seg(w, 0.0, 1.5, 3.0, 1.5), 2.0 / 3.0, 1e-14);
	EXPECT_NEAR(seg(w, -1.0, 1.5, 4.0, 1.5), 2.0 / 5.0, 1e-14);
	EXPECT_NEAR(seg(w, 1.5, 0.5, 1.5, 1.5), 0.5, 1e-14);
	EXPECT_DOUBLE_EQ(seg(w, 1.2, 1.2, 1.8, 1.8), 0.0);
}

// Later regions win where they overlap, so they make holes and patches
TEST_F(WallRegionsTest, Overlaps)
{
	const std::string big {square(1.0)};
	const std::string hole {square(0.0, 0.4, 0.4, 0.2)};
	const std::string patch {square(0.5, 0.4, 0.4, 0.2)};

	EXPECT_NEAR(seg(read(big + hole), 0.0, 0.5, 1.0, 0.5), 0.8, 1e-14);
	EXPECT_NEAR(seg(read(big + patch), 0.0, 0.5, 1.0, 0.5), 0.9, 1e-14);
	EXPECT_NEAR(seg(read(hole + big), 0.0, 0.5, 1.0, 0.5), 1.0, 1e-14);

	// Outside every region is the outside value
	const WallRegions::Regions w {read("outside 0.25\n" + big)};
	EXPECT_NEAR(seg(w, 0.5, 0.5, 1.5, 0.5), 0.625, 1e-14);
	EXPECT_EQ(w.coverage_at(2.0, 2.0, 0.0, true), 0.25);
}

// A segment along an edge shared by two regions is in exactly one of
// them, so a tiled wall is covered once
TEST_F(WallRegionsTest, SharedEdges)
{
	const std::string a {square(1.0, 0.0, 0.0)};
	const std::string b {square(1.0, 0.0, 1.0)};
	const std::string c {square(1.0, 1.0, 0.0)};

	// Along the edge between a (below) and b (above)
	const double one_a {seg(read(a), 0.2, 1.0, 0.8, 1.0)};
	const double one_b {seg(read(b), 0.2, 1.0, 0.8, 1.0)};
	EXPECT_TRUE(one_a == 0.0 || one_a == 1.0);
	EXPECT_EQ(one_a + one_b, 1.0);
	EXPECT_EQ(seg(read(a + b), 0.2, 1.0, 0.8, 1.0), 1.0);

	// Along the edge between a (left) and c (right)
	const double two_a {seg(read(a), 1.0, 0.2, 1.0, 0.8)};
	const double two_c {seg(read(c), 1.0, 0.2, 1.0, 0.8)};
	EXPECT_EQ(two_a + two_c, 1.0);

	// Along an edge and past its ends: only the edge's part can count
	const double past {seg(read(a + b), -1.0, 1.0, 2.0, 1.0)};
	EXPECT_NEAR(past, 1.0 / 3.0, 1e-14);
}

// Toroidal ranges, in degrees, on toroidal elements (angles in radians)
TEST_F(WallRegionsTest, ToroidalRange)
{
	const WallRegions::Regions w {read("region\nphi -30 30\n"
		"0 0\n1 0\n1 1\n0 1\nend\n")};
	auto cov = [&](const double lo, const double hi)
	{
		return w.coverage(0.2, 0.5, 0.8, 0.5, lo * deg, hi * deg, true);
	};
	EXPECT_NEAR(cov(-60.0, 60.0), 0.5, 1e-14);
	EXPECT_NEAR(cov(0.0, 90.0), 1.0 / 3.0, 1e-14);
	EXPECT_NEAR(cov(40.0, 90.0), 0.0, 1e-14);

	// The range repeats every turn, and angles needn't be wrapped
	EXPECT_NEAR(cov(300.0, 420.0), 0.5, 1e-14);
	EXPECT_NEAR(cov(-420.0, -300.0), 0.5, 1e-14);
	EXPECT_NEAR(cov(-180.0, 180.0), 1.0 / 6.0, 1e-14);
	EXPECT_NEAR(cov(0.0, 720.0), 1.0 / 6.0, 1e-14);

	// A single angle
	EXPECT_EQ(cov(10.0, 10.0), 1.0);
	EXPECT_EQ(cov(350.0, 350.0), 1.0);
	EXPECT_EQ(cov(40.0, 40.0), 0.0);

	// Half the segment and a third of the extent: a sixth
	EXPECT_NEAR(w.coverage(0.5, 0.5, 1.5, 0.5, 0.0, 90.0 * deg, true),
		1.0 / 6.0, 1e-14);

	// A whole turn or more covers every angle
	const WallRegions::Regions all {read("region\nphi 0 360\n"
		"0 0\n1 0\n1 1\n0 1\nend\n")};
	EXPECT_EQ(all.coverage(0.2, 0.5, 0.8, 0.5, -1.0, 7.0, true), 1.0);
}

// On a Cartesian zone the range is one of Z (m), and doesn't repeat
TEST_F(WallRegionsTest, CartesianRange)
{
	const WallRegions::Regions w {read("region\nphi 0 0.5\n"
		"0 0\n1 0\n1 1\n0 1\nend\n"
		"region\nphi 6 7\n"
		"0 0\n1 0\n1 1\n0 1\nend\n")};
	EXPECT_NEAR(w.coverage(0.2, 0.5, 0.8, 0.5, 0.25, 1.0, false),
		1.0 / 3.0, 1e-14);

	// Neither range covers [0.5, 1]. Nor [6 - 2 pi, -0.01], which 6 to 7
	// would cover if it were an angle repeating every 2 pi. 6 to 7 covers
	// a third of [5, 8].
	EXPECT_NEAR(w.coverage(0.2, 0.5, 0.8, 0.5, 0.5, 1.0, false), 0.0,
		1e-14);
	EXPECT_NEAR(w.coverage(0.2, 0.5, 0.8, 0.5, 6.0 - 2.0 * pi, -0.01,
		false), 0.0, 1e-14);
	EXPECT_NEAR(w.coverage(0.2, 0.5, 0.8, 0.5, 5.0, 8.0, false),
		1.0 / 3.0, 1e-14);
}

// The exact coverage against a brute-force mean over a fine grid of
// points, for random segments through overlapping star-shaped (concave)
// regions, some with toroidal ranges
TEST_F(WallRegionsTest, AgainstSampling)
{
	std::mt19937 rng {12345};
	std::uniform_real_distribution<double> u {0.0, 1.0};
	std::string text {"outside 0.1\n"};
	for (int r {}; r < 4; ++r)
	{
		const double cr {0.3 + 0.4 * u(rng)};
		const double cz {0.3 + 0.4 * u(rng)};
		text += "region\ncoverage " + std::to_string(0.2 * (r + 1)) + "\n";
		if (r % 2 == 1) text += "phi " + std::to_string(-90.0 + 60.0 * r)
			+ " " + std::to_string(-30.0 + 90.0 * r) + "\n";
		const int n {10};
		for (int k {}; k < n; ++k)
		{
			const double a {2.0 * pi * k / n};
			const double rad {(k % 2 == 0 ? 0.35 : 0.12) * (0.8 + 0.4
				* u(rng))};
			text += std::to_string(cr + rad * std::cos(a)) + " "
				+ std::to_string(cz + rad * std::sin(a)) + "\n";
		}
		text += "end\n";
	}
	const WallRegions::Regions w {read(text)};

	constexpr int n_s {1000};
	constexpr int n_p {200};
	for (int trial {}; trial < 20; ++trial)
	{
		const double R0 {u(rng)}, Z0 {u(rng)}, R1 {u(rng)}, Z1 {u(rng)};
		const double lo {-360.0 + 720.0 * u(rng)};
		const double hi {lo + 360.0 * u(rng)};
		double sum {};
		for (int i {}; i < n_s; ++i)
		for (int j {}; j < n_p; ++j)
		{
			const double s {(i + 0.5) / n_s};
			const double p {lo + (hi - lo) * (j + 0.5) / n_p};
			sum += w.coverage_at(R0 + s * (R1 - R0), Z0 + s * (Z1 - Z0),
				p * deg, true);
		}
		EXPECT_NEAR(w.coverage(R0, Z0, R1, Z1, lo * deg, hi * deg, true),
			sum / (n_s * n_p), 5e-3) << "trial " << trial;
	}
}

// The crossing-number test on its own
TEST(WallRegionsPolygon, Inside)
{
	const std::vector<double> R {0, 3, 3, 2, 2, 1, 1, 0};
	const std::vector<double> Z {0, 0, 2, 2, 1, 1, 2, 2};
	EXPECT_TRUE(WallRegions::inside_polygon(R, Z, 0.5, 1.5));
	EXPECT_FALSE(WallRegions::inside_polygon(R, Z, 1.5, 1.5));
	EXPECT_TRUE(WallRegions::inside_polygon(R, Z, 1.5, 0.5));
	EXPECT_FALSE(WallRegions::inside_polygon(R, Z, -0.5, 0.5));
	EXPECT_FALSE(WallRegions::inside_polygon(R, Z, 3.5, 0.5));
}

// Files that are wrong stop the run, saying what's wrong and where
TEST_F(WallRegionsTest, Errors)
{
	const std::string sq {"0 0\n1 0\n1 1\n0 1\n"};
	expect_error("region\n0 0\n1 0\nend\n", "has 2 vertices");
	expect_error("region\n0 0\n1 0\n1 0\n0 1\nend\n", "repeats vertex 2");
	expect_error("region\n0 0\n1 1\n2 2\nend\n", "has no area");
	expect_error("region\n0 0\n2 0\n1 0\n1 1\nend\n", "folds back");
	expect_error("region bowtie\n0 0\n2 2\n2 0\n0 1\nend\n",
		"crosses itself");
	expect_error("region\n0 0\n2 0\n2 2\n1 0\n0 2\nend\n",
		"crosses itself");
	expect_error("region\ncoverage 1.5\n" + sq + "end\n",
		"from 0 to 1");
	expect_error("outside -0.1\nregion\n" + sq + "end\n", "from 0 to 1");
	expect_error("region\ncoverage 1\ncoverage 1\n" + sq + "end\n",
		"coverage twice");
	expect_error("region\nphi 30 -30\n" + sq + "end\n", "above its start");
	expect_error("region\nphi 0 30\nphi 0 30\n" + sq + "end\n",
		"phi range twice");
	expect_error("region\nphi 0\n" + sq + "end\n", "takes 2 values");
	expect_error("region\n" + sq, "has no \"end\"");
	expect_error("region\n" + sq + "region\n" + sq + "end\n",
		"before region");
	expect_error("end\n", "no region to end");
	expect_error("0 0\n", "vertex outside a region");
	expect_error("region\n0 0 0\n1 0\n1 1\nend\n", "two numbers");
	expect_error("region\n0 x\n1 0\n1 1\nend\n", "isn't a number");
	expect_error("region\ncovrage 1\n" + sq + "end\n", "isn't something");
	expect_error("region\n" + sq + "end\noutside 0\noutside 0\n",
		"given twice");
	expect_error("region\noutside 0\n" + sq + "end\n", "not in one");
	expect_error("coverage 0.5\n", "goes in a region");
	expect_error("# nothing\n", "has no regions");
	EXPECT_EXIT(WallRegions::Regions {m_path + ".missing"},
		testing::ExitedWithCode(EXIT_FAILURE), "can't be opened");
}
