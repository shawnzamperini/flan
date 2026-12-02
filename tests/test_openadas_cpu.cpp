#include <array>
#include <cmath>
#include <cstdlib>
#include <string>
#include <gtest/gtest.h>
#include <omp.h>
#include <vector>

#include "background.h"
#include "constants.h"
#include "openadas.h"
#include "pcg32.h"
#include "slots.h"

#include "openadas_test_utils.h"

using namespace OpenADASTest;

namespace
{
	std::vector<pcg32> get_rngs(uint64_t base_seed = 4)
	{
		std::vector<pcg32> rngs;
		int nthreads = omp_get_max_threads();
		rngs.reserve(nthreads);

		for (int tid = 0; tid < nthreads; ++tid)
		{
			uint64_t seed = base_seed + 0;  // Assigned MPI rank = 0
			uint64_t stream = tid;          // unique per thread
			rngs.push_back(pcg32(seed, stream));
		}

		return rngs;
	}

	// Loads the fake SCD and ACD files written to root
	std::pair<OpenADAS::OpenADAS, OpenADAS::OpenADAS> load_fake(
		const fs::path& root)
	{
		return {OpenADAS::OpenADAS(root.string(), fake_year, fake_Z, "scd"),
			OpenADAS::OpenADAS(root.string(), fake_year, fake_Z, "acd")};
	}

	// Expects rate to equal the analytic value to within rounding of the
	// 12 decimal places written to the fake file.
	void expect_rate(double rate, double expected)
	{
		EXPECT_NEAR(rate, expected, 1e-9 * expected);
	}
}


// -------------------------------------------------------------------------
// Rate coefficient lookup
// -------------------------------------------------------------------------

// Every tabulated point for every charge block must come back exactly. This
// checks the file parsing: unit conversions, charge block order, and that
// the table is stored as (charge, Te, ne).
TEST(RateCoeff, MatchesTableAtGridPoints)
{
	const fs::path root {write_fake_adas_dir("grid", scd_rate, acd_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);

	for (int c {}; c < fake_Z; ++c)
	for (double te : fake_te)
	for (double ne : fake_ne)
	{
		SCOPED_TRACE("c = " + std::to_string(c) + ", te = "
			+ std::to_string(te) + ", ne = " + std::to_string(ne));
		expect_rate(oa_ioniz.get_rate_coeff(c, ne, te), scd_rate(c, te, ne));
		expect_rate(oa_recomb.get_rate_coeff(c, ne, te), acd_rate(c, te, ne));
	}
}


// The rates are bilinear in (Te, ne), so bilinear interpolation between grid
// points must also be exact. Points are chosen in different cells of the
// non-square table, including the edge cells.
TEST(RateCoeff, InterpolatesBetweenGridPoints)
{
	const fs::path root {write_fake_adas_dir("interp", scd_rate, acd_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);

	const std::vector<std::pair<double, double>> points {
		{3.0, 4e19}, {300.0, 2e18}, {1.5, 2e17}, {900.0, 8e21},
		{55.0, 7e20}, {10.0, 2e19}};

	for (int c {}; c < fake_Z; ++c)
	for (auto [te, ne] : points)
	{
		SCOPED_TRACE("c = " + std::to_string(c) + ", te = "
			+ std::to_string(te) + ", ne = " + std::to_string(ne));
		expect_rate(oa_ioniz.get_rate_coeff(c, ne, te), scd_rate(c, te, ne));
		expect_rate(oa_recomb.get_rate_coeff(c, ne, te), acd_rate(c, te, ne));
	}
}


// Outside the table, ne and Te are clamped to the nearest edge rather than
// extrapolated.
TEST(RateCoeff, ClampsOutsideTable)
{
	const fs::path root {write_fake_adas_dir("clamp", scd_rate, acd_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);

	const double te_min {fake_te.front()};
	const double te_max {fake_te.back()};
	const double ne_min {fake_ne.front()};
	const double ne_max {fake_ne.back()};

	for (int c {}; c < fake_Z; ++c)
	{
		SCOPED_TRACE("c = " + std::to_string(c));

		// Te below/above the table
		expect_rate(oa_ioniz.get_rate_coeff(c, 4e19, 0.1),
			scd_rate(c, te_min, 4e19));
		expect_rate(oa_ioniz.get_rate_coeff(c, 4e19, 1e5),
			scd_rate(c, te_max, 4e19));

		// ne below/above the table
		expect_rate(oa_ioniz.get_rate_coeff(c, 1e14, 30.0),
			scd_rate(c, 30.0, ne_min));
		expect_rate(oa_ioniz.get_rate_coeff(c, 1e25, 30.0),
			scd_rate(c, 30.0, ne_max));

		// Both outside at once (corners)
		expect_rate(oa_recomb.get_rate_coeff(c, 1e14, 0.1),
			acd_rate(c, te_min, ne_min));
		expect_rate(oa_recomb.get_rate_coeff(c, 1e25, 1e5),
			acd_rate(c, te_max, ne_max));
	}
}


// -------------------------------------------------------------------------
// Charge-state update (deterministic cases)
// -------------------------------------------------------------------------

// With certain ionization and no recombination, every particle that can
// ionize goes up by one. The fully stripped particles can't ionize.
TEST(IonizRecomb, IonizationOnly_IncreasesCharge)
{
	const fs::path root {write_fake_adas_dir("ioniz_only", huge_rate,
		tiny_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);
	Background::Background bkg {make_uniform_bkg(1e19, 10.0)};
	std::vector<pcg32> rngs {get_rngs()};

	constexpr int per_charge {16};
	Slots::Slots slots {make_slots(bkg, per_charge)};

	int ioniz_warnings {};
	int recomb_warnings {};
	OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, 1e-6,
		ioniz_warnings, recomb_warnings, rngs);

	for (int i {}; i < slots.N(); ++i)
	{
		const int q0 {i / per_charge};
		EXPECT_EQ(slots.q()[i], std::min(q0 + 1, fake_Z)) << "q0 = " << q0;
	}

	// Probability > 1 for every particle that can ionize
	EXPECT_EQ(ioniz_warnings, fake_Z * per_charge);
	EXPECT_EQ(recomb_warnings, 0);
}


// With certain recombination and no ionization, every particle that can
// recombine goes down by one. Neutrals can't recombine.
TEST(IonizRecomb, RecombinationOnly_DecreasesCharge)
{
	const fs::path root {write_fake_adas_dir("recomb_only", tiny_rate,
		huge_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);
	Background::Background bkg {make_uniform_bkg(1e19, 10.0)};
	std::vector<pcg32> rngs {get_rngs()};

	constexpr int per_charge {16};
	Slots::Slots slots {make_slots(bkg, per_charge)};

	int ioniz_warnings {};
	int recomb_warnings {};
	OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, 1e-6,
		ioniz_warnings, recomb_warnings, rngs);

	for (int i {}; i < slots.N(); ++i)
	{
		const int q0 {i / per_charge};
		EXPECT_EQ(slots.q()[i], std::max(q0 - 1, 0)) << "q0 = " << q0;
	}

	EXPECT_EQ(ioniz_warnings, 0);
	EXPECT_EQ(recomb_warnings, fake_Z * per_charge);
}


// With both certain, they cancel for partially ionized particles. Neutrals
// can only ionize and fully stripped particles can only recombine.
TEST(IonizRecomb, Cancellation_NoNetChange)
{
	const fs::path root {write_fake_adas_dir("cancel", huge_rate,
		huge_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);
	Background::Background bkg {make_uniform_bkg(1e19, 10.0)};
	std::vector<pcg32> rngs {get_rngs()};

	constexpr int per_charge {16};
	Slots::Slots slots {make_slots(bkg, per_charge)};

	int ioniz_warnings {};
	int recomb_warnings {};
	OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, 1e-6,
		ioniz_warnings, recomb_warnings, rngs);

	for (int i {}; i < slots.N(); ++i)
	{
		const int q0 {i / per_charge};
		int expected {q0};
		if (q0 == 0) expected = 1;
		else if (q0 == fake_Z) expected = fake_Z - 1;
		EXPECT_EQ(slots.q()[i], expected) << "q0 = " << q0;
	}

	EXPECT_EQ(ioniz_warnings, fake_Z * per_charge);
	EXPECT_EQ(recomb_warnings, fake_Z * per_charge);
}


// Dead particles are skipped entirely, even with certain ionization and
// recombination.
TEST(IonizRecomb, DeadParticles_Unchanged)
{
	const fs::path root {write_fake_adas_dir("dead", huge_rate, huge_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);
	Background::Background bkg {make_uniform_bkg(1e19, 10.0)};
	std::vector<pcg32> rngs {get_rngs()};

	constexpr int per_charge {16};
	Slots::Slots slots {make_slots(bkg, per_charge)};
	for (int i {}; i < slots.N(); ++i) slots.set_state(i, 1);

	int ioniz_warnings {};
	int recomb_warnings {};
	OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, 1e-6,
		ioniz_warnings, recomb_warnings, rngs);

	for (int i {}; i < slots.N(); ++i)
		EXPECT_EQ(slots.q()[i], i / per_charge);

	EXPECT_EQ(ioniz_warnings, 0);
	EXPECT_EQ(recomb_warnings, 0);
}


// -------------------------------------------------------------------------
// Charge-state update (statistical)
// -------------------------------------------------------------------------

// Many particles in each charge state take one step at a given (ne, Te).
// The fraction that ionize and recombine must match the analytic rates.
// This checks that the right charge block is used for each process
// (q for ionization, q-1 for recombination) and that the lookup uses the
// local ne and Te. The two plasma conditions are off-grid points where
// ionization dominates and where recombination is significant.
TEST(IonizRecomb, FractionsMatchRates)
{
	const fs::path root {write_fake_adas_dir("fractions", scd_rate,
		acd_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);

	// ne (m^-3), Te (eV), dt (s)
	const std::vector<std::array<double, 3>> cases {
		{4e19, 30.0, 1e-8}, {5e20, 3.0, 5e-10}};

	constexpr int per_charge {100000};
	uint64_t seed {11};
	for (auto [ne, te, dt] : cases)
	{
		Background::Background bkg {make_uniform_bkg(ne, te)};
		std::vector<pcg32> rngs {get_rngs(seed++)};
		Slots::Slots slots {make_slots(bkg, per_charge)};

		int ioniz_warnings {};
		int recomb_warnings {};
		OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, dt,
			ioniz_warnings, recomb_warnings, rngs);

		expect_fractions_match(slots, per_charge, ne, te, dt);
		EXPECT_EQ(ioniz_warnings, 0);
		EXPECT_EQ(recomb_warnings, 0);
	}
}


// -------------------------------------------------------------------------
// Prompt window and the charge limit
// -------------------------------------------------------------------------

// A neutral that ionizes for the first time gets prompt_by = its particle
// time plus one singly charged gyroperiod, 2 pi m / (e B), at the field
// where it ionized (1 T on the default slab). Ions don't, and a later
// ionization doesn't move it.
TEST(IonizRecomb, PromptBy)
{
	const fs::path root {write_fake_adas_dir("prompt_by", huge_rate,
		tiny_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);
	Background::Background bkg {make_uniform_bkg(1e19, 10.0)};
	std::vector<pcg32> rngs {get_rngs()};

	constexpr int per_charge {8};
	Slots::Slots slots {make_slots(bkg, per_charge)};
	const double mass {7.0 * Constants::amu_to_kg};
	slots.set_mass(mass);
	for (int i {}; i < slots.N(); ++i) slots.set_pt(i, 2e-6);

	int ioniz_warnings {};
	int recomb_warnings {};
	OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, 1e-6,
		ioniz_warnings, recomb_warnings, rngs);

	const double period {2.0 * Constants::pi * mass
		/ (-Constants::charge_e * 1.0)};
	for (int i {}; i < slots.N(); ++i)
	{
		if (i / per_charge == 0)
			EXPECT_NEAR(slots.prompt_by()[i], 2e-6 + period, 1e-12 * period);
		else
			EXPECT_EQ(slots.prompt_by()[i], -1.0);
	}

	// Ionizing again (1 -> 2) leaves it where it was
	for (int i {}; i < slots.N(); ++i) slots.set_pt(i, 5e-6);
	OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, 1e-6,
		ioniz_warnings, recomb_warnings, rngs);
	for (int i {}; i < per_charge; ++i)
	{
		EXPECT_EQ(slots.q()[i], 2);
		EXPECT_NEAR(slots.prompt_by()[i], 2e-6 + period, 1e-12 * period);
	}
}

// With max_charge, particles don't ionize past it. Those already above it
// stay where they are (there's no recombination here).
TEST(IonizRecomb, MaxCharge)
{
	const fs::path root {write_fake_adas_dir("max_charge", huge_rate,
		tiny_rate)};
	auto [oa_ioniz, oa_recomb] = load_fake(root);
	Background::Background bkg {make_uniform_bkg(1e19, 10.0)};
	std::vector<pcg32> rngs {get_rngs()};

	constexpr int per_charge {8};
	Slots::Slots slots {make_slots(bkg, per_charge)};
	slots.set_mass(7.0 * Constants::amu_to_kg);

	int ioniz_warnings {};
	int recomb_warnings {};
	for (int step {}; step < 3; ++step)
	{
		OpenADAS::ioniz_recomb(slots, bkg, oa_ioniz, oa_recomb, 1e-6,
			ioniz_warnings, recomb_warnings, rngs, 1);
	}
	for (int i {}; i < slots.N(); ++i)
	{
		const int q0 {i / per_charge};
		EXPECT_EQ(slots.q()[i], std::max(q0, 1)) << "q0 = " << q0;
	}

	// Below 0 there's no limit
	Slots::Slots free {make_slots(bkg, per_charge)};
	free.set_mass(7.0 * Constants::amu_to_kg);
	OpenADAS::ioniz_recomb(free, bkg, oa_ioniz, oa_recomb, 1e-6,
		ioniz_warnings, recomb_warnings, rngs, -1);
	for (int i {}; i < free.N(); ++i)
		EXPECT_EQ(free.q()[i], std::min(i / per_charge + 1, fake_Z));
}


// -------------------------------------------------------------------------
// Loading errors
// -------------------------------------------------------------------------

// A year with no file for the element stops the run instead of reading an
// empty stream as rates. With several impurities each given its own year,
// a wrong year is an easy mistake.
TEST(LoadDeathTest, MissingFileIsFatal)
{
	GTEST_FLAG_SET(death_test_style, "threadsafe");
	const fs::path root {write_fake_adas_dir("missing", scd_rate,
		acd_rate)};
	EXPECT_DEATH(OpenADAS::OpenADAS(root.string(), fake_year + 1, fake_Z,
		"scd"), "Can't open the OpenADAS file");
}

// The file name only carries the element symbol, so a file whose header
// is for another element (here Li data saved under Be's name) is caught.
TEST(LoadDeathTest, WrongElementIsFatal)
{
	GTEST_FLAG_SET(death_test_style, "threadsafe");
	const fs::path root {write_fake_adas_dir("wrong_element", scd_rate,
		acd_rate)};
	const std::string year {std::to_string(fake_year)};
	fs::copy_file(root / ("scd" + year) / ("scd" + year + "_li.dat"),
		root / ("scd" + year) / ("scd" + year + "_be.dat"));
	EXPECT_DEATH(OpenADAS::OpenADAS(root.string(), fake_year, 4, "scd"),
		"is for Z = 3, but Z = 4");
}

// An element with no OpenADAS data at all, or a bad rate type
TEST(LoadDeathTest, BadElementOrRateTypeIsFatal)
{
	GTEST_FLAG_SET(death_test_style, "threadsafe");
	EXPECT_DEATH(OpenADAS::OpenADAS("/nowhere", 50, 11, "scd"),
		"no OpenADAS data for atomic number 11");
	EXPECT_DEATH(OpenADAS::OpenADAS("/nowhere", 50, 6, "plt"),
		"only \"scd\" and \"acd\" are allowed");
}


// -------------------------------------------------------------------------
// Coronal equilibrium
// -------------------------------------------------------------------------

// The fractions chain f_(Z+1) / f_Z = S_Z / alpha_(Z+1) over the ions,
// with f_0 = 0 and a sum of 1. The fake rates are exact at the grid
// points, so the ratios are too.
TEST(CoronalFractions, MatchesRatios)
{
	const fs::path root {write_fake_adas_dir("coronal", scd_rate,
		acd_rate)};
	auto [scd, acd] = load_fake(root);
	EXPECT_EQ(scd.atomic_number(), fake_Z);
	for (const double te : fake_te)
	for (const double ne : {1e18, 1e20})
	{
		const auto f {OpenADAS::coronal_fractions(scd, acd, ne, te)};
		ASSERT_EQ(f.size(), static_cast<std::size_t>(fake_Z + 1));
		EXPECT_EQ(f[0], 0.0);
		EXPECT_NEAR(f[1] + f[2] + f[3], 1.0, 1e-14);
		// Ionization block z is z -> z+1, recombination block z is
		// z+1 -> z
		EXPECT_NEAR(f[2] / f[1], scd_rate(1, te, ne) / acd_rate(1, te, ne),
			1e-9 * f[2] / f[1]) << "Te = " << te << ", ne = " << ne;
		EXPECT_NEAR(f[3] / f[2], scd_rate(2, te, ne) / acd_rate(2, te, ne),
			1e-9 * f[3] / f[2]) << "Te = " << te << ", ne = " << ne;
	}
}

namespace
{
	// Ionizing Li2+ is at the OpenADAS floor (1e-80 m^3/s)
	double scd_floored(int c, double te, double ne)
	{
		return c == 2 ? 1e-80 : scd_rate(c, te, ne);
	}

	// Recombination into Li2+ is at the floor too
	double acd_floored(int c, double te, double ne)
	{
		return c == 2 ? 1e-80 : acd_rate(c, te, ne);
	}
}

// Floored ionization ends the chain: with both rates of a pair at the
// floor their ratio would be 1, which would put ions in a state nothing
// ionizes into
TEST(CoronalFractions, FloorEndsChain)
{
	const fs::path root {write_fake_adas_dir("coronal_floor", scd_floored,
		acd_floored)};
	auto [scd, acd] = load_fake(root);
	const auto f {OpenADAS::coronal_fractions(scd, acd, 1e19, 10.0)};
	EXPECT_EQ(f[3], 0.0);
	EXPECT_NEAR(f[1] + f[2], 1.0, 1e-14);
	EXPECT_NEAR(f[2] / f[1], scd_rate(1, 10.0, 1e19)
		/ acd_rate(1, 10.0, 1e19), 1e-9 * f[2] / f[1]);
}

// Floored recombination with real ionization is a large ratio, and ratios
// over hundreds of decades don't overflow: everything ends in the top
// state
TEST(CoronalFractions, ExtremeRatios)
{
	const fs::path root {write_fake_adas_dir("coronal_extreme", huge_rate,
		[](int, double, double) {return 1e-80;})};
	auto [scd, acd] = load_fake(root);
	const auto f {OpenADAS::coronal_fractions(scd, acd, 1e19, 10.0)};
	for (const double v : f) EXPECT_TRUE(std::isfinite(v));
	EXPECT_DOUBLE_EQ(f[3], 1.0);
	// Two steps of S / alpha = 1e-4 / 1e-80 below the top
	EXPECT_NEAR(f[1], 1e-152, 1e-160);
	EXPECT_GT(f[1], 0.0);
}

// -------------------------------------------------------------------------
// Real files for light impurities
// -------------------------------------------------------------------------

// Light impurities sputter the wall too (sputtering by C, O, ... ions),
// with their charge states from their own ADAS rates. This reads the real
// year-89 C and O files from OPENADAS_ROOT (skipped if it isn't set) and
// checks every charge block gives finite, positive rates, and that
// ionization out of each charge state rises with Te over 1 to 100 eV
// (or sits at the ADAS floor),
// which a block read out of order or a mixed-up (ne, Te) grid would break.
TEST(RealFiles, LightImpuritiesYear89)
{
	const char* root {std::getenv("OPENADAS_ROOT")};
	if (root == nullptr) GTEST_SKIP() << "OPENADAS_ROOT isn't set";
	constexpr double floor {1.01e-80};

	for (const int z : {6, 8})
	{
		const OpenADAS::OpenADAS scd(root, 89, z, "scd");
		const OpenADAS::OpenADAS acd(root, 89, z, "acd");
		for (int c {}; c < z; ++c)
		{
			double last {};
			for (const double te : {1.0, 3.0, 10.0, 30.0, 100.0})
			{
				const double s {scd.get_rate_coeff(c, 1e19, te)};
				const double a {acd.get_rate_coeff(c, 1e19, te)};
				EXPECT_TRUE(std::isfinite(s) && s > 0.0)
					<< "Z = " << z << ", scd block " << c << ", Te = " << te;
				EXPECT_TRUE(std::isfinite(a) && a > 0.0)
					<< "Z = " << z << ", acd block " << c << ", Te = " << te;
				// ADAS floors negligible rates at 1e-74 cm^3/s (1e-80
				// m^3/s), e.g. stripping C4+ at a few eV, so equal values
				// are allowed at the floor
				if (last > floor) EXPECT_GT(s, last)
					<< "Z = " << z << ", scd block " << c << ", Te = " << te;
				else EXPECT_GE(s, last)
					<< "Z = " << z << ", scd block " << c << ", Te = " << te;
				last = s;
			}
		}
	}
}

// Coronal C and O from the real files: the distribution sums to 1 and
// moves up in charge as Te rises, from mostly singly charged at 1 eV to
// fully stripped at 1 keV
TEST(RealFiles, CoronalLightImpurities)
{
	const char* root {std::getenv("OPENADAS_ROOT")};
	if (root == nullptr) GTEST_SKIP() << "OPENADAS_ROOT isn't set";

	for (const int z : {6, 8})
	{
		const OpenADAS::OpenADAS scd(root, 89, z, "scd");
		const OpenADAS::OpenADAS acd(root, 89, z, "acd");
		double last_mean {};
		for (const double te : {1.0, 3.0, 10.0, 30.0, 100.0, 1000.0})
		{
			const auto f {OpenADAS::coronal_fractions(scd, acd, 1e19, te)};
			ASSERT_EQ(f.size(), static_cast<std::size_t>(z + 1));
			double total {};
			double mean {};
			for (int c {}; c <= z; ++c)
			{
				total += f[c];
				mean += c * f[c];
			}
			EXPECT_NEAR(total, 1.0, 1e-12);
			EXPECT_GE(mean, last_mean) << "Z = " << z << ", Te = " << te;
			last_mean = mean;
			if (te == 1.0) EXPECT_GT(f[1], 0.5) << "Z = " << z;
			if (te == 1000.0) EXPECT_GT(f[z], 0.9) << "Z = " << z;
		}

		// Ionization and recombination of different elements
		if (z == 8)
		{
			GTEST_FLAG_SET(death_test_style, "threadsafe");
			const OpenADAS::OpenADAS c_scd(root, 89, 6, "scd");
			EXPECT_EXIT(OpenADAS::coronal_fractions(c_scd, acd, 1e19, 10.0),
				testing::ExitedWithCode(EXIT_FAILURE), "one element");
		}
	}
}
