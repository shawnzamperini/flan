/*
* Tests for sputtering:
*
* - Reading and interpolating sputtering yield tables
*   (Sputtering::YieldTable), on small tables written by the test itself
*   and on the table in data/sputtering/.
* - Finding the wall surfaces (Sputtering::Surface), on a small background
*   built by hand with a wall at 45 degrees to the grid, where every answer
*   is known exactly, and on the SOLEDGE3X test mesh of s3x_test_files.h,
*   whose wall is a circle.
* - The sputtered source on those surfaces (Sputtering::Source): the sheath
*   energy, the effective yield and the ion flux, on the 45 degree wall
*   with a uniform plasma, where they're known exactly.
* - Starting sputtered atoms from the source: the Thompson energies, the
*   cosine directions, the energy of the sputtering ion, and where, when
*   and how fast sample_birth starts them.
*/

#include <cmath>
#include <numeric>
#include <array>
#include <omp.h>
#include <cstdlib>
#include <sstream>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <unistd.h>
#include <vector>
#include <map>
#include <algorithm>

#include "background.h"
#include "boundary.h"
#include "constants.h"
#include "flan_types.h"
#include "hdf5.h"
#include "hdf5_utils.h"
#include "load_options.h"
#include "openadas.h"
#include "openadas_test_utils.h"
#include "options.h"
#include "output.h"
#include "pcg32.h"
#include "read_bkg.h"
#include "read_s3xe.h"
#include "s3x_test_files.h"
#include "sheath.h"
#include "slots.h"
#include "rotated_interp_hd.h"
#include "sputtering.h"
#include "zones_hd.h"
#include "zwall_cases.h"
#include "vectors.h"
#include "wall_regions.h"
#include "zones.h"


namespace
{
	// Writes a dataset of doubles with the given shape (empty for a
	// scalar), creating groups along the way
	void write_doubles(hid_t file, const std::string& name,
		const std::vector<hsize_t>& shape, const std::vector<double>& data)
	{
		const hid_t lcpl {H5Pcreate(H5P_LINK_CREATE)};
		H5Pset_create_intermediate_group(lcpl, 1);
		const hid_t space {shape.empty() ? H5Screate(H5S_SCALAR)
			: H5Screate_simple(static_cast<int>(shape.size()), shape.data(),
			nullptr)};
		const hid_t dset {H5Dcreate2(file, name.c_str(), H5T_NATIVE_DOUBLE,
			space, lcpl, H5P_DEFAULT, H5P_DEFAULT)};
		H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
			data.data());
		H5Dclose(dset);
		H5Sclose(space);
		H5Pclose(lcpl);
	}

	// Writes a dataset of floats or ints with the given shape
	template <typename T>
	void write_values(hid_t file, const std::string& name,
		const std::vector<hsize_t>& shape, const std::vector<T>& data)
	{
		const hid_t type {std::is_same_v<T, float> ? H5T_NATIVE_FLOAT
			: H5T_NATIVE_INT};
		const hid_t space {H5Screate_simple(static_cast<int>(shape.size()),
			shape.data(), nullptr)};
		const hid_t dset {H5Dcreate2(file, name.c_str(), type, space,
			H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)};
		H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data());
		H5Dclose(dset);
		H5Sclose(space);
	}

	// The test table's yield above its lowest energy. Linear in log10(E)
	// and angle, so bilinear interpolation gives it exactly.
	double linear_yield(double energy, double angle)
	{
		return 0.01 + 0.02 * std::log10(energy) + 0.001 * angle;
	}

	// The test table's R_N above its lowest energy, linear the same way
	double linear_reflection(double energy, double angle)
	{
		return 0.05 * std::log10(energy) + 0.002 * angle;
	}

	// Reflected atom k of point p (energy index * 4 + angle index) of the
	// test table: E_r / E and the azimuth tell which point it's from, the
	// cosine which atom. Sums of powers of 2, exact as floats, so they
	// compare equal however the compiler rounds.
	std::array<float, 3> test_atom(int p, int k)
	{
		return {static_cast<float>(p + 1) / 64.0f + static_cast<float>(k)
			/ 1024.0f, static_cast<float>(k + 1) / 8.0f,
			static_cast<float>(p) - 90.0f};
	}

	// What goes in a test table. The defaults are a good table: 4 energies
	// and 4 angles, with the lowest energy below threshold (Y = 0) and
	// linear_yield above it.
	struct Table
	{
		std::vector<double> energy {10.0, 100.0, 1000.0, 10000.0};
		std::vector<double> angle {0.0, 30.0, 60.0, 89.0};
		std::vector<double> yield {};
		std::vector<hsize_t> yield_shape {};	// Default (nE, nA)
		bool target_Es {true};					// Write /target/Es
		double projectile_Z {1.0};
		double projectile_mass_amu {2.014};

		// Reflection, written if reflection is set: R_N is 0 at the lowest
		// energy and linear_reflection above it, and point p stores
		// 1 + p % n_r atoms, test_atom(p, k)
		bool reflection {false};
		int n_r {4};
		std::vector<double> refl {};
		std::vector<int> num {};
		std::vector<float> atoms {};
		std::vector<hsize_t> refl_shape {};		// Default (nE, nA)
		std::vector<hsize_t> atoms_shape {};	// Default (nE, nA, n_r, 3)
		bool write_atoms {true};				// Write /reflected

		Table()
		{
			for (const double e : energy)
			{
				for (const double a : angle)
				{
					yield.push_back(e == 10.0 ? 0.0 : linear_yield(e, a));
				}
			}

			atoms.assign(energy.size() * angle.size() * n_r * 3, 0.0f);
			for (std::size_t i {}; i < energy.size(); ++i)
			{
				for (std::size_t j {}; j < angle.size(); ++j)
				{
					const int p {static_cast<int>(i * angle.size() + j)};
					const bool zero {energy[i] == 10.0};
					refl.push_back(zero ? 0.0 : linear_reflection(energy[i],
						angle[j]));
					num.push_back(zero ? 0 : 1 + p % n_r);
					for (int k {}; k < num.back(); ++k)
					{
						const auto a {test_atom(p, k)};
						for (int c {}; c < 3; ++c)
							atoms[(p * n_r + k) * 3 + c] = a[c];
					}
				}
			}
		}
	};

	// Test tables are written here and removed when the test ends
	class SputteringTable : public testing::Test
	{
	protected:
		std::string m_path {(std::filesystem::temp_directory_path()
			/ ("flan_test_sputtering_" + std::to_string(getpid())
			+ ".h5")).string()};

		// A second table, for self-sputtering
		std::string m_self_path {(std::filesystem::temp_directory_path()
			/ ("flan_test_self_sputtering_" + std::to_string(getpid())
			+ ".h5")).string()};

		void write(const Table& t) {write(t, m_path);}

		void write(const Table& t, const std::string& path)
		{
			const hid_t file {H5Fcreate(path.c_str(), H5F_ACC_TRUNC,
				H5P_DEFAULT, H5P_DEFAULT)};
			write_doubles(file, "/energy", {t.energy.size()}, t.energy);
			write_doubles(file, "/angle", {t.angle.size()}, t.angle);
			write_doubles(file, "/yield", t.yield_shape.empty()
				? std::vector<hsize_t> {t.energy.size(), t.angle.size()}
				: t.yield_shape, t.yield);
			write_doubles(file, "/projectile/Z", {}, {t.projectile_Z});
			write_doubles(file, "/projectile/mass_amu", {},
				{t.projectile_mass_amu});
			write_doubles(file, "/target/Z", {}, {74.0});
			write_doubles(file, "/target/mass_amu", {}, {183.84});
			if (t.target_Es) write_doubles(file, "/target/Es", {}, {8.79});
			if (t.reflection)
			{
				const std::vector<hsize_t> shape {t.energy.size(),
					t.angle.size()};
				write_doubles(file, "/reflection", t.refl_shape.empty()
					? shape : t.refl_shape, t.refl);
				write_values(file, "/num_reflected", shape, t.num);
				if (t.write_atoms)
				{
					write_values(file, "/reflected", t.atoms_shape.empty()
						? std::vector<hsize_t> {t.energy.size(),
						t.angle.size(), static_cast<hsize_t>(t.n_r), 3}
						: t.atoms_shape, t.atoms);
				}
			}
			H5Fclose(file);
		}

		void TearDown() override
		{
			std::filesystem::remove(m_path);
			std::filesystem::remove(m_self_path);
		}
	};
}

// The table's values come back exactly at the grid points, and the
// species and energy range are read
TEST_F(SputteringTable, Read)
{
	write(Table {});
	const Sputtering::YieldTable table(m_path);

	EXPECT_EQ(table.path(), m_path);
	EXPECT_DOUBLE_EQ(table.energy_min(), 10.0);
	EXPECT_DOUBLE_EQ(table.energy_max(), 10000.0);
	EXPECT_DOUBLE_EQ(table.projectile_Z(), 1.0);
	EXPECT_DOUBLE_EQ(table.projectile_mass_amu(), 2.014);
	EXPECT_DOUBLE_EQ(table.target_Z(), 74.0);
	EXPECT_DOUBLE_EQ(table.target_mass_amu(), 183.84);
	EXPECT_DOUBLE_EQ(table.target_Es(), 8.79);

	const Table t {};
	for (std::size_t i {}; i < t.energy.size(); ++i)
	{
		for (std::size_t j {}; j < t.angle.size(); ++j)
		{
			EXPECT_NEAR(table.get_yield(t.energy[i], t.angle[j]),
				t.yield[i * t.angle.size() + j], 1e-15);
		}
	}
}

// Between grid points the yield is linear in log10(E) and angle
TEST_F(SputteringTable, Interpolates)
{
	write(Table {});
	const Sputtering::YieldTable table(m_path);

	for (const double e : {150.0, 316.2, 999.0, 2500.0, 7777.0})
	{
		for (const double a : {0.0, 12.5, 45.0, 61.0, 88.0})
		{
			EXPECT_NEAR(table.get_yield(e, a), linear_yield(e, a), 1e-14)
				<< "E = " << e << ", angle = " << a;
		}
	}

	// Between the zero row and the next one, the yield goes linearly in
	// log10(E) from 0, e.g., half way at the geometric mean
	const double e_mid {std::sqrt(10.0 * 100.0)};
	EXPECT_NEAR(table.get_yield(e_mid, 30.0),
		0.5 * linear_yield(100.0, 30.0), 1e-14);
}

// Below the table the yield is 0, above it the highest energy is used,
// and angles are clamped to the table's
TEST_F(SputteringTable, OutsideTable)
{
	write(Table {});
	const Sputtering::YieldTable table(m_path);

	EXPECT_EQ(table.get_yield(9.99, 30.0), 0.0);
	EXPECT_EQ(table.get_yield(0.0, 30.0), 0.0);
	EXPECT_EQ(table.get_yield(-5.0, 30.0), 0.0);
	EXPECT_EQ(table.get_yield(NAN, 30.0), 0.0);

	EXPECT_NEAR(table.get_yield(1e6, 30.0), linear_yield(10000.0, 30.0),
		1e-14);
	EXPECT_NEAR(table.get_yield(1000.0, 90.0), linear_yield(1000.0, 89.0),
		1e-14);
	EXPECT_NEAR(table.get_yield(1000.0, -10.0), linear_yield(1000.0, 0.0),
		1e-14);
}

// Bad tables stop the run with a message saying what's wrong
TEST_F(SputteringTable, BadTables)
{
	EXPECT_EXIT(Sputtering::YieldTable("/no/such/table.h5"),
		testing::ExitedWithCode(EXIT_FAILURE), "table.h5");

	Table missing {};
	missing.target_Es = false;
	write(missing);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "/target/Es");

	Table shape {};
	shape.yield_shape = {4, 2, 2};
	write(shape);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "wrong shape");

	Table one {};
	one.energy = {100.0};
	one.yield = {0.1, 0.1, 0.1, 0.1};
	write(one);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "At least 2");

	Table order {};
	order.energy = {10.0, 1000.0, 100.0, 10000.0};
	write(order);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "not strictly increasing");

	Table zero {};
	zero.energy[0] = 0.0;
	write(zero);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "energies <= 0");

	Table angle {};
	angle.angle.back() = 95.0;
	write(angle);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "outside 0 to 90");

	Table negative {};
	negative.yield[5] = -0.1;
	write(negative);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "negative or non-finite");
}

// A table without reflection has none; one with it gives R_N back at its
// grid points, linear in log10(E) and angle between them, 0 below the
// table, and the highest energy's above it
TEST_F(SputteringTable, Reflection)
{
	write(Table {});
	{
		const Sputtering::YieldTable table(m_path);
		EXPECT_FALSE(table.has_reflection());
		EXPECT_EQ(table.n_reflected(), 0);
		EXPECT_EQ(table.get_reflection(1000.0, 30.0), 0.0);
		EXPECT_FALSE(table.sample_reflected(1000.0, 30.0, 0.5, 0.5).ok);
	}

	Table t {};
	t.reflection = true;
	write(t);
	const Sputtering::YieldTable table(m_path);
	EXPECT_TRUE(table.has_reflection());
	EXPECT_EQ(table.n_reflected(), 4);

	for (std::size_t i {}; i < t.energy.size(); ++i)
	{
		for (std::size_t j {}; j < t.angle.size(); ++j)
		{
			EXPECT_NEAR(table.get_reflection(t.energy[i], t.angle[j]),
				t.refl[i * t.angle.size() + j], 1e-15);
		}
	}
	for (const double e : {150.0, 316.2, 2500.0})
	{
		for (const double a : {0.0, 12.5, 61.0, 88.0})
		{
			EXPECT_NEAR(table.get_reflection(e, a), linear_reflection(e, a),
				1e-14) << "E = " << e << ", angle = " << a;
		}
	}
	EXPECT_EQ(table.get_reflection(9.99, 30.0), 0.0);
	EXPECT_EQ(table.get_reflection(NAN, 30.0), 0.0);
	EXPECT_NEAR(table.get_reflection(1e6, 30.0),
		linear_reflection(10000.0, 30.0), 1e-14);
	EXPECT_NEAR(table.get_reflection(1000.0, 90.0),
		linear_reflection(1000.0, 89.0), 1e-14);

	// The yields are read as before
	EXPECT_NEAR(table.get_yield(316.2, 45.0), linear_yield(316.2, 45.0),
		1e-14);
}

// At a grid point every atom it stores comes back, each for its share of
// u_atom, and points with R_N = 0 give none
TEST_F(SputteringTable, ReflectionStoredAtoms)
{
	Table t {};
	t.reflection = true;
	write(t);
	const Sputtering::YieldTable table(m_path);

	for (std::size_t i {}; i < t.energy.size(); ++i)
	{
		for (std::size_t j {}; j < t.angle.size(); ++j)
		{
			const int p {static_cast<int>(i * t.angle.size() + j)};
			const int n {t.num[p]};
			if (n == 0)
			{
				EXPECT_FALSE(table.sample_reflected(t.energy[i], t.angle[j],
					0.3, 0.3).ok);
				continue;
			}
			for (int k {}; k < n; ++k)
			{
				for (const double f : {0.001, 0.5, 0.999})
				{
					const Sputtering::ReflectedAtom a {
						table.sample_reflected(t.energy[i], t.angle[j], 0.7,
						(k + f) / n)};
					const auto want {test_atom(p, k)};
					ASSERT_TRUE(a.ok);
					EXPECT_EQ(a.energy_share, static_cast<double>(want[0]))
						<< "point " << p << ", atom " << k;
					EXPECT_EQ(a.cos_polar, static_cast<double>(want[1]));
					EXPECT_EQ(a.azimuth, static_cast<double>(want[2]));
				}
			}
		}
	}
}

// Between grid points, each of the four is picked with probability
// proportional to its bilinear weight times its R_N, so one with R_N = 0
// never is
TEST_F(SputteringTable, ReflectionPointWeights)
{
	Table t {};
	t.reflection = true;
	write(t);
	const Sputtering::YieldTable table(m_path);
	const std::size_t na {t.angle.size()};

	// (energy, angle) in three cells: one with the zero row as its lower
	// energies, and two above threshold, one off the cell's middle
	for (const auto& [e, a] : std::vector<std::pair<double, double>> {
		{std::sqrt(10.0 * 100.0), 15.0}, {std::sqrt(100.0 * 1000.0), 45.0},
		{200.0, 40.0}})
	{
		const double le {std::log10(e)};
		std::size_t i {};
		while (std::log10(t.energy[i + 1]) < le) ++i;
		std::size_t j {};
		while (t.angle[j + 1] < a) ++j;
		const double fe {(le - std::log10(t.energy[i]))
			/ (std::log10(t.energy[i + 1]) - std::log10(t.energy[i]))};
		const double fa {(a - t.angle[j]) / (t.angle[j + 1] - t.angle[j])};

		// Expected share of each corner, by its point index
		std::map<int, double> want {};
		double total {};
		for (int c {}; c < 4; ++c)
		{
			const std::size_t di {static_cast<std::size_t>(c >> 1)};
			const std::size_t dj {static_cast<std::size_t>(c & 1)};
			const int p {static_cast<int>((i + di) * na + j + dj)};
			want[p] = (di ? fe : 1.0 - fe) * (dj ? fa : 1.0 - fa)
				* t.refl[p];
			total += want[p];
		}

		// u_point on an even grid, so the shares are exact to 1 / m
		constexpr int m {100000};
		std::map<int, int> count {};
		for (int u {}; u < m; ++u)
		{
			const Sputtering::ReflectedAtom r {table.sample_reflected(e, a,
				(u + 0.5) / m, 0.0)};
			ASSERT_TRUE(r.ok);
			// The azimuth is the point index - 90
			++count[static_cast<int>(std::lround(r.azimuth + 90.0))];
		}
		// Only the corners with weight were picked
		for (const auto& [p, n] : count)
		{
			ASSERT_TRUE(want.contains(p)) << "point " << p;
			EXPECT_GT(want.at(p), 0.0) << "point " << p;
		}
		for (const auto& [p, w] : want)
		{
			const int n {count.contains(p) ? count.at(p) : 0};
			EXPECT_NEAR(static_cast<double>(n) / m, w / total, 2.0 / m)
				<< "E = " << e << ", angle = " << a << ", point " << p;
		}
	}
}

// Bad reflection in a table stops the run with a message saying what's
// wrong
TEST_F(SputteringTable, ReflectionBadTables)
{
	Table missing {};
	missing.reflection = true;
	missing.write_atoms = false;
	write(missing);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "not /reflected");

	Table shape {};
	shape.reflection = true;
	shape.refl_shape = {2, 8};
	write(shape);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "wrong shape");

	Table atoms_shape {};
	atoms_shape.reflection = true;
	atoms_shape.atoms_shape = {4, 4, 6, 2};
	write(atoms_shape);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "/reflected with the wrong");

	Table negative {};
	negative.reflection = true;
	negative.refl[6] = -0.1;
	write(negative);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "negative or non-finite "
		"reflection");

	Table too_many {};
	too_many.reflection = true;
	too_many.num[6] = 5;
	write(too_many);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "outside 0 to 4");

	Table no_atoms {};
	no_atoms.reflection = true;
	no_atoms.num[6] = 0;
	write(no_atoms);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "R_N > 0 but no reflected");

	Table no_r {};
	no_r.reflection = true;
	no_r.refl[6] = 0.0;
	write(no_r);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "reflected atoms but R_N = 0");

	Table bad_atom {};
	bad_atom.reflection = true;
	bad_atom.atoms[(6 * bad_atom.n_r) * 3 + 1] = 1.2f;
	write(bad_atom);
	EXPECT_EXIT(Sputtering::YieldTable {m_path},
		testing::ExitedWithCode(EXIT_FAILURE), "isn't one");
}

// The D on W table in the repository reads, and gives its own values back
// at its grid points
TEST(SputteringData, DOnW)
{
	const std::string path {std::string {FLAN_SOURCE_DIR}
		+ "/data/sputtering/D_on_W.h5"};
	if (!std::filesystem::exists(path))
	{
		GTEST_SKIP() << path << " doesn't exist yet.";
	}

	const Sputtering::YieldTable table(path);
	EXPECT_DOUBLE_EQ(table.projectile_Z(), 1.0);
	EXPECT_DOUBLE_EQ(table.target_Z(), 74.0);

	const Hdf5::File file(path);
	const auto energy {Hdf5::read_dataset<double>(file, "/energy").data};
	const auto angle {Hdf5::read_dataset<double>(file, "/angle").data};
	const auto yield {Hdf5::read_dataset<double>(file, "/yield").data};
	for (std::size_t i {}; i < energy.size(); ++i)
	{
		for (std::size_t j {}; j < angle.size(); ++j)
		{
			EXPECT_NEAR(table.get_yield(energy[i], angle[j]),
				yield[i * angle.size() + j],
				1e-12 * yield[i * angle.size() + j])
				<< "E = " << energy[i] << ", angle = " << angle[j];
		}
	}
}

// The W on W table in the repository has the reflection of W, which gives
// its own R_N back at its grid points, and reflected atoms like those
// found in making it: R_N about 0.51 at 300 eV
// and 70 degrees, with a median energy share of about 0.36, and almost
// nothing reflected below 30 eV
TEST(SputteringData, WOnWReflection)
{
	const std::string path {std::string {FLAN_SOURCE_DIR}
		+ "/data/sputtering/W_on_W.h5"};
	if (!std::filesystem::exists(path))
	{
		GTEST_SKIP() << path << " doesn't exist yet.";
	}

	const Sputtering::YieldTable table(path);
	ASSERT_TRUE(table.has_reflection());
	EXPECT_EQ(table.n_reflected(), 256);

	const Hdf5::File file(path);
	const auto energy {Hdf5::read_dataset<double>(file, "/energy").data};
	const auto angle {Hdf5::read_dataset<double>(file, "/angle").data};
	const auto refl {Hdf5::read_dataset<double>(file, "/reflection").data};
	for (std::size_t i {}; i < energy.size(); ++i)
	{
		for (std::size_t j {}; j < angle.size(); ++j)
		{
			const double r {refl[i * angle.size() + j]};
			EXPECT_NEAR(table.get_reflection(energy[i], angle[j]), r,
				1e-12 * r) << "E = " << energy[i] << ", angle = "
				<< angle[j];
			if (energy[i] < 30.0) EXPECT_LT(r, 1e-4);
		}
	}

	EXPECT_NEAR(table.get_reflection(300.0, 70.0), 0.51, 0.04);
	std::vector<double> shares {};
	pcg32 rng {12345u, 7u};
	for (int n {}; n < 4000; ++n)
	{
		const Sputtering::ReflectedAtom a {table.sample_reflected(300.0,
			70.0, rng.next_double(), rng.next_double())};
		ASSERT_TRUE(a.ok);
		shares.push_back(a.energy_share);
		EXPECT_GT(a.cos_polar, 0.0);
		EXPECT_LE(a.cos_polar, 1.0);
	}
	std::nth_element(shares.begin(), shares.begin() + 2000, shares.end());
	EXPECT_NEAR(shares[2000], 0.36, 0.05);
}


namespace
{
	// The background for the 45 degree wall tests: one zone of 10 x 10
	// cells, each 1 cm in R and Z, starting at R = 1 m and Z = 0, and 4
	// toroidal cells of 0.1 rad. x is R and y is Z, both as cell indices.
	//
	// Cells with i + j >= 10 are wall (chi = 1), so the plasma is the lower
	// left triangle in (R, Z) and the wall the upper right, with a
	// staircase between them. Cell (2, 2) is wall too, alone in the
	// plasma, to stand for wall the outline doesn't include. The outline
	// is the straight line x + y = 10.5 (in cell units), which goes
	// through the middle of every face of the staircase.
	constexpr int diag_n {10};
	constexpr int diag_nz {4};
	constexpr double diag_dphi {0.1};

	double diag_R(double x) {return 1.0 + 0.01 * x;}
	double diag_Z(double y) {return 0.01 * y;}

	// With chi = false there's no wall mask, and with wall_faces = true
	// the zone's ymin and xmax faces are wall faces (as targets are on a
	// grid fitted to them) and its z faces periodic, with z the toroidal
	// angle.
	Background::Background diagonal_background(bool walls = true,
		bool chi_mask = true, bool wall_faces = false)
	{
		const int n {diag_n};
		const int nz {diag_nz};
		std::vector<double> x(n), gx(n + 1), z(nz), gz(nz + 1);
		for (int i {}; i <= n; ++i) gx[i] = i;
		for (int i {}; i < n; ++i) x[i] = i + 0.5;
		for (int k {}; k <= nz; ++k) gz[k] = k * diag_dphi;
		for (int k {}; k < nz; ++k) z[k] = (k + 0.5) * diag_dphi;

		Zones::Zones zones(2);
		zones.add_zone(x, x, z, gx, gx, gz);
		if (wall_faces)
		{
			zones.set_face(0, Zones::ymin, Zones::face_wall);
			zones.set_face(0, Zones::xmax, Zones::face_wall);
			zones.set_face(0, Zones::zmin, 0);
			zones.set_face(0, Zones::zmax, 0);
			zones.set_toroidal(0);
		}
		Background::Background bkg {};
		std::vector<double> times {0.0, 1.0};
		bkg.move_into_times(times);
		bkg.move_into_zones(zones);

		// Cell centers and corners, in Cartesian coordinates, with
		// (R, z, Z) right handed (the background's default phi_sign = +1)
		Vectors::ZonedVector<double> X(1, {n}, {n}, {nz}, 2);
		Vectors::ZonedVector<double> Y(1, {n}, {n}, {nz}, 2);
		Vectors::ZonedVector<double> Z(1, {n}, {n}, {nz}, 2);
		Vectors::ZonedVector<double> chi(1, {n}, {n}, {nz}, 2);
		for (int i {}; i < n; ++i)
		for (int j {}; j < n; ++j)
		for (int k {}; k < nz; ++k)
		{
			X(0, i, j, k) = diag_R(i + 0.5) * std::cos(z[k]);
			Y(0, i, j, k) = diag_R(i + 0.5) * std::sin(z[k]);
			Z(0, i, j, k) = diag_Z(j + 0.5);
			chi(0, i, j, k) = (i + j >= n || (i == 2 && j == 2)) ? 1.0
				: 0.0;
		}
		bkg.get_zones().fill_ghosts(chi);

		Vectors::ZonedVector<double> gX(1, {n + 1}, {n + 1}, {nz + 1}, 0);
		Vectors::ZonedVector<double> gY(1, {n + 1}, {n + 1}, {nz + 1}, 0);
		Vectors::ZonedVector<double> gZ(1, {n + 1}, {n + 1}, {nz + 1}, 0);
		for (int i {}; i <= n; ++i)
		for (int j {}; j <= n; ++j)
		for (int k {}; k <= nz; ++k)
		{
			gX(0, i, j, k) = diag_R(i) * std::cos(gz[k]);
			gY(0, i, j, k) = diag_R(i) * std::sin(gz[k]);
			gZ(0, i, j, k) = diag_Z(j);
		}

		bkg.move_into_X(X);
		bkg.move_into_Y(Y);
		bkg.move_into_Z(Z);
		bkg.move_into_grid_X(gX);
		bkg.move_into_grid_Y(gY);
		bkg.move_into_grid_Z(gZ);
		if (chi_mask) bkg.move_into_chi(chi);

		// The outline x + y = 10.5, from the R axis to the Z axis
		if (walls)
		{
			Background::WallPolygon wall {};
			wall.R = {diag_R(10.5), diag_R(0.0)};
			wall.Z = {diag_Z(0.0), diag_Z(10.5)};
			bkg.set_walls({wall});
		}
		return bkg;
	}

	// The SOLEDGE3X test mesh's geometry, wall mask and wall outline in a
	// background, without any plasma (which surfaces don't need)
	Background::Background s3x_background(const S3XTest::TestMesh& m,
		const std::string& path)
	{
		S3XTest::write_mesh(path, m);
		const auto mesh {S3X::read_mesh(path, m.nphi)};
		Background::Background bkg {};
		std::vector<double> times {0.0, 1.0};
		bkg.move_into_times(times);
		auto zones {mesh.zones};
		bkg.move_into_zones(zones);
		Axisym::calc_geometry(S3X::to_axisym(mesh), bkg);
		S3X::load_chi(mesh, bkg);
		bkg.set_walls(mesh.walls);
		std::filesystem::remove(path);
		return bkg;
	}

	std::string s3x_mesh_path()
	{
		return (std::filesystem::temp_directory_path()
			/ ("flan_test_sputtering_mesh_" + std::to_string(getpid())
			+ ".h5")).string();
	}
}

// Along a 45 degree wall, every staircase face gets the wall's normal and
// 1 / sqrt(2) of its own area, and is right on the outline
TEST(SputteringSurface, DiagonalWall)
{
	const auto bkg {diagonal_background()};
	const Sputtering::Surface surface(bkg);

	// Plasma cells on the staircase are (i, 9 - i). Each has a wall cell
	// above it (ymax) except the one at the top edge, and to its right
	// (xmax) except the one at the right edge: 9 + 9 faces. The lone wall
	// cell adds 4 more. Every one is in each of the 4 toroidal cells.
	ASSERT_EQ(surface.size(), static_cast<std::size_t>((18 + 4) * diag_nz));
	EXPECT_EQ(surface.num_fallback(), 4 * diag_nz);

	const double s {1.0 / std::sqrt(2.0)};
	double total {};
	for (const auto& e : surface.elements())
	{
		total += e.area;
		if (e.fallback) continue;

		// On the staircase, a face of plasma cell (i, 9 - i), with the wall
		// cell across it to the right or above
		EXPECT_EQ(e.i + e.j, diag_n - 1);
		EXPECT_TRUE(e.face == Zones::xmax || e.face == Zones::ymax);
		EXPECT_EQ(e.wall_zone, 0);
		EXPECT_EQ(e.wall_i, e.i + (e.face == Zones::xmax ? 1 : 0));
		EXPECT_EQ(e.wall_j, e.j + (e.face == Zones::ymax ? 1 : 0));

		// Its own area is 1 cm x R at its middle x 0.1 rad
		const double R_mid {e.face == Zones::xmax ? diag_R(e.i + 1)
			: diag_R(e.i + 0.5)};
		EXPECT_NEAR(e.R_mid, R_mid, 1e-12);
		EXPECT_NEAR(e.area_face, 0.01 * R_mid * diag_dphi, 1e-14);

		// The wall's normal, into the plasma (down and to the left), and
		// the area projected onto it
		EXPECT_NEAR(e.n_R, -s, 1e-12);
		EXPECT_NEAR(e.n_Z, -s, 1e-12);
		EXPECT_NEAR(e.area, s * e.area_face, 1e-14);
		EXPECT_NEAR(e.wall_dist, 0.0, 1e-12);
		EXPECT_DOUBLE_EQ(e.phi_max - e.phi_min, diag_dphi);
	}
	EXPECT_NEAR(surface.total_area(), total, 1e-12);
}

// The faces around a wall cell far from the outline fall back to their own
// normal and area. So does every face when there's no outline at all.
TEST(SputteringSurface, Fallback)
{
	const Sputtering::Surface surface(diagonal_background());
	int found {};
	for (const auto& e : surface.elements())
	{
		if (!e.fallback) continue;
		++found;

		// One of the four plasma cells around wall cell (2, 2), with the
		// face toward it, and a normal pointing back into the plasma
		const bool left {e.i == 1 && e.j == 2 && e.face == Zones::xmax};
		const bool right {e.i == 3 && e.j == 2 && e.face == Zones::xmin};
		const bool below {e.i == 2 && e.j == 1 && e.face == Zones::ymax};
		const bool above {e.i == 2 && e.j == 3 && e.face == Zones::ymin};
		EXPECT_TRUE(left || right || below || above);
		EXPECT_NEAR(e.n_R, left ? -1.0 : right ? 1.0 : 0.0, 1e-12);
		EXPECT_NEAR(e.n_Z, below ? -1.0 : above ? 1.0 : 0.0, 1e-12);
		EXPECT_DOUBLE_EQ(e.area, e.area_face);

		// The middle of the face is (x, y) in cell units, and the outline
		// x + y = 10.5 is (10.5 - x - y) / sqrt(2) cells away. That's more
		// than the 2 cell widths (2 cm) allowed.
		const double x {(e.R_mid - 1.0) / 0.01};
		const double y {e.Z_mid / 0.01};
		EXPECT_NEAR(e.wall_dist, 0.01 * (10.5 - x - y) / std::sqrt(2.0),
			1e-12);
		EXPECT_GT(e.wall_dist, 0.02);
	}
	EXPECT_EQ(found, 4 * diag_nz);

	const Sputtering::Surface no_walls(diagonal_background(false));
	EXPECT_EQ(no_walls.size(), surface.size());
	EXPECT_EQ(no_walls.num_fallback(), static_cast<int>(no_walls.size()));
}

// A larger max_wall_dist lets faces farther from the outline use it
TEST(SputteringSurface, MaxWallDist)
{
	const auto bkg {diagonal_background()};
	EXPECT_EQ(Sputtering::Surface(bkg, 100.0).num_fallback(), 0);
}

// Without a wall mask or wall faces on a toroidal grid (e.g., a Gkeyll
// background) there are no surfaces
TEST(SputteringSurface, NeedsChi)
{
	EXPECT_EXIT(Sputtering::Surface {Background::Background {}},
		testing::ExitedWithCode(EXIT_FAILURE), "wall mask");
}

// On a grid fitted to the targets (no wall mask), every cell face on a
// wall face of a zone is an element, with the face's own normal (into the
// plasma) and area. Here those are the bottom row (ymin, normal +Z) and
// the right column (xmax, normal -R) of the 45 degree wall's grid.
TEST(SputteringSurface, TargetFaces)
{
	const auto bkg {diagonal_background(true, false, true)};
	const Sputtering::Surface surface(bkg);
	EXPECT_TRUE(surface.from_wall_faces());
	ASSERT_EQ(surface.size(), static_cast<std::size_t>(2 * diag_n
		* diag_nz));
	EXPECT_EQ(surface.num_fallback(), 0);

	double expected_total {};
	for (const auto& e : surface.elements())
	{
		EXPECT_TRUE(e.on_wall_face());
		EXPECT_EQ(e.zone, 0);
		EXPECT_FALSE(e.fallback);
		EXPECT_DOUBLE_EQ(e.area, e.area_face);
		EXPECT_DOUBLE_EQ(e.phi_min, e.k * diag_dphi);
		EXPECT_DOUBLE_EQ(e.phi_max - e.phi_min, diag_dphi);
		ASSERT_TRUE(e.face == Zones::ymin || e.face == Zones::xmax);
		if (e.face == Zones::ymin)
		{
			EXPECT_EQ(e.j, 0);
			EXPECT_NEAR(e.n_R, 0.0, 1e-12);
			EXPECT_NEAR(e.n_Z, 1.0, 1e-12);
			EXPECT_NEAR(e.Z_mid, 0.0, 1e-14);
			EXPECT_NEAR(e.R_mid, diag_R(e.i + 0.5), 1e-12);
		}
		else
		{
			EXPECT_EQ(e.i, diag_n - 1);
			EXPECT_NEAR(e.n_R, -1.0, 1e-12);
			EXPECT_NEAR(e.n_Z, 0.0, 1e-12);
			EXPECT_NEAR(e.R_mid, diag_R(diag_n), 1e-12);
			EXPECT_NEAR(e.Z_mid, diag_Z(e.j + 0.5), 1e-14);
		}
		const double area {0.01 * e.R_mid * diag_dphi};
		EXPECT_NEAR(e.area, area, 1e-14);
		expected_total += area;
	}
	EXPECT_NEAR(surface.total_area(), expected_total, 1e-12);

	// Only toroidal zones: without z being phi there's no surface
	auto flat {diagonal_background(true, false, true)};
	Zones::Zones zones(2);
	const auto& z0 {flat.get_zones()};
	zones.add_zone(z0.get_x(0), z0.get_y(0), z0.get_z(0), z0.get_grid_x(0),
		z0.get_grid_y(0), z0.get_grid_z(0));
	zones.set_face(0, Zones::ymin, Zones::face_wall);
	flat.move_into_zones(zones);
	EXPECT_EXIT(Sputtering::Surface {flat},
		testing::ExitedWithCode(EXIT_FAILURE), "wall mask");
}

// With a wall mask the wall faces are inside the material, so they're not
// elements: the staircase is the same with or without them
TEST(SputteringSurface, StaircaseIgnoresWallFaces)
{
	const Sputtering::Surface plain(diagonal_background());
	const Sputtering::Surface with(diagonal_background(true, true, true));
	EXPECT_FALSE(with.from_wall_faces());
	ASSERT_EQ(with.size(), plain.size());
	for (std::size_t e {}; e < plain.size(); ++e)
	{
		EXPECT_FALSE(with.elements()[e].on_wall_face());
		EXPECT_EQ(with.elements()[e].i, plain.elements()[e].i);
		EXPECT_EQ(with.elements()[e].j, plain.elements()[e].j);
		EXPECT_EQ(with.elements()[e].face, plain.elements()[e].face);
	}
}

// On the SOLEDGE3X test mesh, the wall is zone 3's last psi row, and the
// outline is a circle along its inner edge. Every face between it and the
// row below is an element, with the circle's inward normal, and they add
// up to the area of that part of the torus.
TEST(SputteringSurface, S3XCircle)
{
	const S3XTest::TestMesh m {};
	const auto bkg {s3x_background(m, s3x_mesh_path())};
	const Sputtering::Surface surface(bkg);

	ASSERT_EQ(surface.size(), static_cast<std::size_t>(m.ntheta * m.nphi));
	EXPECT_EQ(surface.num_fallback(), 0);

	const double r_wall {m.a0 * S3XTest::wall_r(m)};
	for (const auto& e : surface.elements())
	{
		EXPECT_EQ(e.zone, 2);
		EXPECT_EQ(e.i, m.npsi_sol - 2);
		EXPECT_EQ(e.face, Zones::xmax);

		// The normal points in toward the circle's center, (R0, 0)
		const double dR {e.R_mid - m.R0};
		const double r {std::hypot(dR, e.Z_mid)};
		EXPECT_GT(-(e.n_R * dR + e.n_Z * e.Z_mid) / r, 1.0 - 1e-4);
		EXPECT_NEAR(e.area, e.area_face, 1e-4 * e.area_face);
		EXPECT_LT(e.wall_dist, 1e-3 * r_wall);
	}

	// Half a torus of minor radius r_wall (theta from 0 to pi) has area
	// 2 pi^2 R0 r_wall. The faces are chords of the circle, so they're a
	// little short: 1 - (dtheta / 2)^2 / 6, about 3e-4 here.
	const double expected {2.0 * S3XTest::pi * S3XTest::pi * m.R0 * r_wall};
	EXPECT_NEAR(surface.total_area() / expected, 1.0, 1e-3);
}

// A wall cell across a zone face is found from the plasma cell on the
// other side, using the ghost cells. With zone 3's first psi row also
// wall, zone 1's last row has a face on it (and so does zone 3's second
// row, from the other side). Both are far from the outline, so they fall
// back to their own normals.
TEST(SputteringSurface, S3XAcrossZones)
{
	S3XTest::TestMesh m {};
	m.chi_zone3_first_row = true;
	const auto bkg {s3x_background(m, s3x_mesh_path())};
	const Sputtering::Surface surface(bkg);

	const int per_row {m.ntheta * m.nphi};
	ASSERT_EQ(surface.size(), static_cast<std::size_t>(3 * per_row));
	EXPECT_EQ(surface.num_fallback(), 2 * per_row);

	int zone1 {};
	for (const auto& e : surface.elements())
	{
		if (e.zone != 0) continue;
		++zone1;
		EXPECT_EQ(e.i, m.npsi_core - 1);
		EXPECT_EQ(e.face, Zones::xmax);
		EXPECT_TRUE(e.fallback);

		// The wall cell is across the zone face, in zone 3's first row
		EXPECT_EQ(e.wall_zone, 2);
		EXPECT_EQ(e.wall_i, 0);
		EXPECT_EQ(e.wall_j, e.j);

		// Pointing back into zone 1, toward the circle's center
		const double dR {e.R_mid - m.R0};
		EXPECT_LT(e.n_R * dR + e.n_Z * e.Z_mid, 0.0);
	}
	EXPECT_EQ(zone1, per_row);
}


namespace
{
	// Electron and ion (D) masses for the source tests (amu)
	constexpr double me_amu {5.4858e-4};
	constexpr double mi_amu {2.014};

	// The uniform plasma put on the 45 degree wall background for the
	// source tests, the same in both time frames, in Cartesian components
	struct Plasma
	{
		double n {1e19};		// Density (m^-3)
		double te {20.0};		// Electron temperature (eV)
		double ti {20.0};		// Ion temperature (eV)
		std::array<double, 3> B {0.0, 0.0, 2.0};	// Field (T)
		std::array<double, 3> u {0.0, 0.0, 1e4};	// Flow (m/s)
		std::array<double, 3> E {0.0, 0.0, 0.0};	// Electric field (V/m)
	};

	// The 45 degree wall background with a uniform plasma. B is along Z by
	// default and the flow is up, toward the wall (which is up and to the
	// right of the plasma), with no electric field.
	Background::Background diagonal_with_plasma(const Plasma& p,
		Background::Background bkg = diagonal_background())
	{
		bkg.set_elec_mass_amu(me_amu);
		bkg.set_ion_mass_amu(mi_amu);
		auto field = [&](double value)
		{
			Vectors::ZonedVector<double> v(2, {diag_n}, {diag_n},
				{diag_nz}, 2);
			for (auto& x : v.get_data()) x = value;
			return v;
		};
		auto ne {field(p.n)}, te {field(p.te)}, ti {field(p.ti)};
		auto bX {field(p.B[0])}, bY {field(p.B[1])}, bZ {field(p.B[2])};
		auto uX {field(p.u[0])}, uY {field(p.u[1])}, uZ {field(p.u[2])};
		auto eX {field(p.E[0])}, eY {field(p.E[1])}, eZ {field(p.E[2])};
		bkg.move_into_ne(ne);
		bkg.move_into_te(te);
		bkg.move_into_ti(ti);
		bkg.move_into_bX(bX);
		bkg.move_into_bY(bY);
		bkg.move_into_bZ(bZ);
		bkg.move_into_uX(uX);
		bkg.move_into_uY(uY);
		bkg.move_into_uZ(uZ);
		bkg.move_into_eX(eX);
		bkg.move_into_eY(eY);
		bkg.move_into_eZ(eZ);
		return bkg;
	}

	// The element's normal in Cartesian coordinates at the middle of its
	// phi range, the same way Source does it, for a background with
	// toroidal handedness phi_sign (Background::get_phi_sign)
	std::array<double, 3> cartesian_normal(
		const Sputtering::SurfaceElement& e, const double phi_sign)
	{
		const double phi {0.5 * (e.phi_min + e.phi_max)};
		return {e.n_R * std::cos(phi), e.n_R * phi_sign * std::sin(phi),
			e.n_Z};
	}

	// A table with yield c at every energy and angle
	Table constant_table(double c)
	{
		Table t {};
		t.energy = {1.0, 10.0, 100.0, 1e5};
		t.yield.assign(t.energy.size() * t.angle.size(), c);
		return t;
	}

	// A table with yield 0 up to e0 and c from just above it (a step)
	Table step_table(double e0, double c)
	{
		Table t {};
		t.energy = {1.0, e0, e0 * (1.0 + 1e-12), 1e5};
		t.yield.clear();
		for (const double e : t.energy)
		{
			for (std::size_t a {}; a < t.angle.size(); ++a)
				t.yield.push_back(e > e0 ? c : 0.0);
		}
		return t;
	}

	Options::Options source_options()
	{
		Options::Options opts {};
		opts.set_imp_atom_num(74);
		return opts;
	}
}

// The sheath and presheath energy, by hand: for D at Ti = Te it's
// about 3.34 Te
TEST(SputteringSource, SheathEnergy)
{
	const double drop {-0.5 * std::log(2.0 * S3XTest::pi * me_amu / mi_amu
		* 2.0) + 0.5};
	EXPECT_NEAR(drop, 3.3386, 1e-4);
	EXPECT_NEAR(Sputtering::sheath_energy(20.0, 20.0, me_amu, mi_amu, 1),
		20.0 * drop, 1e-12);
	EXPECT_NEAR(Sputtering::sheath_energy(20.0, 20.0, me_amu, mi_amu, 2),
		40.0 * drop, 1e-12);

	// With cold ions, the drop is a little bigger
	const double cold {-0.5 * std::log(2.0 * S3XTest::pi * me_amu / mi_amu)
		+ 0.5};
	EXPECT_NEAR(Sputtering::sheath_energy(10.0, 0.0, me_amu, mi_amu, 1),
		10.0 * cold, 1e-12);
}

// A constant yield averages to itself. A step from 0 to c at e0 averages
// to c times the fraction of a Gamma(2, Ti) distribution above
// x0 = (e0 - E_sheath) / Ti, which is (1 + x0) e^-x0. The step is put on a
// boundary between the quadrature's points, x0 = 1 or 2, so the midpoint
// rule is good to about dx^2.
TEST_F(SputteringTable, EffectiveYield)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable constant(m_path);
	EXPECT_NEAR(Sputtering::effective_yield(constant, 60.0, 20.0, 45.0)
		.yield, 0.02, 1e-14);

	for (const double x0 : {1.0, 2.0})
	{
		const double e_sheath {60.0};
		const double ti {20.0};
		write(step_table(e_sheath + x0 * ti, 0.05));
		const Sputtering::YieldTable step(m_path);
		const auto y {Sputtering::effective_yield(step, e_sheath, ti,
			30.0)};
		EXPECT_NEAR(y.yield, 0.05 * (1.0 + x0) * std::exp(-x0), 2e-3 * 0.05)
			<< "x0 = " << x0;
		EXPECT_EQ(y.frac_above, 0.0);
	}

	// Everything below the threshold: no yield
	write(step_table(1e4, 0.05));
	EXPECT_NEAR(Sputtering::effective_yield(Sputtering::YieldTable {m_path},
		60.0, 20.0, 30.0).yield, 0.0, 1e-12);
}

// Parallel flux onto the 45 degree wall, with B along Z and the flow up:
// n u |b . n| = n u / sqrt(2), and the rest of the source follows from it
TEST_F(SputteringTable, SourceParallel)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	const Plasma p {};
	const auto bkg {diagonal_with_plasma(p)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg, table, source_options());

	ASSERT_EQ(source.size(), surface.size());
	ASSERT_EQ(source.nframes(), 2);
	const double e_sheath {Sputtering::sheath_energy(p.te, p.ti, me_amu,
		mi_amu, 1)};
	for (int t {}; t < 2; ++t)
	{
		double total {};
		for (std::size_t e {}; e < source.size(); ++e)
		{
			const auto& el {surface.elements()[e]};
			const std::size_t idx {t * source.size() + e};
			const auto n {cartesian_normal(el, bkg.get_phi_sign())};

			// u_par = u_z, b_hat = Z_hat, so the parallel velocity into
			// the wall is -u_z n_z
			const double expected {p.n * std::max(0.0, -p.u[2] * n[2])};
			EXPECT_NEAR(source.flux_par()[idx], -p.n * p.u[2] * n[2],
				1e-6 * p.n * p.u[2]);
			EXPECT_NEAR(source.flux()[idx], expected, 1e-6 * p.n * p.u[2]);
			EXPECT_NEAR(source.flux_exb()[idx], 0.0, 1e-6);
			EXPECT_NEAR(source.energy()[idx], e_sheath + 2.0 * p.ti, 1e-10);
			EXPECT_NEAR(source.yield()[idx], 0.02, 1e-14);
			EXPECT_NEAR(source.rate()[idx], expected * 0.02 * el.area,
				1e-6 * p.n * p.u[2] * 0.02 * el.area);
			total += source.rate()[idx];

			// On the outline, n_Z = -1 / sqrt(2), so it's n u / sqrt(2)
			if (!el.fallback)
			{
				EXPECT_NEAR(source.flux()[idx], p.n * p.u[2]
					/ std::sqrt(2.0), 1e-6 * p.n * p.u[2]);
			}
		}
		EXPECT_NEAR(source.total_rate()[t], total, 1e-9 * total);
	}
	EXPECT_NEAR(source.mean_total_rate(), source.total_rate()[0],
		1e-9 * source.total_rate()[0]);
	EXPECT_EQ(source.num_above_table(), 0);
}

// The E x B drift adds to the flux onto the wall. With B along Z and E
// along Y, v_E = E / B along X. "parallel" leaves it out. Flow away from
// the wall gives no flux.
TEST_F(SputteringTable, SourceExB)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	Plasma p {};
	p.E = {0.0, 5e3, 0.0};
	const double v_E {p.E[1] / p.B[2]};
	const auto bkg {diagonal_with_plasma(p)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg, table, source_options());

	auto opts_par {source_options()};
	opts_par.set_sput_flux_opt("parallel");
	const Sputtering::Source par(surface, bkg, table, opts_par);

	for (std::size_t e {}; e < source.size(); ++e)
	{
		const auto n {cartesian_normal(surface.elements()[e],
			bkg.get_phi_sign())};
		const double f_par {-p.n * p.u[2] * n[2]};
		const double f_exb {-p.n * v_E * n[0]};
		const double scale {p.n * p.u[2]};
		EXPECT_NEAR(source.flux_exb()[e], f_exb, 1e-6 * scale);
		EXPECT_NEAR(source.flux()[e], std::max(0.0, f_par + f_exb),
			1e-6 * scale);
		EXPECT_NEAR(par.flux()[e], std::max(0.0, f_par), 1e-6 * scale);
		EXPECT_NEAR(par.flux_exb()[e], f_exb, 1e-6 * scale);
	}

	// Flow down, away from the wall: no parallel flux into it
	Plasma away {};
	away.u = {0.0, 0.0, -1e4};
	const auto bkg_away {diagonal_with_plasma(away)};
	const Sputtering::Source none(Sputtering::Surface {bkg_away}, bkg_away,
		table, source_options());
	for (std::size_t e {}; e < none.size(); ++e)
	{
		const auto n {cartesian_normal(none.surface().elements()[e],
			bkg_away.get_phi_sign())};
		if (n[2] < 0.0) EXPECT_EQ(none.flux()[e], 0.0);
	}
}

// With the Bohm floor, a slow parallel flow onto the wall is replaced by
// the sound speed, sqrt(e (Te + Ti) / m_i)
TEST_F(SputteringTable, SourceBohmFloor)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	Plasma p {};
	p.u = {0.0, 0.0, 10.0};
	const auto bkg {diagonal_with_plasma(p)};
	const Sputtering::Surface surface(bkg);
	auto opts {source_options()};
	opts.set_sput_bohm_floor("on");
	const Sputtering::Source source(surface, bkg, table, opts);

	const double c_s {std::sqrt(1.602e-19 * (p.te + p.ti)
		/ (mi_amu * 1.661e-27))};
	for (std::size_t e {}; e < source.size(); ++e)
	{
		const auto n {cartesian_normal(surface.elements()[e],
			bkg.get_phi_sign())};
		EXPECT_NEAR(source.flux_par()[e], p.n * std::max(-p.u[2] * n[2],
			c_s * std::abs(n[2])), 1e-6 * p.n * c_s);
	}
}

// The background ions are the source's first and (without sput_proj_*)
// only projectile: Z = 1, at ne, singly charged, with Lambda from the
// table's masses. Its yield is the source's yield.
TEST_F(SputteringTable, SourceProjectiles)
{
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, source_options());
	ASSERT_EQ(source.projectiles().size(), 1u);
	const Sputtering::Projectile& d {source.projectiles()[0]};
	EXPECT_EQ(d.spec.atom_num, 1);
	EXPECT_EQ(d.spec.conc, 1.0);
	EXPECT_EQ(d.spec.charge, 1);
	EXPECT_EQ(d.table.path(), m_path);
	EXPECT_NEAR(d.lambda, 4.0 * 2.014 * 183.84 / std::pow(2.014 + 183.84,
		2), 1e-15);
	EXPECT_EQ(source.projectile_yield(0), source.yield());
	EXPECT_THROW(source.projectile_yield(1), std::out_of_range);
}

// make_projectile: an impurity projectile's table must be for that
// impurity on the wall
TEST_F(SputteringTable, MakeProjectile)
{
	Table oxygen {constant_table(0.5)};
	oxygen.projectile_Z = 8.0;
	oxygen.projectile_mass_amu = 15.9994;
	write(oxygen);
	const Sputtering::YieldTable table(m_path);
	Options::SputProjectile spec {};
	spec.atom_num = 8;
	spec.conc = 0.01;
	spec.charge = 6;
	const auto p {Sputtering::make_projectile(spec, table,
		source_options())};
	EXPECT_EQ(p.spec.atom_num, 8);
	EXPECT_EQ(p.spec.conc, 0.01);
	EXPECT_NEAR(p.lambda, 4.0 * 15.9994 * 183.84 / std::pow(15.9994
		+ 183.84, 2), 1e-15);

	const auto fails {testing::ExitedWithCode(EXIT_FAILURE)};
	spec.atom_num = 6;
	EXPECT_EXIT(Sputtering::make_projectile(spec, table, source_options()),
		fails, "given for Z = 6 in sput_proj_tables");
	spec.atom_num = 8;
	auto carbon_wall {source_options()};
	carbon_wall.set_imp_atom_num(6);
	EXPECT_EXIT(Sputtering::make_projectile(spec, table, carbon_wall),
		fails, "imp_atom_num");
}

namespace
{
	// An O on W table with yield 0 up to e0 and c above it
	Table oxygen_step(const double e0, const double c)
	{
		Table t {step_table(e0, c)};
		t.projectile_Z = 8.0;
		t.projectile_mass_amu = 15.9994;
		return t;
	}

	// Checks a source's channels at every idx: the background ions'
	// first, every weight positive except maybe theirs, and the weights
	// adding up to the yield
	void expect_channels_add_up(const Sputtering::Source& source)
	{
		const auto& off {source.channel_offset()};
		ASSERT_EQ(off.size(), source.yield().size() + 1);
		for (std::size_t idx {}; idx < source.yield().size(); ++idx)
		{
			ASSERT_LT(off[idx], off[idx + 1]);
			EXPECT_EQ(source.channel_projectile()[off[idx]], 0);
			double total {};
			for (int k {off[idx]}; k < off[idx + 1]; ++k)
			{
				if (k > off[idx]) EXPECT_GT(source.channel_weight()[k], 0.0);
				total += source.channel_weight()[k];
			}
			EXPECT_NEAR(total, source.yield()[idx],
				1e-12 * source.yield()[idx]);
		}
	}
}

// An impurity ion at a fixed charge: its flux is conc times the
// background ions', it hits with q times their sheath energy, and its
// yield adds conc Y to the yield per background ion. With a step at
// 150 eV and Te = Ti = 20 eV, O+ (E_sheath 67 eV) sputters only from the
// thermal tail, O3+ (200 eV) all the time.
TEST_F(SputteringTable, ImpurityFixedCharge)
{
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	write(oxygen_step(150.0, 0.5), m_self_path);
	const Sputtering::YieldTable o_table {m_self_path};
	const auto opts {source_options()};

	for (const int q : {1, 3})
	{
		Options::SputProjectile spec {};
		spec.atom_num = 8;
		spec.conc = 0.01;
		spec.charge = q;
		const Sputtering::Source source(surface, bkg,
			Sputtering::YieldTable {m_path}, opts, Sheath::Model::off,
			{Sputtering::make_projectile(spec, o_table, opts)});
		ASSERT_EQ(source.projectiles().size(), 2u);

		const double y_o {Sputtering::effective_yield(o_table,
			Sputtering::sheath_energy(20.0, 20.0, me_amu, mi_amu, q), 20.0,
			opts.sput_angle_val()).yield};
		if (q == 1) EXPECT_TRUE(y_o > 0.0 && y_o < 0.2) << y_o;
		else EXPECT_NEAR(y_o, 0.5, 1e-12);
		for (std::size_t idx {}; idx < source.yield().size(); ++idx)
		{
			EXPECT_NEAR(source.projectile_yield(0)[idx], 0.02, 1e-12);
			EXPECT_NEAR(source.projectile_yield(1)[idx], y_o, 1e-12);
			EXPECT_EQ(source.projectile_charge(1)[idx], q);
			EXPECT_EQ(source.projectile_charge(0)[idx], 1);
			EXPECT_NEAR(source.yield()[idx], 0.02 + 0.01 * y_o, 1e-12);
			const std::size_t e {idx % source.size()};
			EXPECT_NEAR(source.rate()[idx], source.flux()[idx]
				* source.yield()[idx] * surface.elements()[e].area,
				1e-12 * source.rate()[idx]);

			// Two channels: D+ and O^q+
			const int k {source.channel_offset()[idx]};
			ASSERT_EQ(source.channel_offset()[idx + 1] - k, 2);
			EXPECT_EQ(source.channel_projectile()[k + 1], 1);
			EXPECT_EQ(source.channel_charge()[k + 1], q);
			EXPECT_NEAR(source.channel_weight()[k + 1], 0.01 * y_o, 1e-14);
		}
		expect_channels_add_up(source);
	}
}

// Below threshold an impurity sputters nothing and has no channel, but
// still has its charge
TEST_F(SputteringTable, ImpurityBelowThreshold)
{
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	write(oxygen_step(1e4, 0.5), m_self_path);
	const auto opts {source_options()};
	Options::SputProjectile spec {};
	spec.atom_num = 8;
	spec.conc = 0.01;
	spec.charge = 2;
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::off,
		{Sputtering::make_projectile(spec,
		Sputtering::YieldTable {m_self_path}, opts)});
	for (std::size_t idx {}; idx < source.yield().size(); ++idx)
	{
		EXPECT_EQ(source.projectile_yield(1)[idx], 0.0);
		EXPECT_EQ(source.projectile_charge(1)[idx], 2.0);
		EXPECT_EQ(source.channel_offset()[idx + 1]
			- source.channel_offset()[idx], 1);
	}
	expect_channels_add_up(source);
}

// A coronal impurity: its yield is the coronal fractions times each
// charge's yield, with a channel per charge state that sputters
TEST_F(SputteringTable, ImpurityCoronal)
{
	using namespace OpenADASTest;
	const fs::path root {write_fake_adas_dir("source_coronal", scd_rate,
		acd_rate)};
	auto scd {std::make_shared<const OpenADAS::OpenADAS>(root.string(),
		fake_year, fake_Z, "scd")};
	auto acd {std::make_shared<const OpenADAS::OpenADAS>(root.string(),
		fake_year, fake_Z, "acd")};

	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	Table li {step_table(100.0, 0.3)};
	li.projectile_Z = fake_Z;
	li.projectile_mass_amu = 6.94;
	write(li, m_self_path);
	const Sputtering::YieldTable li_table {m_self_path};
	const auto opts {source_options()};

	Options::SputProjectile spec {};
	spec.atom_num = fake_Z;
	spec.conc = 0.05;
	spec.charge = 0;
	Sputtering::Projectile p {Sputtering::make_projectile(spec, li_table,
		opts)};
	p.scd = scd;
	p.acd = acd;
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::off, {p});

	const auto f {OpenADAS::coronal_fractions(*scd, *acd, 1e19, 20.0)};
	double y {};
	double mean_q {};
	int sputtering {};
	for (int q {1}; q <= fake_Z; ++q)
	{
		const double yq {Sputtering::effective_yield(li_table,
			Sputtering::sheath_energy(20.0, 20.0, me_amu, mi_amu, q), 20.0,
			opts.sput_angle_val()).yield};
		y += f[q] * yq;
		mean_q += q * f[q];
		if (f[q] * yq > 0.0) ++sputtering;
	}
	ASSERT_GT(sputtering, 1);
	for (std::size_t idx {}; idx < source.yield().size(); ++idx)
	{
		EXPECT_NEAR(source.projectile_yield(1)[idx], y, 1e-12);
		EXPECT_NEAR(source.projectile_charge(1)[idx], mean_q, 1e-12);
		EXPECT_EQ(source.channel_offset()[idx + 1]
			- source.channel_offset()[idx], 1 + sputtering);
	}
	expect_channels_add_up(source);

	// Without its rates it can't be coronal
	p.scd = nullptr;
	EXPECT_EXIT(Sputtering::Source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::off, {p}),
		testing::ExitedWithCode(EXIT_FAILURE), "no OpenADAS rates");
}

// Births with an impurity projectile (O3+ at 1%, a step at 220 eV, near
// its sheath energy): which projectile sputtered an atom is picked in
// proportion to the channels' weights; an O birth's impact energy follows
// Y(E) p(E) above the step, with q times the D sheath energy; and each
// atom's energy is cut off at its own projectile's Lambda times the
// impact energy (0.29 for O, 0.043 for D).
TEST_F(SputteringTable, ImpurityBirths)
{
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	write(oxygen_step(220.0, 0.5), m_self_path);
	const Sputtering::YieldTable o_table {m_self_path};
	const auto opts {source_options()};
	Options::SputProjectile spec {};
	spec.atom_num = 8;
	spec.conc = 0.01;
	spec.charge = 3;
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::off,
		{Sputtering::make_projectile(spec, o_table, opts)});
	const double lam_d {source.projectiles()[0].lambda};
	const double lam_o {source.projectiles()[1].lambda};
	EXPECT_NEAR(lam_o, 0.294, 1e-3);

	// The O table in the view is the one read
	const auto v {source.view()};
	ASSERT_EQ(v.n_proj, 2);
	const Sputtering::YieldView o_view {Sputtering::projectile_table(v.proj,
		1)};
	for (const double e : {100.0, 221.0, 500.0})
		EXPECT_EQ(Sputtering::get_yield(o_view, e, 30.0),
			o_table.get_yield(e, 30.0));

	// Analytic: the share of O births, and their mean impact energy
	const double e_s {Sputtering::sheath_energy(20.0, 20.0, me_amu, mi_amu,
		3)};
	double wy {}, wye {};
	for (int n {}; n < v.quad.n; ++n)
	{
		const double e {e_s + v.quad.x[n] * 20.0};
		const double y {o_table.get_yield(e, opts.sput_angle_val())};
		wy += v.quad.w[n] * y;
		wye += v.quad.w[n] * y * e;
	}
	const double y_o {wy};
	const double share {0.01 * y_o / (0.02 + 0.01 * y_o)};
	ASSERT_TRUE(share > 0.05 && share < 0.25) << share;
	const double mean_e {wye / wy};

	pcg32 rng(11, 1);
	constexpr int n {40000};
	int n_o {};
	double sum_e {}, sum_e2 {};
	bool beyond_d {};
	for (int k {}; k < n; ++k)
	{
		const auto b {source.sample_birth(rng)};
		if (b.projectile == 1)
		{
			++n_o;
			EXPECT_EQ(b.charge, 3);
			EXPECT_GT(b.e_impact, 220.0);
			EXPECT_EQ(b.a_impact, opts.sput_angle_val());
			EXPECT_LE(b.e_atom, lam_o * b.e_impact * (1.0 + 1e-12));
			beyond_d = beyond_d || b.e_atom > lam_d * b.e_impact;
			sum_e += b.e_impact;
			sum_e2 += b.e_impact * b.e_impact;
		}
		else
		{
			EXPECT_EQ(b.projectile, 0);
			EXPECT_EQ(b.charge, 1);
			EXPECT_LE(b.e_atom, lam_d * b.e_impact * (1.0 + 1e-12));
		}
	}
	EXPECT_TRUE(beyond_d);
	EXPECT_NEAR(static_cast<double>(n_o) / n, share,
		4.0 * std::sqrt(share * (1.0 - share) / n));
	const double m {sum_e / n_o};
	const double sd {std::sqrt(sum_e2 / n_o - m * m)};
	EXPECT_NEAR(m, mean_e, 4.0 * sd / std::sqrt(n_o));
}

// Coronal charge states are picked in proportion to their weights, and
// with a constant yield that's their coronal fractions. The totals per
// projectile: rates adding up to the source's, the charge fractions over
// the wall (the plasma is the same everywhere, so the coronal ones), and
// the mean charge of the ions that sputter (the mean charge, with a
// constant yield).
TEST_F(SputteringTable, ImpurityBirthCharges)
{
	using namespace OpenADASTest;
	const fs::path root {write_fake_adas_dir("birth_charges", scd_rate,
		acd_rate)};
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	Table li {constant_table(0.3)};
	li.projectile_Z = fake_Z;
	li.projectile_mass_amu = 6.94;
	write(li, m_self_path);
	const auto opts {source_options()};
	Options::SputProjectile spec {};
	spec.atom_num = fake_Z;
	spec.conc = 0.1;
	spec.charge = 0;
	Sputtering::Projectile p {Sputtering::make_projectile(spec,
		Sputtering::YieldTable {m_self_path}, opts)};
	p.scd = std::make_shared<const OpenADAS::OpenADAS>(root.string(),
		fake_year, fake_Z, "scd");
	p.acd = std::make_shared<const OpenADAS::OpenADAS>(root.string(),
		fake_year, fake_Z, "acd");
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::off, {p});
	const auto f {OpenADAS::coronal_fractions(*p.scd, *p.acd, 1e19, 20.0)};

	pcg32 rng(5, 2);
	constexpr int n {40000};
	std::array<int, 4> count {};
	int n_li {};
	for (int k {}; k < n; ++k)
	{
		const auto b {source.sample_birth(rng)};
		if (b.projectile == 1)
		{
			++n_li;
			++count[b.charge];
		}
	}
	// Li sputters 0.1 x 0.3 per D ion, D 0.02
	const double share {0.03 / 0.05};
	EXPECT_NEAR(static_cast<double>(n_li) / n, share,
		4.0 * std::sqrt(share * (1.0 - share) / n));
	for (int q {1}; q <= fake_Z; ++q)
	{
		EXPECT_NEAR(static_cast<double>(count[q]) / n_li, f[q],
			4.0 * std::sqrt(f[q] * (1.0 - f[q]) / n_li) + 1e-12)
			<< "q = " << q;
	}

	// The rates add up, element by element and over the run
	const auto r0 {source.projectile_rate(0)};
	const auto r1 {source.projectile_rate(1)};
	for (std::size_t idx {}; idx < source.rate().size(); ++idx)
	{
		EXPECT_NEAR(r0[idx] + r1[idx], source.rate()[idx],
			1e-12 * source.rate()[idx]);
	}
	EXPECT_NEAR(source.projectile_source_rate(0)
		+ source.projectile_source_rate(1), source.source_rate(),
		1e-12 * source.source_rate());
	EXPECT_NEAR(source.projectile_source_rate(1) / source.source_rate(),
		share, 1e-12);

	// Charge fractions and mean charges
	ASSERT_EQ(source.projectile_fractions(0).size(), 2u);
	EXPECT_NEAR(source.projectile_fractions(0)[1], 1.0, 1e-12);
	EXPECT_NEAR(source.projectile_sputtering_charge(0), 1.0, 1e-12);
	ASSERT_EQ(source.projectile_fractions(1).size(), f.size());
	double mean_q {};
	for (int q {}; q <= fake_Z; ++q)
	{
		EXPECT_NEAR(source.projectile_fractions(1)[q], f[q], 1e-12);
		mean_q += q * f[q];
	}
	EXPECT_NEAR(source.projectile_sputtering_charge(1), mean_q, 1e-12);

	// No histograms with the formula
	EXPECT_TRUE(source.projectile_ion_energy(1).empty());

	std::ostringstream os;
	Output::set_stream(&os);
	source.print_summary();
	Output::set_stream(nullptr);
	EXPECT_NE(os.str().find("By projectile"), std::string::npos);
	EXPECT_NE(os.str().find("Li at 0.1 ne"), std::string::npos) << os.str();
	EXPECT_NE(os.str().find("Li is in coronal equilibrium"),
		std::string::npos) << os.str();
}

// load_projectiles reads each species' table and, for coronal ones, its
// OpenADAS rates
TEST_F(SputteringTable, LoadProjectiles)
{
	using namespace OpenADASTest;
	const fs::path root {write_fake_adas_dir("load_projectiles", scd_rate,
		acd_rate)};
	Table li {constant_table(0.3)};
	li.projectile_Z = fake_Z;
	li.projectile_mass_amu = 6.94;
	write(li, m_self_path);
	write(oxygen_step(150.0, 0.5));

	auto opts {source_options()};
	opts.set_openadas_root(root.string());
	opts.set_sput_proj_atom_nums("3, 8");
	opts.set_sput_proj_concs("0.05, 0.01");
	opts.set_sput_proj_tables(m_self_path + ", " + m_path);
	opts.set_sput_proj_charges("coronal, 4");
	opts.set_sput_proj_openadas_years(std::to_string(fake_year) + ", none");
	const auto p {Sputtering::load_projectiles(opts)};
	ASSERT_EQ(p.size(), 2u);
	EXPECT_EQ(p[0].spec.atom_num, 3);
	EXPECT_EQ(p[0].table.path(), m_self_path);
	ASSERT_TRUE(p[0].scd && p[0].acd);
	EXPECT_EQ(p[0].scd->atomic_number(), 3);
	EXPECT_EQ(p[1].spec.charge, 4);
	EXPECT_EQ(p[1].table.path(), m_path);
	EXPECT_FALSE(p[1].scd || p[1].acd);
	EXPECT_TRUE(Sputtering::load_projectiles(source_options()).empty());

	// A table for another projectile than the one it's listed for
	opts.set_sput_proj_tables(m_path + ", " + m_path);
	EXPECT_EXIT(Sputtering::load_projectiles(opts),
		testing::ExitedWithCode(EXIT_FAILURE), "given for Z = 3");
}

// A table for the wrong impurity or projectile, or a bad angle, stops the
// run. A projectile mass far from the background's, or energies past the
// end of the table, are reported.
TEST_F(SputteringTable, SourceChecks)
{
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);

	auto carbon {source_options()};
	carbon.set_imp_atom_num(6);
	EXPECT_EXIT(Sputtering::Source(surface, bkg, table, carbon),
		testing::ExitedWithCode(EXIT_FAILURE), "imp_atom_num");

	auto angle {source_options()};
	angle.set_sput_angle_val(95.0);
	EXPECT_EXIT(Sputtering::Source(surface, bkg, table, angle),
		testing::ExitedWithCode(EXIT_FAILURE), "sput_angle_val");

	Table helium {constant_table(0.02)};
	helium.projectile_Z = 2.0;
	write(helium);
	EXPECT_EXIT(Sputtering::Source(surface, bkg,
		Sputtering::YieldTable {m_path}, source_options()),
		testing::ExitedWithCode(EXIT_FAILURE), "Z = 2");

	// Heavier background ions than the table's projectile
	auto heavy {diagonal_with_plasma(Plasma {})};
	heavy.set_ion_mass_amu(4.0);
	const Sputtering::Source mass(surface, heavy, table, source_options());
	std::ostringstream out {};
	Output::set_stream(&out);
	mass.print_summary();
	Output::set_stream(nullptr);
	EXPECT_NE(out.str().find("more than 5% off"), std::string::npos)
		<< out.str();

	// A table that ends at 50 eV, below every impact energy
	Table low {constant_table(0.02)};
	low.energy = {1.0, 10.0, 20.0, 50.0};
	write(low);
	const Sputtering::Source above(surface, bkg,
		Sputtering::YieldTable {m_path}, source_options());
	EXPECT_EQ(above.num_above_table(),
		static_cast<int>(2 * surface.size()));
}

// Thompson energies come out exactly as the inverse of the cut-off
// cumulative distribution: never above e_max, the median where F(E) is half
// of F(e_max), and the mean that of f(E) ~ E / (E + e_b)^3 on [0, e_max]
TEST(SputteringBirth, Thompson)
{
	const double e_b {8.79};
	const double e_max {20.0};
	auto F = [&](double e) {return e * e / ((e + e_b) * (e + e_b));};

	const int n {200000};
	double mean {};
	for (int k {}; k < n; ++k)
	{
		const double e {Sputtering::sample_thompson(e_b, e_max,
			(k + 0.5) / n)};
		EXPECT_LE(e, e_max);
		EXPECT_GE(e, 0.0);
		mean += e / n;
	}
	EXPECT_NEAR(F(Sputtering::sample_thompson(e_b, e_max, 0.5)),
		0.5 * F(e_max), 1e-12);

	// Mean of f on [0, e_max], numerically
	double num {}, den {};
	const int m {200000};
	for (int k {}; k < m; ++k)
	{
		const double e {(k + 0.5) * e_max / m};
		const double f {e / std::pow(e + e_b, 3)};
		num += e * f;
		den += f;
	}
	EXPECT_NEAR(mean, num / den, 1e-3 * num / den);

	// No room for any energy: the binding energy
	EXPECT_EQ(Sputtering::sample_thompson(e_b, 0.0, 0.3), e_b);
}

// Cosine directions are unit vectors on the normal's side, with cos(theta)
// = sqrt(u1), so cos^2(theta) averages 1/2, and no bias sideways
TEST(SputteringBirth, CosineDirection)
{
	std::array<double, 3> n {1.0, 2.0, -0.5};
	const double len {std::sqrt(1.0 + 4.0 + 0.25)};
	for (double& c : n) c /= len;

	const int m {200};
	double cos2 {};
	std::array<double, 3> sum {};
	for (int a {}; a < m; ++a)
	for (int b {}; b < m; ++b)
	{
		const double u1 {(a + 0.5) / m};
		const auto d {Sputtering::cosine_direction(n, u1, (b + 0.5) / m)};
		const double dn {d[0] * n[0] + d[1] * n[1] + d[2] * n[2]};
		EXPECT_NEAR(d[0] * d[0] + d[1] * d[1] + d[2] * d[2], 1.0, 1e-12);
		EXPECT_NEAR(dn, std::sqrt(u1), 1e-12);
		cos2 += dn * dn / (m * m);
		for (int c {}; c < 3; ++c) sum[c] += (d[c] - dn * n[c]) / (m * m);
	}
	EXPECT_NEAR(cos2, 0.5, 1e-4);
	for (int c {}; c < 3; ++c) EXPECT_NEAR(sum[c], 0.0, 1e-12);
}

// The sputtering ions' energies follow Y(E) p(eps). With a step table (0
// below E0, c above), none is below E0, and x = eps / Ti has the mean of
// x e^-x above x0, (x0^2 + 2 x0 + 2) / (x0 + 1). With no yield anywhere,
// the mean impact energy comes back.
TEST_F(SputteringTable, ImpactEnergy)
{
	const double e_sheath {60.0};
	const double ti {20.0};
	const double x0 {1.0};
	write(step_table(e_sheath + x0 * ti, 0.05));
	const Sputtering::YieldTable table(m_path);

	const int n {20000};
	double mean_x {};
	for (int k {}; k < n; ++k)
	{
		const double e {Sputtering::sample_impact_energy(table, e_sheath, ti,
			30.0, (k + 0.5) / n)};
		EXPECT_GT(e, e_sheath + x0 * ti);
		mean_x += (e - e_sheath) / ti / n;
	}
	EXPECT_NEAR(mean_x, (x0 * x0 + 2.0 * x0 + 2.0) / (x0 + 1.0), 5e-3);

	write(step_table(1e4, 0.05));
	EXPECT_DOUBLE_EQ(Sputtering::sample_impact_energy(
		Sputtering::YieldTable {m_path}, e_sheath, ti, 30.0, 0.7),
		e_sheath + 2.0 * ti);
}

// On the 45 degree wall: births pick frames and elements in proportion to
// the atoms they sputter, and start on the right face, at the right time,
// moving into the plasma with an energy below the cut-off
TEST_F(SputteringTable, SampleBirth)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg, table, source_options());

	// Two frames at t = 0 and 1, each standing for half the time
	EXPECT_EQ(source.frame_lo(), (std::vector<double> {0.0, 0.5}));
	EXPECT_EQ(source.frame_hi(), (std::vector<double> {0.5, 1.0}));
	EXPECT_NEAR(source.source_rate(), source.mean_total_rate(),
		1e-12 * source.source_rate());

	const std::size_t n_elem {source.size()};
	const double total {0.5 * (source.total_rate()[0]
		+ source.total_rate()[1])};
	const double lambda {4.0 * 2.014 * 183.84 / std::pow(2.014 + 183.84, 2)};
	const double m_w {183.84 * 1.661e-27};

	pcg32 rng(42, 7);
	const int n {50000};
	std::vector<int> counts(2 * n_elem, 0);
	for (int k {}; k < n; ++k)
	{
		const auto b {source.sample_birth(rng)};
		++counts[b.frame * n_elem + b.element];
		const auto& el {surface.elements()[b.element]};

		// Time in the frame's window, phi in the element's range
		EXPECT_GE(b.t, source.frame_lo()[b.frame]);
		EXPECT_LE(b.t, source.frame_hi()[b.frame]);
		EXPECT_GE(b.z, el.phi_min);
		EXPECT_LT(b.z, el.phi_max);

		// In the plasma cell, a thousandth of a cell from the face (x and
		// y are cell indices here)
		EXPECT_EQ(b.zone, 0);
		EXPECT_GE(b.x, el.i);
		EXPECT_LE(b.x, el.i + 1);
		EXPECT_GE(b.y, el.j);
		EXPECT_LE(b.y, el.j + 1);
		if (el.face == Zones::xmax) EXPECT_NEAR(b.x, el.i + 0.999, 1e-12);
		if (el.face == Zones::ymax) EXPECT_NEAR(b.y, el.j + 0.999, 1e-12);
		if (el.face == Zones::xmin) EXPECT_NEAR(b.x, el.i + 0.001, 1e-12);
		if (el.face == Zones::ymin) EXPECT_NEAR(b.y, el.j + 0.001, 1e-12);

		// Speed from the atom's energy, below the cut-off, moving into the
		// plasma side of the element's normal at its phi
		EXPECT_LE(b.e_atom, lambda * b.e_impact * (1.0 + 1e-12));
		const double v2 {b.vX * b.vX + b.vY * b.vY + b.vZ * b.vZ};
		EXPECT_NEAR(0.5 * m_w * v2 / 1.602e-19, b.e_atom,
			1e-9 * b.e_atom + 1e-12);
		const double n_x {el.n_R * std::cos(b.z)};
		const double n_y {el.n_R * bkg.get_phi_sign() * std::sin(b.z)};
		EXPECT_GE(b.vX * n_x + b.vY * n_y + b.vZ * el.n_Z, 0.0);
	}

	// Chi-square of the counts against rate x window / total
	double chi2 {};
	int bins {};
	for (int t {}; t < 2; ++t)
	for (std::size_t e {}; e < n_elem; ++e)
	{
		const double expected {n * source.rate()[t * n_elem + e] * 0.5
			/ total};
		if (expected <= 0.0)
		{
			EXPECT_EQ(counts[t * n_elem + e], 0);
			continue;
		}
		const double d {counts[t * n_elem + e] - expected};
		chi2 += d * d / expected;
		++bins;
	}
	EXPECT_LT(chi2 / (bins - 1), 1.5) << "chi2 = " << chi2 << " for "
		<< bins << " bins";
}

// On target faces, with B along Z and the flow down onto the bottom
// target: the bottom row gets n u (b . n = 1) and the right column, which
// the field runs along, nothing. Births start just above the bottom
// faces, moving up into the plasma.
TEST_F(SputteringTable, SourceOnTargets)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	Plasma p {};
	p.u = {0.0, 0.0, -1e4};
	const auto bkg {diagonal_with_plasma(p, diagonal_background(true, false,
		true))};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg, table, source_options());

	double total {};
	for (std::size_t e {}; e < source.size(); ++e)
	{
		const auto& el {surface.elements()[e]};
		const double flux {el.face == Zones::ymin ? p.n * 1e4 : 0.0};
		EXPECT_NEAR(source.flux()[e], flux, 1e-6 * p.n * 1e4);
		EXPECT_NEAR(source.rate()[e], flux * 0.02 * el.area,
			1e-6 * p.n * 1e4 * 0.02 * el.area);
		if (el.face == Zones::ymin) total += el.area;
	}
	EXPECT_NEAR(source.total_rate()[0], p.n * 1e4 * 0.02 * total,
		1e-9 * source.total_rate()[0]);

	pcg32 rng(5, 3);
	for (int n {}; n < 2000; ++n)
	{
		const auto b {source.sample_birth(rng)};
		const auto& el {surface.elements()[b.element]};
		ASSERT_EQ(el.face, Zones::ymin);
		EXPECT_NEAR(b.y, 0.001, 1e-12);
		EXPECT_GE(b.x, el.i);
		EXPECT_LE(b.x, el.i + 1);
		EXPECT_GE(b.vZ, 0.0);
	}
}

// Filling the slots from a source gives neutral particles where the source
// put them, each standing for source_rate / imp_num atoms/s
TEST_F(SputteringTable, FillSlots)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	const auto bkg {diagonal_with_plasma(Plasma {})};
	auto opts {source_options()};
	opts.set_imp_num(50);
	opts.set_imp_init_charge(3);
	const Sputtering::Source source(Sputtering::Surface {bkg}, bkg, table,
		opts);

	Slots::Slots slots(50);
	for (int i {}; i < slots.N(); ++i) slots.set_state(i, 1);
	std::vector<pcg32> rngs {};
	for (int i {}; i < omp_get_max_threads(); ++i) rngs.emplace_back(3, i);
	int rem {50};
	int alive {};
	Slots::fill_slots_cpu(slots, rem, alive, bkg, opts, rngs, &source);

	EXPECT_EQ(alive, 50);
	EXPECT_EQ(rem, 0);
	for (int i {}; i < slots.N(); ++i)
	{
		EXPECT_EQ(slots.q()[i], 0);
		EXPECT_DOUBLE_EQ(slots.weight()[i], source.source_rate() / 50);
		EXPECT_EQ(slots.zone()[i], 0);
		EXPECT_EQ(slots.xidx()[i], static_cast<int>(slots.x()[i]));
		EXPECT_EQ(slots.yidx()[i], static_cast<int>(slots.y()[i]));
	}
}

// With nothing sputtered, there's nothing to start
TEST_F(SputteringTable, SampleBirthNoSource)
{
	write(constant_table(0.0));
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Source source(Sputtering::Surface {bkg}, bkg,
		Sputtering::YieldTable {m_path}, source_options());
	pcg32 rng(1, 1);
	EXPECT_EXIT(source.sample_birth(rng),
		testing::ExitedWithCode(EXIT_FAILURE), "nothing is sputtered");
}

// An atom absorbed in a wall cell goes on the element between that wall
// cell and the cell it came from. A wall cell on the 45 degree staircase
// borders two plasma cells, so which element depends on where it came
// from. A wall cell with no element is unassigned. The time since birth
// and charge are binned, and wall faces (with no elements on them here)
// counted on their own.
TEST(SputteringDeposition, Tallies)
{
	const auto bkg {diagonal_background()};
	const Sputtering::Surface surface(bkg);
	Sputtering::Deposition dep(surface, 74);

	// Wall cell (5, 5) borders plasma cells (4, 5) (its xmin side) and
	// (5, 4) (its ymin side), in toroidal cell 1
	auto find = [&](int i, int j, Zones::Face face)
	{
		for (std::size_t e {}; e < surface.size(); ++e)
		{
			const auto& el {surface.elements()[e]};
			if (el.i == i && el.j == j && el.k == 1 && el.face == face)
				return e;
		}
		return surface.size();
	};
	const std::size_t from_left {find(4, 5, Zones::xmax)};
	const std::size_t from_below {find(5, 4, Zones::ymax)};
	ASSERT_LT(from_left, surface.size());
	ASSERT_LT(from_below, surface.size());

	dep.add_into_wall_cell(0, 5, 5, 1, 0, 4, 5, 2e-6, 3, 10.0);
	dep.add_into_wall_cell(0, 5, 5, 1, 0, 5, 4, 2e-6, 3, 20.0);
	dep.add_into_wall_cell(0, 9, 9, 1, 0, 8, 9, 5e-4, 0, 40.0);
	dep.add_at_wall_face(bkg.get_zones(), 0, Zones::ymin,
		{1.5, -0.01, 0.15}, 3e-12, 74, 80.0);

	EXPECT_DOUBLE_EQ(dep.redeposited()[from_left], 10.0);
	EXPECT_DOUBLE_EQ(dep.redeposited()[from_below], 20.0);
	EXPECT_DOUBLE_EQ(dep.unassigned(), 40.0);
	EXPECT_DOUBLE_EQ(dep.wall_face(), 80.0);
	EXPECT_DOUBLE_EQ(dep.total(), 150.0);

	// 2e-6 s is in the bin starting at 10^-5.7, 5e-4 s at 10^-3.4, and
	// shorter than 1e-10 s in the first bin
	const auto& edges {dep.lifetime_edges()};
	auto bin_of = [&](double t)
	{
		for (std::size_t b {}; b + 1 < edges.size(); ++b)
			if (edges[b] <= t && t < edges[b + 1]) return b;
		return edges.size();
	};
	EXPECT_DOUBLE_EQ(dep.lifetime()[bin_of(2e-6)], 30.0);
	EXPECT_DOUBLE_EQ(dep.lifetime()[bin_of(5e-4)], 40.0);
	EXPECT_DOUBLE_EQ(dep.lifetime()[0], 80.0);
	EXPECT_DOUBLE_EQ(dep.charge()[3], 30.0);
	EXPECT_DOUBLE_EQ(dep.charge()[0], 40.0);
	EXPECT_DOUBLE_EQ(dep.charge()[74], 80.0);

	std::ostringstream out {};
	Output::set_stream(&out);
	dep.print_summary(300.0);
	Output::set_stream(nullptr);
	EXPECT_NE(out.str().find("50% of the source"), std::string::npos)
		<< out.str();
}

// On target faces, an atom absorbed at a wall face goes on the element at
// the cell it crossed, found from its position along the face and in z
// (wrapped if it's just past the end of the periodic z range). A wall face
// with no elements, or no wall face at all, isn't on an element.
TEST(SputteringDeposition, WallFaces)
{
	const auto bkg {diagonal_background(true, false, true)};
	const Zones::Zones& zones {bkg.get_zones()};
	const Sputtering::Surface surface(bkg);
	Sputtering::Deposition dep(surface, 74);

	auto find = [&](int i, int j, int k, Zones::Face face)
	{
		for (std::size_t e {}; e < surface.size(); ++e)
		{
			const auto& el {surface.elements()[e]};
			if (el.i == i && el.j == j && el.k == k && el.face == face)
				return e;
		}
		return surface.size();
	};
	const std::size_t bottom {find(3, 0, 2, Zones::ymin)};
	const std::size_t wrapped {find(7, 0, 0, Zones::ymin)};
	const std::size_t right {find(diag_n - 1, 6, 1, Zones::xmax)};
	ASSERT_LT(bottom, surface.size());
	ASSERT_LT(wrapped, surface.size());
	ASSERT_LT(right, surface.size());

	dep.add_at_wall_face(zones, 0, Zones::ymin, {3.4, -0.01, 0.25}, 1e-6, 1,
		1.0);
	dep.add_at_wall_face(zones, 0, Zones::ymin,
		{7.2, -0.02, diag_nz * diag_dphi + 0.01}, 1e-6, 1, 2.0);
	dep.add_at_wall_face(zones, 0, Zones::xmax, {diag_n + 0.01, 6.5, 0.15},
		1e-6, 1, 4.0);
	dep.add_at_wall_face(zones, 0, Zones::ymax, {3.5, diag_n + 0.01, 0.15},
		1e-6, 1, 8.0);

	EXPECT_DOUBLE_EQ(dep.redeposited()[bottom], 1.0);
	EXPECT_DOUBLE_EQ(dep.redeposited()[wrapped], 2.0);
	EXPECT_DOUBLE_EQ(dep.redeposited()[right], 4.0);
	EXPECT_DOUBLE_EQ(dep.wall_face(), 8.0);
	EXPECT_DOUBLE_EQ(dep.total(), 15.0);
}

namespace
{
	// Slab options with a wall on one face. The faces default to
	// absorbing, so the one across from the wall isn't periodic.
	Options::Options slab_wall_options(const std::string& wall,
		const double b_angle = 0.0)
	{
		Options::Options opts {source_options()};
		opts.set_bkg_source("slab");
		opts.set_slab_ne(1e19);
		opts.set_slab_te(20.0);
		opts.set_slab_ti(20.0);
		opts.set_slab_bmag(2.0);
		opts.set_slab_tmax(1e-5);
		opts.set_slab_wall(wall);
		opts.set_slab_b_angle(b_angle);
		return opts;
	}
}

// A slab wall at y min is the 8 x 8 cell faces of that side of the 5 cm
// box: normal +Y, each 6.25 mm square, 25 cm^2 in all. It is a Cartesian
// surface, so the normal doesn't turn with z.
TEST(SlabWall, SurfaceYmin)
{
	const auto bkg {Background::read_bkg(slab_wall_options("ymin"))};
	ASSERT_EQ(bkg.get_zones().get_face(0, Zones::ymin), Zones::face_wall);
	EXPECT_TRUE(bkg.get_zones().is_cartesian(0));

	const Sputtering::Surface surface(bkg);
	EXPECT_TRUE(surface.from_wall_faces());
	ASSERT_EQ(surface.size(), 64u);
	const double side {0.05 / 8.0};
	for (const auto& e : surface.elements())
	{
		EXPECT_TRUE(e.cartesian);
		EXPECT_TRUE(e.on_wall_face());
		EXPECT_EQ(e.face, Zones::ymin);
		EXPECT_EQ(e.j, 0);
		EXPECT_NEAR(e.area, side * side, 1e-15);
		EXPECT_NEAR(e.Z_mid, -0.025, 1e-15);	// Y of the face
		EXPECT_NEAR(e.R_mid, (e.i + 0.5) * side, 1e-15);	// X
		EXPECT_NEAR(e.phi_min, -0.025 + e.k * side, 1e-15);	// Z
		for (const double z : {e.phi_min, e.phi_max})
		{
			const auto n {e.normal_xyz(z, 1.0)};
			EXPECT_NEAR(n[0], 0.0, 1e-15);
			EXPECT_NEAR(n[1], 1.0, 1e-15);
			EXPECT_NEAR(n[2], 0.0, 1e-15);
		}
	}
	EXPECT_NEAR(surface.total_area(), 0.05 * 0.05, 1e-14);
}

// At x max the normal is -X, and the surface is the y-z side
TEST(SlabWall, SurfaceXmax)
{
	const auto bkg {Background::read_bkg(slab_wall_options("xmax"))};
	const Sputtering::Surface surface(bkg);
	ASSERT_EQ(surface.size(), 64u);
	for (const auto& e : surface.elements())
	{
		EXPECT_EQ(e.face, Zones::xmax);
		EXPECT_EQ(e.i, 7);
		EXPECT_NEAR(e.R_mid, 0.05, 1e-15);
		const auto n {e.normal_xyz(0.0, 1.0)};
		EXPECT_NEAR(n[0], -1.0, 1e-15);
		EXPECT_NEAR(n[1], 0.0, 1e-15);
	}
	EXPECT_NEAR(surface.total_area(), 0.05 * 0.05, 1e-14);
}

// slab_b_angle turns B from +X toward -Y. With the wall at y min it is the
// angle between B and the wall, and the flow along B runs into the wall.
TEST(SlabWall, FieldAngle)
{
	for (const double deg : {0.0, 3.0, 30.0, 87.0, 90.0})
	{
		auto opts {slab_wall_options("ymin", deg)};
		opts.set_slab_flow(1e4);
		const auto bkg {Background::read_bkg(opts)};
		const double a {deg * S3XTest::pi / 180.0};
		for (const int t : {0, 127})
		{
			const double bX {bkg.get_bX()(0, t, 3, 4, 5)};
			const double bY {bkg.get_bY()(0, t, 3, 4, 5)};
			EXPECT_NEAR(bX, 2.0 * std::cos(a), 1e-6);
			EXPECT_NEAR(bY, -2.0 * std::sin(a), 1e-6);
			EXPECT_NEAR(bkg.get_bZ()(0, t, 3, 4, 5), 0.0, 1e-12);
			EXPECT_NEAR(bkg.get_bmag()(0, t, 3, 4, 5), 2.0, 1e-6);

			// Angle between B and the wall (normal +Y)
			EXPECT_NEAR(std::asin(std::abs(bY) / 2.0), a, 1e-6);
			EXPECT_NEAR(bkg.get_uX()(0, t, 3, 4, 5), 1e4 * std::cos(a), 1e-2);
			EXPECT_NEAR(bkg.get_uY()(0, t, 3, 4, 5), -1e4 * std::sin(a), 1e-2);
		}
	}
}

// The plasma flowing along B at angle a to the wall puts a flux n u sin a
// on it, and atoms are born just off the wall, moving away from it
TEST_F(SputteringTable, SlabWallSource)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	const double deg {10.0};
	auto opts {slab_wall_options("ymin", deg)};
	opts.set_slab_flow(1e4);
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg, table, opts);

	const double flux {1e19 * 1e4 * std::sin(deg * S3XTest::pi / 180.0)};
	for (std::size_t e {}; e < source.size(); ++e)
	{
		EXPECT_NEAR(source.flux()[e], flux, 1e-5 * flux);
		EXPECT_NEAR(source.rate()[e], flux * 0.02
			* surface.elements()[e].area, 1e-5 * flux * 0.02
			* surface.elements()[e].area);
	}
	EXPECT_NEAR(source.total_rate()[0], flux * 0.02 * 0.05 * 0.05,
		1e-5 * flux * 0.02 * 0.05 * 0.05);

	pcg32 rng(7, 1);
	const double side {0.05 / 8.0};
	for (int n {}; n < 2000; ++n)
	{
		const auto b {source.sample_birth(rng)};
		const auto& el {surface.elements()[b.element]};
		EXPECT_NEAR(b.y, -0.025 + 1e-3 * side, 1e-12);
		EXPECT_GE(b.x, el.R0 - 1e-15);
		EXPECT_LE(b.x, el.R0 + side + 1e-15);
		EXPECT_GE(b.z, el.phi_min);
		EXPECT_LE(b.z, el.phi_max);
		EXPECT_GE(b.vY, 0.0);
	}
}

// D+ impacts from the sheath model (sput_impact_opt = "sheath"): with a
// constant yield the averaged yield is exactly that, whatever the
// impacts, so the rate is the same as the formula's; the slab's uniform
// plasma is one point of the impact table; the ions hit nearer the
// normal than the field (80 degrees from it here); and each birth
// carries an ion energy and angle.
//
// The mean impact energy is the drop plus what the flux into the sheath
// carries. For a Maxwellian at Ti drifting at c_s along B, weighted by
// the speed along B, that's m c_s^2 / 2 + 2.5 Ti (the speed along B adds
// m c_s^2 / 2 + 1.5 Ti, across it Ti): with c_s^2 = (Te + Ti) e / m,
// 0.5 Te + 3 Ti on top of the floating drop. The formula has 0.5 Te +
// 2 Ti, so the sheath model's is Ti more (only ions moving toward the
// wall are kept, which changes it little at Ti = Te).
TEST_F(SputteringTable, SheathImpacts)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	auto opts {slab_wall_options("ymin", 10.0)};
	opts.set_slab_flow(1e4);
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source formula(surface, bkg, table, opts);
	const Sputtering::Source sheath(surface, bkg, table, opts,
		Sheath::Model::brooks);

	EXPECT_EQ(formula.impacts(), nullptr);
	ASSERT_NE(sheath.impacts(), nullptr);
	EXPECT_EQ(sheath.impacts()->size(), 1u);
	EXPECT_TRUE(sheath.impacts()->built());
	for (std::size_t e {}; e < sheath.size(); ++e)
	{
		EXPECT_NEAR(sheath.yield()[e], 0.02, 1e-12);
		EXPECT_NEAR(sheath.rate()[e], formula.rate()[e],
			1e-12 * formula.rate()[e]);
		EXPECT_LT(sheath.impact_angle()[e], 70.0);
		EXPECT_GT(sheath.impact_angle()[e], 5.0);
		EXPECT_NEAR(formula.impact_angle()[e], 60.0, 1e-12);
		// The formula's is the drop + 0.5 Te + 2 Ti
		const double expected {formula.energy()[e] + 20.0};
		EXPECT_NEAR(sheath.energy()[e], expected, 0.03 * expected);
	}
	EXPECT_NEAR(sheath.source_rate(), formula.source_rate(),
		1e-12 * formula.source_rate());

	// The histograms of the ions hitting the wall add up to the ion flux
	// onto it, and weighted by the yield to the source. Only with the
	// sheath model.
	EXPECT_TRUE(formula.ion_energy().empty());
	auto sum = [](const std::vector<double>& v)
	{
		double total {};
		for (const double x : v) total += x;
		return total;
	};
	const double ions {sheath.source_rate() / 0.02};
	EXPECT_EQ(sheath.ion_energy_edges().size(),
		sheath.ion_energy().size() + 1);
	EXPECT_EQ(sheath.ion_angle().size(), 90u);
	EXPECT_NEAR(sum(sheath.ion_energy()), ions, 1e-9 * ions);
	EXPECT_NEAR(sum(sheath.ion_angle()), ions, 1e-9 * ions);
	EXPECT_NEAR(sum(sheath.sputtering_ion_energy()), sheath.source_rate(),
		1e-9 * sheath.source_rate());
	EXPECT_NEAR(sum(sheath.sputtering_ion_angle()), sheath.source_rate(),
		1e-9 * sheath.source_rate());

	pcg32 rng(5, 1);
	for (int n {}; n < 200; ++n)
	{
		const auto b {sheath.sample_birth(rng)};
		EXPECT_GT(b.e_impact, 0.0);
		EXPECT_GE(b.a_impact, 0.0);
		EXPECT_LE(b.a_impact, 90.0);
		const auto f {formula.sample_birth(rng)};
		EXPECT_EQ(f.a_impact, 60.0);
	}
}

// With a yield that only the fast ions get (a step at 1.2 times the
// formula's mean energy), the sheath model's yield is the flux-weighted
// share of its samples above the step, and the ions picked for births
// are all above it
TEST_F(SputteringTable, SheathImpactsStep)
{
	auto opts {slab_wall_options("ymin", 10.0)};
	opts.set_slab_flow(1e4);
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const double e0 {1.2 * (Sputtering::sheath_energy(20.0, 20.0, 5.4858e-4,
		2.014, 1) + 40.0)};
	write(step_table(e0, 0.5));
	const Sputtering::YieldTable table(m_path);
	const Sputtering::Source sheath(surface, bkg, table, opts,
		Sheath::Model::brooks);
	ASSERT_NE(sheath.impacts(), nullptr);
	double above {};
	for (const auto& s : sheath.impacts()->samples(0))
		if (s.energy * 20.0 > e0) above += s.weight;
	ASSERT_GT(above, 0.0);
	EXPECT_NEAR(sheath.yield()[0], 0.5 * above, 1e-9);

	pcg32 rng(9, 1);
	for (int n {}; n < 200; ++n)
		EXPECT_GT(sheath.sample_birth(rng).e_impact, e0);
}

// An atom absorbed at the slab wall lands on the element under it
TEST(SlabWall, Deposition)
{
	const auto bkg {Background::read_bkg(slab_wall_options("ymin"))};
	const Sputtering::Surface surface(bkg);
	Sputtering::Deposition dep(surface, 74);
	const double side {0.05 / 8.0};
	const std::array<double, 3> pos {2.5 * side, -0.0251,
		-0.025 + 6.5 * side};
	dep.add_at_wall_face(bkg.get_zones(), 0, Zones::ymin, pos, 1e-6, 3,
		2.0);
	double total {};
	for (std::size_t e {}; e < surface.size(); ++e)
	{
		const auto& el {surface.elements()[e]};
		const double expected {el.i == 2 && el.k == 6 ? 2.0 : 0.0};
		EXPECT_DOUBLE_EQ(dep.redeposited()[e], expected);
		total += dep.redeposited()[e];
	}
	EXPECT_DOUBLE_EQ(total, 2.0);
	EXPECT_DOUBLE_EQ(dep.wall_face(), 0.0);
}

// What the slab won't do with a wall or a turned field
TEST(SlabWall, Checks)
{
	auto periodic {slab_wall_options("ymin")};
	periodic.set_max_ybound_type("periodic");
	EXPECT_EXIT(Background::read_bkg(periodic),
		testing::ExitedWithCode(EXIT_FAILURE), "can't be periodic");

	auto bent {slab_wall_options("ymin")};
	bent.set_slab_major_radius(1.0);
	EXPECT_EXIT(Background::read_bkg(bent),
		testing::ExitedWithCode(EXIT_FAILURE), "straight slab");

	auto e_field {slab_wall_options("ymin", 10.0)};
	e_field.set_slab_efield_y(100.0);
	EXPECT_EXIT(Background::read_bkg(e_field),
		testing::ExitedWithCode(EXIT_FAILURE), "slab_b_angle");

	auto too_far {slab_wall_options("ymin", 91.0)};
	EXPECT_EXIT(Background::read_bkg(too_far),
		testing::ExitedWithCode(EXIT_FAILURE), "-90 to 90");

	// Without a wall the slab has no surface to sputter
	EXPECT_EXIT(Sputtering::Surface {Background::read_bkg(
		slab_wall_options("none"))}, testing::ExitedWithCode(EXIT_FAILURE),
		"slab_wall");

	// The slab's wall is set by slab_wall, not by a "wall" bound type
	auto bound_wall {slab_wall_options("none")};
	bound_wall.set_min_zbound_type("wall");
	EXPECT_EXIT(Background::read_bkg(bound_wall),
		testing::ExitedWithCode(EXIT_FAILURE), "set with slab_wall");
}

// "wall" is a value of every face's *bound_type, with its own control
// integer, which face_from_bound_type turns into a wall face
TEST(WallBoundType, Option)
{
	Options::Options opts {};
	opts.set_min_xbound_type("wall");
	opts.set_max_ybound_type("wall");
	opts.set_min_zbound_type("wall");
	opts.set_max_zbound_type("wall");
	EXPECT_EQ(opts.min_xbound_type(), "wall");
	EXPECT_EQ(opts.min_xbound_type_int(), 4);
	EXPECT_EQ(opts.max_ybound_type_int(), 4);
	EXPECT_EQ(opts.min_zbound_type_int(), 4);
	EXPECT_EQ(opts.max_zbound_type_int(), 4);
	EXPECT_EQ(Zones::face_from_bound_type(opts.max_zbound_type_int(), 0),
		Zones::face_wall);
}

// On the straight slab B = (cos a, -sin a, 0): it crosses the x faces
// with |b . n| = cos a and the y faces with sin a, and runs along the z
// faces, on every cell of each face
TEST(WallBoundType, FieldLineCrossing)
{
	for (const double angle : {0.0, 30.0, -60.0})
	{
		const auto bkg {Background::read_bkg(slab_wall_options("none",
			angle))};
		const auto c {Background::field_line_crossing(bkg, 0)};
		const double a {angle * Constants::pi / 180.0};
		const std::array<double, Zones::num_faces> expected {
			std::cos(a), std::cos(a), std::abs(std::sin(a)),
			std::abs(std::sin(a)), 0.0, 0.0};
		for (int f {}; f < Zones::num_faces; ++f)
		{
			ASSERT_TRUE(c[f].any) << "face " << f;
			EXPECT_NEAR(c[f].min_bn, expected[f], 1e-12) << "face " << f;
			EXPECT_NEAR(c[f].max_bn, expected[f], 1e-12) << "face " << f;
		}
	}
}

// A wall the field runs along can't be reached by the plasma, so
// check_wall_faces stops the run; one the field crosses is accepted. The
// slab's ymin wall is along B at slab_b_angle = 0 and crossed at 30 deg.
TEST(WallBoundType, CheckWallFaces)
{
	EXPECT_EXIT(Background::check_wall_faces(Background::read_bkg(
		slab_wall_options("ymin"))), testing::ExitedWithCode(EXIT_FAILURE),
		"runs along the y min face");
	Background::check_wall_faces(Background::read_bkg(
		slab_wall_options("ymin", 30.0)));
}

// A return is prompt if it comes by prompt_by, and is tallied by element
// and charge as well as with the rest. One that never ionized (prompt_by
// below 0) or came later isn't.
TEST(SlabWall, PromptTally)
{
	const auto bkg {Background::read_bkg(slab_wall_options("ymin"))};
	const Sputtering::Surface surface(bkg);
	Sputtering::Deposition dep(surface, 74);
	const double side {0.05 / 8.0};
	const std::array<double, 3> pos {0.5 * side, -0.0251, -0.025
		+ 0.5 * side};
	const auto& zones {bkg.get_zones()};
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 1e-6, 1, 1.0, 2e-6);
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 2e-6, 2, 2.0, 2e-6);
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 3e-6, 1, 4.0, 2e-6);
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 1e-6, 0, 8.0, -1.0);
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 1e-6, 1, 16.0);

	EXPECT_DOUBLE_EQ(dep.total(), 31.0);
	EXPECT_DOUBLE_EQ(dep.prompt_total(), 3.0);
	EXPECT_DOUBLE_EQ(dep.prompt_charge()[1], 1.0);
	EXPECT_DOUBLE_EQ(dep.prompt_charge()[2], 2.0);
	double on_elements {};
	for (std::size_t e {}; e < surface.size(); ++e)
	{
		const auto& el {surface.elements()[e]};
		const bool here {el.i == 0 && el.k == 0};
		EXPECT_DOUBLE_EQ(dep.prompt()[e], here ? 3.0 : 0.0);
		on_elements += dep.prompt()[e];
	}
	EXPECT_DOUBLE_EQ(on_elements, 3.0);
}

// The sheath field on a toroidal background, in front of the 45 degree
// staircase wall: B along Z is 45 degrees from the wall's normal
// (-1, -1) / sqrt(2) in (R, Z). In plasma cell (6, 3) the particle is 0.8
// of the way to the cell's xmax face, so 0.2 cell widths (2 mm) in R from
// it, 2 mm / sqrt(2) along the normal, nearer than the ymax face. The
// field is along the normal turned to the particle's toroidal angle.
TEST(SheathField, DiagonalWall)
{
	const auto bkg {diagonal_with_plasma(Plasma {})};
	const Sputtering::Surface surface(bkg);
	const Sheath::Sheath sheath(surface, bkg, Sheath::Model::brooks);
	ASSERT_EQ(sheath.size(), surface.size());

	const double phi {0.13};
	const std::array<double, 3> pos {6.8, 3.5, phi};
	std::size_t e {};
	double d {};
	ASSERT_TRUE(sheath.distance(0, 6, 3, 1, pos, e, d));
	const auto& el {surface.elements()[e]};
	EXPECT_EQ(el.face, Zones::xmax);
	EXPECT_EQ(el.i, 6);
	EXPECT_EQ(el.j, 3);
	EXPECT_NEAR(d, 0.002 / std::sqrt(2.0), 1e-12);

	const auto& p {sheath.params(0, e)};
	EXPECT_NEAR(p.theta, S3XTest::pi / 4.0, 1e-9);
	const double en {Sheath::field(p, Sheath::Model::brooks, d)};
	ASSERT_LT(en, 0.0);
	const auto E {sheath.field_at(0, 0, 6, 3, 1, pos)};
	const auto n {el.normal_xyz(phi, bkg.get_phi_sign())};
	for (int c {}; c < 3; ++c) EXPECT_NEAR(E[c], en * n[c], 1e-9 * -en);

	// Pulling toward the wall, up and out in R
	EXPECT_GT(E[0] * std::cos(phi) + E[1] * std::sin(phi), 0.0);
	EXPECT_GT(E[2], 0.0);

	// A cell away from the wall has no field
	const auto none {sheath.field_at(0, 0, 6, 1, 1, {6.5, 1.5, phi})};
	for (const double c : none) EXPECT_DOUBLE_EQ(c, 0.0);
}

// Impact tallies on the slab wall at y min (normal +Y): a particle coming
// straight in is at 0 degrees, one coming in at 45 degrees is at 45, and
// one at 60 degrees from the normal at 60. The energies are 0.5 m v^2,
// and the mean time since birth is weighted by rate.
TEST(SlabWall, ImpactTally)
{
	const auto bkg {Background::read_bkg(slab_wall_options("ymin"))};
	const Sputtering::Surface surface(bkg);
	Sputtering::Deposition dep(surface, 74);
	const double side {0.05 / 8.0};
	const std::array<double, 3> pos {0.5 * side, -0.0251, -0.025
		+ 0.5 * side};
	const auto& zones {bkg.get_zones()};
	const double mass {183.84 * 1.661e-27};
	const double v {1e4};
	const double energy {0.5 * mass * v * v / 1.602e-19};
	const double s {std::sqrt(0.5)};
	const Sputtering::Impact straight {{0.0, -v, 0.0}, mass};
	const Sputtering::Impact oblique {{v * s, -v * s, 0.0}, mass};
	const Sputtering::Impact steep {{0.0, -0.5 * v, v * std::sqrt(0.75)},
		mass};
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 1e-6, 1, 1.0, -1.0,
		&straight);
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 2e-6, 1, 2.0, -1.0,
		&oblique);
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 4e-6, 1, 1.0, -1.0,
		&steep);

	// Without an Impact, only the time since birth counts
	dep.add_at_wall_face(zones, 0, Zones::ymin, pos, 0.0, 1, 4.0);

	EXPECT_NEAR(dep.mean_energy(), energy, 1e-9 * energy);
	EXPECT_NEAR(dep.mean_angle(), (0.0 + 2.0 * 45.0 + 60.0) / 4.0, 1e-9);
	EXPECT_NEAR(dep.mean_lifetime(), (1e-6 + 4e-6 + 4e-6) / 8.0, 1e-18);
	EXPECT_DOUBLE_EQ(dep.impact_angle()[0], 1.0);
	EXPECT_DOUBLE_EQ(dep.impact_angle()[44] + dep.impact_angle()[45], 2.0);
	EXPECT_DOUBLE_EQ(dep.impact_angle()[59] + dep.impact_angle()[60], 1.0);
	double in_bins {};
	for (const double r : dep.impact_energy()) in_bins += r;
	EXPECT_DOUBLE_EQ(in_bins, 4.0);
	const auto& edges {dep.energy_edges()};
	for (std::size_t b {}; b < dep.impact_energy().size(); ++b)
	{
		const bool here {edges[b] <= energy && energy < edges[b + 1]};
		EXPECT_DOUBLE_EQ(dep.impact_energy()[b], here ? 4.0 : 0.0);
	}
	double on_elements {};
	for (const double r : dep.element_energy()) on_elements += r;
	EXPECT_NEAR(on_elements, 4.0 * energy, 1e-9 * energy);
}

// Roulette keeps weights at or above the minimum, and below it keeps the
// expected weight: the particle carries on with the minimum or ends
TEST(SelfSputtering, Roulette)
{
	EXPECT_DOUBLE_EQ(Sputtering::roulette(2.0, 1.0, 0.99), 2.0);
	EXPECT_DOUBLE_EQ(Sputtering::roulette(1.0, 1.0, 0.99), 1.0);
	EXPECT_DOUBLE_EQ(Sputtering::roulette(0.0, 1.0, 0.0), 0.0);
	EXPECT_DOUBLE_EQ(Sputtering::roulette(0.3, 0.0, 0.99), 0.3);
	EXPECT_DOUBLE_EQ(Sputtering::roulette(0.3, 1.0, 0.29), 1.0);
	EXPECT_DOUBLE_EQ(Sputtering::roulette(0.3, 1.0, 0.31), 0.0);

	pcg32 rng(11, 3);
	const int n {1000000};
	const double w {0.3};
	double sum {};
	for (int k {}; k < n; ++k)
	{
		const double out {Sputtering::roulette(w, 1.0, rng.next_double())};
		ASSERT_TRUE(out == 0.0 || out == 1.0);
		sum += out;
	}
	// Binomial: standard error sqrt(w (1 - w) / n)
	EXPECT_NEAR(sum / n, w, 4.0 * std::sqrt(w * (1.0 - w) / n));
}

// The impact energy and angle: from the velocity alone for a neutral or
// with the sheath field on (phi_wall = 0), and with q phi_wall added to
// the motion along the normal for an ion without it
TEST(SelfSputtering, Impact)
{
	const double mass {183.84 * Constants::amu_to_kg};
	const double ev {Constants::ev_to_j};
	const double v {1e4};
	const double ke {0.5 * mass * v * v / ev};
	const std::array<double, 3> n {0.0, 1.0, 0.0};
	const double s {std::sqrt(0.5)};
	const std::array<double, 3> oblique {v * s, -v * s, 0.0};

	const auto neutral {Sputtering::self_impact(oblique, mass, n, 0, 50.0)};
	EXPECT_NEAR(neutral.energy, ke, 1e-9 * ke);
	EXPECT_NEAR(neutral.angle, 45.0, 1e-9);

	const auto on {Sputtering::self_impact(oblique, mass, n, 2, 0.0)};
	EXPECT_NEAR(on.energy, ke, 1e-9 * ke);
	EXPECT_NEAR(on.angle, 45.0, 1e-9);

	const auto off {Sputtering::self_impact(oblique, mass, n, 2, 50.0)};
	EXPECT_NEAR(off.energy, ke + 100.0, 1e-9 * (ke + 100.0));
	const double v_n {std::sqrt(0.5 * v * v + 2.0 * 2.0 * 50.0 * ev
		/ mass)};
	EXPECT_NEAR(off.angle, std::atan2(v * s, v_n) * 180.0 / S3XTest::pi,
		1e-9);

	// Moving away from the wall: its speed along the normal still counts
	const auto away {Sputtering::self_impact({v * s, v * s, 0.0}, mass, n,
		2, 50.0)};
	EXPECT_NEAR(away.energy, off.energy, 1e-9 * off.energy);
	EXPECT_NEAR(away.angle, off.angle, 1e-9);
}

namespace
{
	// A slab with a wall at y min, B at 10 degrees to it and a flow onto
	// it, its D+ source from a constant yield, and the self-sputtering
	// options
	Options::Options self_options()
	{
		auto opts {slab_wall_options("ymin", 10.0)};
		opts.set_slab_flow(1e4);
		opts.set_imp_num(100);
		opts.set_sput_self("on");
		opts.set_sput_self_min_weight(0.1);
		opts.set_sput_self_max_gen(3);
		return opts;
	}

	// A W on W table with a constant yield from 1 eV
	Table self_table(const double y)
	{
		Table t {constant_table(y)};
		t.projectile_Z = 74.0;
		t.projectile_mass_amu = 183.84;
		return t;
	}
}

// A W ion landing on the slab wall without the sheath field: its impact
// energy gets the element's floating drop, its weight becomes w Y, and it
// carries on as a neutral atom just inside the plasma cell where it hit,
// moving into the plasma no faster than Lambda E (Lambda = 1 for W on W)
// allows. The tallies get w Y.
TEST_F(SputteringTable, SelfRebirth)
{
	write(constant_table(0.02));
	write(self_table(0.5), m_self_path);
	const auto opts {self_options()};
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, false);
	const double w0 {source.source_rate() / 100.0};
	EXPECT_NEAR(self.min_weight(), 0.1 * w0, 1e-12 * w0);

	const double side {0.05 / 8.0};
	const std::array<double, 3> pos {2.3 * side, -0.0251, -0.025
		+ 5.6 * side};
	std::size_t e {surface.size()};
	for (std::size_t k {}; k < surface.size(); ++k)
	{
		const auto& el {surface.elements()[k]};
		if (el.i == 2 && el.k == 5) e = k;
	}
	ASSERT_LT(e, surface.size());

	const double mass {183.84 * Constants::amu_to_kg};
	const double ev {Constants::ev_to_j};
	const double v {1e4};
	const Sputtering::Impact impact {{0.0, -v, 0.0}, mass};
	const double drop {source.phi_wall()[e]};
	// The floating drop for D at Ti = Te: 2.84 Te
	EXPECT_NEAR(drop / 20.0, -0.5 * std::log(2.0 * S3XTest::pi
		* bkg.get_elec_mass_amu() / bkg.get_ion_mass_amu() * 2.0), 1e-9);
	const double energy {0.5 * mass * v * v / ev + 3.0 * drop};

	pcg32 rng(5, 2);
	const double y_cell {-0.025 + 1e-3 * side};
	for (int n {}; n < 200; ++n)
	{
		const auto r {self.rebirth(e, 0, pos, impact, 3, w0, 0, rng)};
		ASSERT_TRUE(r.alive);
		EXPECT_FALSE(r.avalanche);
		EXPECT_DOUBLE_EQ(r.weight, 0.5 * w0);
		EXPECT_EQ(r.zone, 0);
		EXPECT_NEAR(r.x, pos[0], 1e-15);
		EXPECT_NEAR(r.y, y_cell, 1e-12);
		EXPECT_NEAR(r.z, pos[2], 1e-15);
		EXPECT_EQ(r.i, 2);
		EXPECT_EQ(r.k, 5);
		EXPECT_GT(r.vY, 0.0);
		const double e_atom {0.5 * mass * (r.vX * r.vX + r.vY * r.vY
			+ r.vZ * r.vZ) / ev};
		EXPECT_LE(e_atom, energy * (1.0 + 1e-9));
	}
	EXPECT_NEAR(self.mean_energy(), energy, 1e-9 * energy);
	EXPECT_NEAR(self.mean_angle(), 0.0, 1e-9);
	EXPECT_NEAR(self.self_sputtered()[e], 200 * 0.5 * w0, 1e-9 * w0);
	EXPECT_NEAR(self.self_total(), 200 * 0.5 * w0, 1e-9 * w0);
	EXPECT_NEAR(self.generation_weight()[1], 200 * 0.5 * w0, 1e-9 * w0);
	EXPECT_NEAR(self.generation_landed()[0], 200 * w0, 1e-9 * w0);
	EXPECT_NEAR(self.mean_yield(), 0.5, 1e-12);

	// With the sheath field on, the velocity alone
	Sputtering::SelfSource with(source, Sputtering::YieldTable {m_self_path},
		opts, true);
	with.rebirth(e, 0, pos, impact, 3, w0, 0, rng);
	EXPECT_NEAR(with.mean_energy(), 0.5 * mass * v * v / ev, 1e-6);

	// A neutral below the table's lowest energy (1 eV) sputters nothing
	const Sputtering::Impact slow {{0.0, -100.0, 0.0}, mass};
	const auto none {with.rebirth(e, 0, pos, slow, 0, w0, 0, rng)};
	EXPECT_FALSE(none.alive);
	EXPECT_EQ(with.num_below_threshold(), 1);

	// Past sput_self_max_gen (3), the chain ends as an avalanche
	const auto last {self.rebirth(e, 0, pos, impact, 3, w0, 2, rng)};
	EXPECT_TRUE(last.alive);
	const auto over {self.rebirth(e, 0, pos, impact, 3, w0, 3, rng)};
	EXPECT_FALSE(over.alive);
	EXPECT_TRUE(over.avalanche);
}

// With wall regions only the part of an element made of the impurity
// sputters it: a W ion landing on cell 2, which the region 0.015 < X <
// 0.035 covers 0.6 of, carries on with weight 0.6 w Y, and one landing on
// cell 7, outside the region, ends there. Neither is counted below the
// threshold, since the table's yield is above 0 for both.
TEST_F(SputteringTable, SelfRebirthCoverage)
{
	write(constant_table(0.02));
	write(self_table(0.5), m_self_path);
	const auto opts {self_options()};
	const auto bkg {Background::read_bkg(opts)};
	Sputtering::Surface surface(bkg);
	const std::string regions {m_self_path + ".regions"};
	std::ofstream(regions) << "region\n0.015 -0.03\n0.035 -0.03\n"
		"0.035 -0.02\n0.015 -0.02\nend\n";
	surface.set_regions(WallRegions::Regions(regions));
	std::filesystem::remove(regions);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, false);
	const double w0 {source.source_rate() / 100.0};

	auto element = [&](const int i)
	{
		for (std::size_t k {}; k < surface.size(); ++k)
		{
			const auto& el {surface.elements()[k]};
			if (el.i == i && el.k == 5) return k;
		}
		return surface.size();
	};
	const std::size_t e2 {element(2)};
	const std::size_t e7 {element(7)};
	ASSERT_LT(e2, surface.size());
	ASSERT_LT(e7, surface.size());
	EXPECT_NEAR(surface.coverage()[e2], 0.6, 1e-12);
	EXPECT_EQ(surface.coverage()[e7], 0.0);

	const double side {0.05 / 8.0};
	const double mass {183.84 * Constants::amu_to_kg};
	const Sputtering::Impact impact {{0.0, -1e4, 0.0}, mass};
	pcg32 rng(5, 2);
	for (int n {}; n < 50; ++n)
	{
		const std::array<double, 3> at2 {2.3 * side, -0.0251, -0.025
			+ 5.6 * side};
		const auto r {self.rebirth(e2, 0, at2, impact, 3, w0, 0, rng)};
		ASSERT_TRUE(r.alive);
		EXPECT_NEAR(r.weight, 0.6 * 0.5 * w0, 1e-12 * w0);

		const std::array<double, 3> at7 {7.3 * side, -0.0251, -0.025
			+ 5.6 * side};
		EXPECT_FALSE(self.rebirth(e7, 0, at7, impact, 3, w0, 0, rng).alive);
	}
	EXPECT_NEAR(self.self_sputtered()[e2], 50 * 0.3 * w0, 1e-9 * w0);
	EXPECT_EQ(self.self_sputtered()[e7], 0.0);
	EXPECT_NEAR(self.self_total(), 50 * 0.3 * w0, 1e-9 * w0);
	EXPECT_NEAR(self.generation_landed()[0], 100 * w0, 1e-9 * w0);
	EXPECT_EQ(self.num_below_threshold(), 0);
	EXPECT_EQ(self.roulette_lost(), 0.0);
}

// Light particles play roulette: they carry on with the minimum weight
// or end, keeping the expected weight, and what's lost is tallied
TEST_F(SputteringTable, SelfRoulette)
{
	write(constant_table(0.02));
	write(self_table(0.5), m_self_path);
	const auto opts {self_options()};
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, true);
	const double w_min {self.min_weight()};
	const double w {0.1 * w_min};	// w Y = 0.05 w_min
	const Sputtering::Impact impact {{0.0, -1e4, 0.0}, 183.84
		* Constants::amu_to_kg};
	const double side {0.05 / 8.0};
	pcg32 rng(9, 4);
	const int n {20000};
	int alive {};
	for (int k {}; k < n; ++k)
	{
		const auto r {self.rebirth(0, 0, {0.5 * side, -0.0251, -0.025
			+ 0.5 * side}, impact, 1, w, 0, rng)};
		if (r.alive)
		{
			EXPECT_DOUBLE_EQ(r.weight, w_min);
			++alive;
		}
	}
	const double p {0.05};
	EXPECT_NEAR(static_cast<double>(alive) / n, p, 4.0 * std::sqrt(p
		* (1.0 - p) / n));
	EXPECT_NEAR(self.generation_weight()[1], alive * w_min, 1e-9 * n * w);
	EXPECT_NEAR(self.roulette_lost(), (n - alive) * 0.5 * w, 1e-9 * n * w);
	EXPECT_NEAR(self.self_total(), n * 0.5 * w, 1e-9 * n * w);
}

// The self-sputtering table has to be the impurity on the D+ table's wall
namespace
{
	// A W on W table with a constant yield y and reflection coefficient r
	// from 1 eV, every point storing the same two reflected atoms: half
	// the impact energy at cos 0.6 from the normal, azimuth 0 (forward),
	// and a quarter of it at cos 0.8, azimuth 90
	Table reflect_table(const double y, const double r)
	{
		Table t {self_table(y)};
		t.reflection = true;
		const std::size_t points {t.energy.size() * t.angle.size()};
		t.refl.assign(points, r);
		t.num.assign(points, 2);
		t.atoms.assign(points * t.n_r * 3, 0.0f);
		for (std::size_t p {}; p < points; ++p)
		{
			float* a {&t.atoms[p * t.n_r * 3]};
			a[0] = 0.5f;
			a[1] = 0.6f;
			a[2] = 0.0f;
			a[3] = 0.25f;
			a[4] = 0.8f;
			a[5] = 90.0f;
		}
		return t;
	}

	// The element at (i = 2, k = 5) on the slab's y min wall
	std::size_t slab_element(const Sputtering::Surface& surface)
	{
		for (std::size_t k {}; k < surface.size(); ++k)
		{
			const auto& el {surface.elements()[k]};
			if (el.i == 2 && el.k == 5) return k;
		}
		return surface.size();
	}
}

// With reflection and self-sputtering on, a landing of weight w carries
// on with w (R + Y), as a reflected atom R / (R + Y) of the time. The
// tallies get their expected values: w R reflected (and taken back off
// the redeposited rate), w Y self-sputtered. A reflected atom is one of
// the table's, its energy that atom's share of the impact energy, its
// direction from that atom's angle and azimuth about the wall's normal
// (+y), measured from the impact velocity's part along the wall (+x).
TEST_F(SputteringTable, ReflectRebirth)
{
	write(constant_table(0.02));
	write(reflect_table(0.5, 0.25), m_self_path);
	auto opts {self_options()};
	opts.set_sput_reflect("on");
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::Deposition dep(surface, 74);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, true);
	dep.set_self(&self);
	EXPECT_TRUE(self.self_on());
	EXPECT_TRUE(self.reflect_on());
	const double w0 {source.source_rate() / 100.0};

	const double side {0.05 / 8.0};
	const std::array<double, 3> pos {2.3 * side, -0.0251, -0.025
		+ 5.6 * side};
	const std::size_t e {slab_element(surface)};
	ASSERT_LT(e, surface.size());

	// 60 degrees from the normal, moving along +x
	const double mass {183.84 * Constants::amu_to_kg};
	const double v {2e4};
	const Sputtering::Impact impact {{v * std::sqrt(0.75), -0.5 * v, 0.0},
		mass};
	const double energy {0.5 * mass * v * v / Constants::ev_to_j};

	pcg32 rng(7, 3);
	constexpr int n {6000};
	int reflected {};
	double carried_refl {};
	double energy_sum {};
	for (int k {}; k < n; ++k)
	{
		const auto r {self.rebirth(e, 0, pos, impact, 2, w0, 0, rng, 0)};
		ASSERT_TRUE(r.alive);
		EXPECT_FALSE(r.avalanche);
		EXPECT_FALSE(r.reflect_limit);
		EXPECT_DOUBLE_EQ(r.weight, 0.75 * w0);
		if (!r.reflected) continue;
		++reflected;
		carried_refl += r.weight;

		// One of the two stored atoms, by its energy
		const double speed2 {r.vX * r.vX + r.vY * r.vY + r.vZ * r.vZ};
		const double e_atom {0.5 * mass * speed2 / Constants::ev_to_j};
		energy_sum += r.weight * e_atom;
		const double speed {std::sqrt(speed2)};
		const double d[3] {r.vX / speed, r.vY / speed, r.vZ / speed};
		if (std::abs(e_atom / energy - 0.5) < 1e-9)
		{
			EXPECT_NEAR(d[1], 0.6f, 1e-7);
			EXPECT_NEAR(d[0], std::sqrt(1.0 - 0.6f * 0.6f), 1e-7);
			EXPECT_NEAR(d[2], 0.0, 1e-12);
		}
		else
		{
			EXPECT_NEAR(e_atom / energy, 0.25, 1e-9);
			EXPECT_NEAR(d[1], 0.8f, 1e-7);
			EXPECT_NEAR(d[0], 0.0, 1e-7);
			EXPECT_NEAR(std::abs(d[2]), std::sqrt(1.0 - 0.8f * 0.8f), 1e-7);
		}
	}

	// A third reflected, within 4 sigma
	const double sigma {std::sqrt(n * (1.0 / 3.0) * (2.0 / 3.0))};
	EXPECT_NEAR(reflected, n / 3.0, 4.0 * sigma);

	EXPECT_NEAR(self.reflected()[e], n * 0.25 * w0, 1e-9 * n * w0);
	EXPECT_NEAR(self.reflected_total(), n * 0.25 * w0, 1e-9 * n * w0);
	EXPECT_NEAR(self.mean_reflection(), 0.25, 1e-12);
	EXPECT_NEAR(self.self_total(), n * 0.5 * w0, 1e-9 * n * w0);
	EXPECT_NEAR(dep.redeposited()[e], -n * 0.25 * w0, 1e-9 * n * w0);
	EXPECT_EQ(dep.prompt()[e], 0.0);
	EXPECT_NEAR(self.reflected_carried(), carried_refl, 1e-9 * n * w0);
	EXPECT_NEAR(self.reflected_mean_energy(), energy_sum / carried_refl,
		1e-9 * energy);
	EXPECT_NEAR(self.generation_weight()[1], (n - reflected) * 0.75 * w0,
		1e-9 * n * w0);
	EXPECT_NEAR(self.generation_landed()[0], n * w0, 1e-9 * n * w0);
	// By reflection count: all landed unreflected, the reflected ones
	// carried on as reflected once
	ASSERT_EQ(self.reflection_weight().size(), 1001u);
	EXPECT_NEAR(self.reflection_landed()[0], n * w0, 1e-9 * n * w0);
	EXPECT_NEAR(self.reflection_weight()[1], carried_refl, 1e-9 * n * w0);
	EXPECT_EQ(self.reflection_weight()[0], 0.0);
	EXPECT_EQ(self.reflection_weight()[2], 0.0);

	// A prompt return has the reflected part taken off the prompt rate
	// too; a later one doesn't
	self.rebirth(e, 0, pos, impact, 2, w0, 0, rng, 0, 1e-6, 2e-6);
	EXPECT_NEAR(dep.prompt()[e], -0.25 * w0, 1e-12 * w0);
	self.rebirth(e, 0, pos, impact, 2, w0, 0, rng, 0, 3e-6, 2e-6);
	EXPECT_NEAR(dep.prompt()[e], -0.25 * w0, 1e-12 * w0);
}

// With reflection on and self-sputtering off, Y is 0: every particle
// that carries on is reflected, with weight w R, and its generation stays
// the same. Past sput_reflect_max it ends with reflect_limit set.
TEST_F(SputteringTable, ReflectOnly)
{
	write(constant_table(0.02));
	write(reflect_table(0.5, 0.25), m_self_path);
	auto opts {self_options()};
	opts.set_sput_self("off");
	opts.set_sput_reflect("on");
	opts.set_sput_reflect_max(3);
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::Deposition dep(surface, 74);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, true);
	dep.set_self(&self);
	EXPECT_FALSE(self.self_on());
	const double w0 {source.source_rate() / 100.0};

	const double side {0.05 / 8.0};
	const std::array<double, 3> pos {2.3 * side, -0.0251, -0.025
		+ 5.6 * side};
	const std::size_t e {slab_element(surface)};
	const Sputtering::Impact impact {{0.0, -2e4, 0.0},
		183.84 * Constants::amu_to_kg};

	pcg32 rng(9, 1);
	for (int k {}; k < 100; ++k)
	{
		const auto r {self.rebirth(e, 0, pos, impact, 2, w0, 0, rng, 2)};
		ASSERT_TRUE(r.alive);
		EXPECT_TRUE(r.reflected);
		EXPECT_DOUBLE_EQ(r.weight, 0.25 * w0);
		// Normal incidence: the direction is still at the atom's angle
		const double speed {std::sqrt(r.vX * r.vX + r.vY * r.vY
			+ r.vZ * r.vZ)};
		EXPECT_TRUE(std::abs(r.vY / speed - 0.6f) < 1e-7
			|| std::abs(r.vY / speed - 0.8f) < 1e-7);
	}
	EXPECT_EQ(self.self_total(), 0.0);
	EXPECT_EQ(self.num_below_threshold(), 0);
	EXPECT_EQ(self.generation_weight()[1], 0.0);
	EXPECT_NEAR(self.reflected_total(), 100 * 0.25 * w0, 1e-9 * w0);

	const auto over {self.rebirth(e, 0, pos, impact, 2, w0, 0, rng, 3)};
	EXPECT_FALSE(over.alive);
	EXPECT_TRUE(over.reflect_limit);
}

// On the boundary, a particle reflected off the wall carries on as a
// neutral with its generation unchanged and its reflection count up by
// one, counted in fates.reflected; what it landed with less what was
// reflected stays redeposited
TEST_F(SputteringTable, ReflectBoundary)
{
	write(constant_table(0.02));
	write(reflect_table(0.5, 0.25), m_self_path);
	auto opts {self_options()};
	opts.set_sput_self("off");
	opts.set_sput_reflect("on");
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::Deposition dep(surface, 74);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, false);
	dep.set_self(&self);

	Slots::Slots slots(1);
	slots.set_mass(183.84 * Constants::amu_to_kg);
	slots.set_Z(74);
	const double side {0.05 / 8.0};
	slots.set_x(0, 0.5 * side);
	slots.set_y(0, -0.0251);
	slots.set_z(0, -0.025 + 0.5 * side);
	slots.set_vY(0, -1e4);
	slots.set_q(0, 2);
	const double w0 {source.source_rate() / 100.0};
	slots.set_weight(0, w0);
	slots.set_pt(0, 3e-6);
	slots.set_t(0, 1e-6);
	slots.set_generation(0, 4);
	slots.set_reflections(0, 1);
	slots.set_state(0, 0);

	std::vector<pcg32> rngs {};
	for (int k {}; k < omp_get_max_threads(); ++k) rngs.emplace_back(k + 1, 1);
	Boundary::Fates fates {};
	Boundary::check_bounds_cpu(slots, bkg, opts, rngs, fates, &dep);

	EXPECT_EQ(slots.state()[0], 0);
	EXPECT_EQ(slots.q()[0], 0);
	EXPECT_EQ(slots.generation()[0], 4);
	EXPECT_EQ(slots.reflections()[0], 2);
	EXPECT_DOUBLE_EQ(slots.weight()[0], 0.25 * w0);
	EXPECT_DOUBLE_EQ(slots.pt()[0], 0.0);
	EXPECT_GT(slots.vY()[0], 0.0);
	EXPECT_EQ(fates.wall, 1);
	EXPECT_EQ(fates.reflected, 1);
	EXPECT_EQ(fates.self_sputtered, 0);
	EXPECT_NEAR(dep.total(), 0.75 * w0, 1e-12 * w0);
	EXPECT_NEAR(self.reflected_total(), 0.25 * w0, 1e-12 * w0);
	EXPECT_NEAR(self.reflection_landed()[1], w0, 1e-12 * w0);
	EXPECT_NEAR(self.reflection_weight()[2], 0.25 * w0, 1e-12 * w0);
}

// Reflection needs a table with it, and the deposition tallies to take
// reflected atoms back off
TEST_F(SputteringTable, ReflectChecks)
{
	write(constant_table(0.02));
	auto opts {self_options()};
	opts.set_sput_reflect("on");
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);

	write(self_table(0.5), m_self_path);
	EXPECT_EXIT(Sputtering::SelfSource(source,
		Sputtering::YieldTable {m_self_path}, opts, false),
		testing::ExitedWithCode(EXIT_FAILURE), "--reflection");

	write(reflect_table(0.5, 0.25), m_self_path);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, false);
	pcg32 rng(1, 1);
	const Sputtering::Impact impact {{0.0, -2e4, 0.0},
		183.84 * Constants::amu_to_kg};
	EXPECT_EXIT(self.rebirth(0, 0, {0.5 * 0.05 / 8.0, -0.0251, -0.0247},
		impact, 2, 1.0, 0, rng), testing::ExitedWithCode(EXIT_FAILURE),
		"set_self");
}

TEST_F(SputteringTable, SelfChecks)
{
	write(constant_table(0.02));
	const auto opts {self_options()};
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);

	write(constant_table(0.5), m_self_path);
	EXPECT_EXIT(Sputtering::SelfSource(source,
		Sputtering::YieldTable {m_self_path}, opts, false),
		testing::ExitedWithCode(EXIT_FAILURE), "atomic number");

	Table light {self_table(0.5)};
	light.projectile_mass_amu = 150.0;
	write(light, m_self_path);
	EXPECT_EXIT(Sputtering::SelfSource(source,
		Sputtering::YieldTable {m_self_path}, opts, false),
		testing::ExitedWithCode(EXIT_FAILURE), "mass");
}

// sput_impact_opt: "sheath" (the default) or "formula", with its control
// integer; anything else stops the run
TEST(SputteringOptions, ImpactOpt)
{
	Options::Options opts {};
	EXPECT_EQ(opts.sput_impact_opt(), "sheath");
	EXPECT_EQ(opts.sput_impact_opt_int(), 1);
	opts.set_sput_impact_opt("formula");
	EXPECT_EQ(opts.sput_impact_opt(), "formula");
	EXPECT_EQ(opts.sput_impact_opt_int(), 0);
	opts.set_sput_impact_opt("sheath");
	EXPECT_EQ(opts.sput_impact_opt_int(), 1);
	EXPECT_EXIT(opts.set_sput_impact_opt("bogus"),
		testing::ExitedWithCode(EXIT_FAILURE), "sput_impact_opt");
}

// A projectile with a fixed charge hits the wall all in that state, and
// needs no rates
TEST(ProjectileCharge, Fixed)
{
	Options::SputProjectile p {};
	p.atom_num = 8;
	p.charge = 6;
	const auto f {Sputtering::charge_fractions(p, nullptr, nullptr, 1e19,
		10.0)};
	ASSERT_EQ(f.size(), 9u);
	for (int z {}; z <= 8; ++z) EXPECT_EQ(f[z], z == 6 ? 1.0 : 0.0);
}

// A coronal projectile takes the coronal distribution of its rates, and
// stops the run without them or with another element's
TEST(ProjectileCharge, Coronal)
{
	using namespace OpenADASTest;
	const fs::path root {write_fake_adas_dir("proj_coronal", scd_rate,
		acd_rate)};
	const OpenADAS::OpenADAS scd(root.string(), fake_year, fake_Z, "scd");
	const OpenADAS::OpenADAS acd(root.string(), fake_year, fake_Z, "acd");
	Options::SputProjectile p {};
	p.atom_num = fake_Z;
	p.charge = 0;
	EXPECT_EQ(Sputtering::charge_fractions(p, &scd, &acd, 1e19, 10.0),
		OpenADAS::coronal_fractions(scd, acd, 1e19, 10.0));

	const auto fails {testing::ExitedWithCode(EXIT_FAILURE)};
	EXPECT_EXIT(Sputtering::charge_fractions(p, nullptr, nullptr, 1e19,
		10.0), fails, "no OpenADAS rates");
	p.atom_num = 6;
	EXPECT_EXIT(Sputtering::charge_fractions(p, &scd, &acd, 1e19, 10.0),
		fails, "was given OpenADAS rates for Z = 3");
}

// sput_proj_*: impurity ions sputtering the wall besides the background
// ions. By default there are none.
TEST(SputteringOptions, ProjectilesDefault)
{
	const Options::Options opts {};
	EXPECT_EQ(opts.sput_proj_atom_nums(), "none");
	EXPECT_EQ(opts.sput_proj_charges(), "coronal");
	EXPECT_TRUE(opts.sput_projectiles().empty());
}

// The lists are read together: one coronal species with its OpenADAS
// year and one with a fixed charge and none, in the order given, with
// spaces around entries ignored
TEST(SputteringOptions, ProjectilesParsed)
{
	Options::Options opts {};
	opts.set_openadas_root("/adas");
	opts.set_sput_proj_atom_nums("6, 8");
	opts.set_sput_proj_concs(" 0.02,0.01 ");
	opts.set_sput_proj_tables("C_on_W.h5, O_on_W.h5");
	opts.set_sput_proj_charges("coronal, 6");
	opts.set_sput_proj_openadas_years("89, none");
	const auto p {opts.sput_projectiles()};
	ASSERT_EQ(p.size(), 2u);
	EXPECT_EQ(p[0].atom_num, 6);
	EXPECT_DOUBLE_EQ(p[0].conc, 0.02);
	EXPECT_EQ(p[0].table, "C_on_W.h5");
	EXPECT_EQ(p[0].charge, 0);
	EXPECT_EQ(p[0].openadas_year, 89);
	EXPECT_EQ(p[1].atom_num, 8);
	EXPECT_DOUBLE_EQ(p[1].conc, 0.01);
	EXPECT_EQ(p[1].table, "O_on_W.h5");
	EXPECT_EQ(p[1].charge, 6);
	EXPECT_EQ(p[1].openadas_year, -1);
}

// A single "coronal" applies to every species; all fixed charges need no
// OpenADAS years or root at all
TEST(SputteringOptions, ProjectilesShorthands)
{
	Options::Options opts {};
	opts.set_openadas_root("/adas");
	opts.set_sput_proj_atom_nums("6, 8");
	opts.set_sput_proj_concs("0.02, 0.01");
	opts.set_sput_proj_tables("a.h5, b.h5");
	opts.set_sput_proj_openadas_years("89, 89");
	auto p {opts.sput_projectiles()};
	ASSERT_EQ(p.size(), 2u);
	EXPECT_EQ(p[0].charge, 0);
	EXPECT_EQ(p[1].charge, 0);
	EXPECT_EQ(p[1].openadas_year, 89);

	Options::Options fixed {};
	fixed.set_sput_proj_atom_nums("6, 8");
	fixed.set_sput_proj_concs("0.02, 0.01");
	fixed.set_sput_proj_tables("a.h5, b.h5");
	fixed.set_sput_proj_charges("4, 8");
	p = fixed.sput_projectiles();
	ASSERT_EQ(p.size(), 2u);
	EXPECT_EQ(p[0].charge, 4);
	EXPECT_EQ(p[1].charge, 8);
	EXPECT_EQ(p[0].openadas_year, -1);
}

// Each list on its own: entries that aren't what they should be stop the
// run when set
TEST(SputteringOptions, ProjectilesBadEntries)
{
	Options::Options opts {};
	const auto fails {testing::ExitedWithCode(EXIT_FAILURE)};
	EXPECT_EXIT(opts.set_sput_proj_atom_nums("6x"), fails, "integer");
	EXPECT_EXIT(opts.set_sput_proj_atom_nums("1"), fails, "below 2");
	EXPECT_EXIT(opts.set_sput_proj_atom_nums("6, 6"), fails, "more than");
	EXPECT_EXIT(opts.set_sput_proj_atom_nums("6,"), fails, "empty entry");
	EXPECT_EXIT(opts.set_sput_proj_atom_nums(""), fails, "is empty");
	EXPECT_EXIT(opts.set_sput_proj_concs("0"), fails, "above 0");
	EXPECT_EXIT(opts.set_sput_proj_concs("2"), fails, "at most 1");
	EXPECT_EXIT(opts.set_sput_proj_concs("two"), fails, "number");
	EXPECT_EXIT(opts.set_sput_proj_charges("0"), fails, "at least 1");
	EXPECT_EXIT(opts.set_sput_proj_charges("coronl"), fails, "integer");
	EXPECT_EXIT(opts.set_sput_proj_openadas_years("89, x"), fails,
		"integer");
}

// The lists against each other
TEST(SputteringOptions, ProjectilesMismatch)
{
	const auto fails {testing::ExitedWithCode(EXIT_FAILURE)};
	auto base = []()
	{
		Options::Options o {};
		o.set_openadas_root("/adas");
		o.set_sput_proj_atom_nums("6, 8");
		o.set_sput_proj_concs("0.02, 0.01");
		o.set_sput_proj_tables("a.h5, b.h5");
		o.set_sput_proj_openadas_years("89, 89");
		return o;
	};

	Options::Options o {base()};
	o.set_sput_proj_concs("0.02");
	EXPECT_EXIT(o.sput_projectiles(), fails, "sput_proj_concs has 1");

	o = base();
	o.set_sput_proj_tables("a.h5");
	EXPECT_EXIT(o.sput_projectiles(), fails, "sput_proj_tables 1");

	o = base();
	o.set_sput_proj_charges("4");
	EXPECT_EXIT(o.sput_projectiles(), fails, "sput_proj_charges has 1");

	o = base();
	o.set_sput_proj_charges("7, coronal");
	EXPECT_EXIT(o.sput_projectiles(), fails, "above its atomic number");

	o = base();
	o.set_sput_proj_openadas_years("89");
	EXPECT_EXIT(o.sput_projectiles(), fails, "need each one's OpenADAS");

	o = base();
	o.set_sput_proj_openadas_years("89, none");
	EXPECT_EXIT(o.sput_projectiles(), fails, "not \"none\"");

	o = base();
	o.set_openadas_root("undefined");
	EXPECT_EXIT(o.sput_projectiles(), fails, "openadas_root");

	// Lists without the species they belong to
	Options::Options lone {};
	lone.set_sput_proj_concs("0.02");
	EXPECT_EXIT(lone.sput_projectiles(), fails, "has 0 species");
}

// load_options checks the lists against each other once they're all in
// (crosscheck_options), in whatever order they were given
TEST(SputteringOptions, ProjectilesLoadOptions)
{
	Inputs inpts {};
	inpts["sput_proj_charges"] = "6";
	inpts["sput_proj_atom_nums"] = "8";
	inpts["sput_proj_concs"] = "0.01";
	inpts["sput_proj_tables"] = "O_on_W.h5";
	const Options::Options opts {Options::load_options(inpts)};
	ASSERT_EQ(opts.sput_projectiles().size(), 1u);
	EXPECT_EQ(opts.sput_projectiles()[0].charge, 6);

	inpts["sput_proj_charges"] = "coronal";
	EXPECT_EXIT(Options::load_options(inpts),
		testing::ExitedWithCode(EXIT_FAILURE), "OpenADAS year");
}

// Through the boundary check: a W ion past the slab wall is redeposited
// and carries on as a neutral W atom of generation 1 in the plasma, with
// its time since birth reset
TEST_F(SputteringTable, SelfBoundary)
{
	write(constant_table(0.02));
	write(self_table(2.0), m_self_path);
	const auto opts {self_options()};
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::Deposition dep(surface, 74);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, false);
	dep.set_self(&self);

	Slots::Slots slots(1);
	slots.set_mass(183.84 * Constants::amu_to_kg);
	slots.set_Z(74);
	const double side {0.05 / 8.0};
	slots.set_x(0, 0.5 * side);
	slots.set_y(0, -0.0251);
	slots.set_z(0, -0.025 + 0.5 * side);
	slots.set_vY(0, -1e4);
	slots.set_q(0, 2);
	const double w0 {source.source_rate() / 100.0};
	slots.set_weight(0, w0);
	slots.set_pt(0, 3e-6);
	slots.set_t(0, 1e-6);
	slots.set_reflections(0, 3);
	slots.set_state(0, 0);

	std::vector<pcg32> rngs {};
	for (int k {}; k < omp_get_max_threads(); ++k) rngs.emplace_back(k + 1, 1);
	Boundary::Fates fates {};
	Boundary::check_bounds_cpu(slots, bkg, opts, rngs, fates, &dep);

	EXPECT_EQ(slots.state()[0], 0);
	EXPECT_EQ(slots.q()[0], 0);
	EXPECT_EQ(slots.generation()[0], 1);
	EXPECT_EQ(slots.reflections()[0], 0);	// a new atom
	EXPECT_TRUE(self.reflection_weight().empty());	// reflection off
	EXPECT_DOUBLE_EQ(slots.weight()[0], 2.0 * w0);
	EXPECT_DOUBLE_EQ(slots.pt()[0], 0.0);
	EXPECT_DOUBLE_EQ(slots.t()[0], 1e-6);
	EXPECT_GT(slots.y()[0], -0.025);
	EXPECT_GT(slots.vY()[0], 0.0);
	EXPECT_EQ(fates.wall, 1);
	EXPECT_EQ(fates.self_sputtered, 1);
	EXPECT_DOUBLE_EQ(dep.total(), w0);
	EXPECT_DOUBLE_EQ(self.self_total(), 2.0 * w0);
}

// With the sheath model the impurity ions get test ions of their own:
// O3+ in the D sheath, at a point of its own, with its yield the average
// over that point's samples (energies times Te). A step at 220 eV, near
// O3+'s mean energy, makes the yield depend on the samples. The
// channels add up to the yield as before.
TEST_F(SputteringTable, ImpuritySheathModel)
{
	// A slab wall at one field angle needs only one point per ion
	const auto opts {slab_wall_options("ymin", 10.0)};
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	write(oxygen_step(220.0, 0.5), m_self_path);
	const Sputtering::YieldTable o_table {m_self_path};
	Options::SputProjectile spec {};
	spec.atom_num = 8;
	spec.conc = 0.01;
	spec.charge = 3;
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::brooks,
		{Sputtering::make_projectile(spec, o_table, opts)});
	ASSERT_NE(source.impacts(), nullptr);
	EXPECT_EQ(source.impacts()->size(), 2u);

	for (std::size_t idx {}; idx < source.yield().size(); ++idx)
	{
		EXPECT_NEAR(source.projectile_yield(0)[idx], 0.02, 1e-12);
		const int k0 {source.channel_offset()[idx]};
		ASSERT_EQ(source.channel_offset()[idx + 1] - k0, 2);
		const int k {k0 + 1};
		EXPECT_EQ(source.channel_projectile()[k], 1);
		EXPECT_EQ(source.channel_charge()[k], 3);
		const int point {source.channel_point()[k]};
		ASSERT_GE(point, 0);
		ASSERT_NE(point, source.channel_point()[k0]);
		const auto& ion {source.impacts()->point_ion(point)};
		EXPECT_EQ(ion.species, 8);
		EXPECT_EQ(ion.charge, 3);
		EXPECT_NEAR(ion.mass_amu, 15.9994, 1e-12);

		double y {};
		for (const auto& smp : source.impacts()->samples(point))
			y += smp.weight * o_table.get_yield(smp.energy * 20.0, smp.angle);
		EXPECT_TRUE(y > 0.05 && y < 0.45) << y;
		EXPECT_NEAR(source.projectile_yield(1)[idx], y, 1e-12);
		EXPECT_NEAR(source.channel_weight()[k], 0.01 * y, 1e-14);
	}
	expect_channels_add_up(source);
}

namespace
{
	// Ionizing Li2+ is slow, so Li3+ is a tiny share of the ions
	double scd_slow_top(int c, double te, double ne)
	{
		return c == 2 ? 1e-25 : OpenADASTest::scd_rate(c, te, ne);
	}
}

// With the sheath model, a coronal charge state with less than
// min_sheath_frac of the ions uses the formula, and the others get test
// ions
TEST_F(SputteringTable, ImpurityRareChargeFormula)
{
	using namespace OpenADASTest;
	const fs::path root {write_fake_adas_dir("rare_charge", scd_slow_top,
		acd_rate)};
	auto scd {std::make_shared<const OpenADAS::OpenADAS>(root.string(),
		fake_year, fake_Z, "scd")};
	auto acd {std::make_shared<const OpenADAS::OpenADAS>(root.string(),
		fake_year, fake_Z, "acd")};
	const auto f {OpenADAS::coronal_fractions(*scd, *acd, 1e19, 20.0)};
	ASSERT_GT(f[3], 0.0);
	ASSERT_LT(f[3], Sputtering::min_sheath_frac);
	ASSERT_GT(f[2], Sputtering::min_sheath_frac);

	const auto opts {slab_wall_options("ymin", 10.0)};
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	Table li {constant_table(0.3)};
	li.projectile_Z = fake_Z;
	li.projectile_mass_amu = 6.94;
	write(li, m_self_path);
	Options::SputProjectile spec {};
	spec.atom_num = fake_Z;
	spec.conc = 0.05;
	spec.charge = 0;
	Sputtering::Projectile p {Sputtering::make_projectile(spec,
		Sputtering::YieldTable {m_self_path}, opts)};
	p.scd = scd;
	p.acd = acd;
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::brooks, {p});

	for (std::size_t idx {}; idx < source.yield().size(); ++idx)
	{
		for (int k {source.channel_offset()[idx] + 1};
			k < source.channel_offset()[idx + 1]; ++k)
		{
			const int q {source.channel_charge()[k]};
			EXPECT_NEAR(source.channel_fraction()[k], f[q], 1e-12);
			if (q == 3) EXPECT_EQ(source.channel_point()[k], -1);
			else EXPECT_GE(source.channel_point()[k], 0);
		}
		// A constant yield: the projectile's is 0.3 whichever way
		EXPECT_NEAR(source.projectile_yield(1)[idx], 0.3, 1e-12);
	}
	expect_channels_add_up(source);
}

// With the sheath model, an impurity birth's impact energy (over Te) and
// angle are one of its channel's impact samples
TEST_F(SputteringTable, ImpurityBirthsSheath)
{
	auto opts {slab_wall_options("ymin", 10.0)};
	opts.set_slab_flow(1e4);	// Something to sputter
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg);
	write(constant_table(0.02));
	write(oxygen_step(220.0, 0.5), m_self_path);
	Options::SputProjectile spec {};
	spec.atom_num = 8;
	spec.conc = 0.01;
	spec.charge = 3;
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts, Sheath::Model::brooks,
		{Sputtering::make_projectile(spec,
		Sputtering::YieldTable {m_self_path}, opts)});
	const int o_point {source.channel_point()[1]};
	ASSERT_GE(o_point, 0);
	const auto& smp {source.impacts()->samples(o_point)};

	pcg32 rng(3, 4);
	int n_o {};
	for (int k {}; k < 5000; ++k)
	{
		const auto b {source.sample_birth(rng)};
		if (b.projectile != 1) continue;
		++n_o;
		EXPECT_GT(b.e_impact, 220.0);
		bool found {};
		for (const auto& h : smp)
		{
			if (h.energy * 20.0 == b.e_impact && h.angle == b.a_impact)
			{
				found = true;
				break;
			}
		}
		EXPECT_TRUE(found) << b.e_impact << " " << b.a_impact;
	}
	EXPECT_GT(n_o, 100);

	// Each projectile's impact histograms: the background ions' are the
	// ones without a projectile, O3+'s hold 1% as many ions (all its ions
	// are in it), and what they sputter adds up to its rate
	EXPECT_EQ(source.projectile_ion_energy(0), source.ion_energy());
	EXPECT_EQ(source.projectile_sputtering_ion_angle(0),
		source.sputtering_ion_angle());
	auto sum = [](const std::vector<double>& v)
		{return std::accumulate(v.begin(), v.end(), 0.0);};
	const double d_ions {sum(source.ion_energy())};
	ASSERT_GT(d_ions, 0.0);
	EXPECT_NEAR(sum(source.projectile_ion_energy(1)), 0.01 * d_ions,
		1e-9 * d_ions);
	EXPECT_NEAR(sum(source.projectile_ion_angle(1)), 0.01 * d_ions,
		1e-9 * d_ions);
	const double o_rate {source.projectile_source_rate(1)};
	ASSERT_GT(o_rate, 0.0);
	EXPECT_NEAR(sum(source.projectile_sputtering_ion_energy(1)), o_rate,
		1e-9 * o_rate);
	EXPECT_NEAR(sum(source.projectile_sputtering_ion_angle(1)), o_rate,
		1e-9 * o_rate);
	EXPECT_NEAR(source.projectile_sputtering_charge(1), 3.0, 1e-12);
}

// -----------------------------------------------------------------
// Walls on the z ends of a curvilinear zone (ZWall, as Gkeyll's targets)
// -----------------------------------------------------------------

namespace
{
	constexpr double zw_side {0.05 / 8.0};

	/// Lower edge of the ZWall box along an axis (x runs from 0, y and z
	/// from -2.5 cm)
	double zw_lo(const int axis) {return axis == 0 ? 0.0 : -0.025;}

	/// Center of cell i along an axis of the ZWall box
	double zw_centre(const int axis, const int i)
		{return zw_lo(axis) + (i + 0.5) * zw_side;}

	/// The push's toroidal angle at a point in an end cell (layer k): the
	/// cell centers' angle interpolated in x and y, held at the outer
	/// centers, and at the layer's center in z
	double zw_push_angle(const double x, const double y, const int k)
	{
		auto hold = [](const int a, const double c)
			{return std::clamp(c, zw_centre(a, 0), zw_centre(a, 7));};
		return ZWall::tor_phi(hold(0, x), hold(1, y), zw_centre(2, k));
	}

	/// The normal of a ZWall plate (into the plasma) at angle phi
	std::array<double, 3> zw_normal(const double tilt, const bool top,
		const double phi)
	{
		const double len {std::sqrt(1.25 * tilt * tilt + 1.0)};
		const double nR {tilt / len};
		const double nP {0.5 * tilt / len};
		return {nR * std::cos(phi) - nP * std::sin(phi), nR * std::sin(phi)
			+ nP * std::cos(phi), (top ? -1.0 : 1.0) / len};
	}
}

// One curvilinear element per cell face of the two plates, on the end
// cells, with the push's angle at the 3 x 3 cell centers about each (the
// cell's own in the middle, a missing neighbor's taken as the cell's)
TEST(ZWall, Surface)
{
	const auto bkg {ZWall::background()};
	const Sputtering::Surface surface(bkg);
	EXPECT_TRUE(surface.from_wall_faces());
	ASSERT_EQ(surface.size(), 128u);
	EXPECT_NEAR(surface.total_area(), 2.0 * 0.05 * 0.05, 1e-14);
	for (const auto& e : surface.elements())
	{
		EXPECT_TRUE(e.curvilinear);
		const bool top {e.face == Zones::zmax};
		ASSERT_TRUE(top || e.face == Zones::zmin);
		EXPECT_EQ(e.k, top ? 7 : 0);
		for (int d1 {-1}; d1 <= 1; ++d1)
			for (int d2 {-1}; d2 <= 1; ++d2)
			{
				const int i {std::clamp(e.i + d1, 0, 7)};
				const int j {std::clamp(e.j + d2, 0, 7)};
				EXPECT_NEAR(e.frame_phi[3 * (d1 + 1) + d2 + 1],
					ZWall::tor_phi(zw_centre(0, i), zw_centre(1, j),
					zw_centre(2, e.k)), 1e-12);
			}
		EXPECT_NEAR(e.frame_c[1], zw_centre(0, e.i), 1e-15);
		EXPECT_NEAR(e.frame_c[4], zw_centre(1, e.j), 1e-15);
		EXPECT_NEAR(e.frame_c[2] - e.frame_c[0], 2.0 * zw_side, 1e-15);
		EXPECT_NEAR(e.frame_c[5] - e.frame_c[3], 2.0 * zw_side, 1e-15);
	}
}

// The normal at a point turns with the push's angle there, and on a
// toroidal or Cartesian element nothing changed
TEST(ZWall, ElementNormal)
{
	const double tilt {0.4};
	const auto bkg {ZWall::background(30.0, tilt)};
	const Sputtering::Surface surface(bkg);
	const auto view {surface.view()};
	pcg32 rng(3, 1);
	for (std::size_t e {}; e < surface.size(); ++e)
	{
		const auto& el {surface.elements()[e]};
		const bool top {el.face == Zones::zmax};
		for (int n {}; n < 4; ++n)
		{
			// Anywhere over the face, a little way into the cell
			const double pos[3] {(el.i + rng.next_double()) * zw_side,
				-0.025 + (el.j + rng.next_double()) * zw_side,
				top ? 0.025 - 1e-4 : -0.025 + 1e-4};
			const double phi {zw_push_angle(pos[0], pos[1], el.k)};
			EXPECT_NEAR(Sputtering::element_angle(view, e, pos), phi,
				1e-12);

			// The same as the push's own interpolation of the angle
			// (rotated_interp_hd.h, with the push's neighbors)
			const auto zv {bkg.get_zones().view()};
			RotatedInterp::Box box {};
			RotatedInterp::build_box(zv, 0, el.i, Zones::neighbor_index(zv,
				0, 0, pos[0], el.i), el.j, Zones::neighbor_index(zv, 0, 1,
				pos[1], el.j), el.k, Zones::neighbor_index(zv, 0, 2, pos[2],
				el.k), box);
			const std::size_t base {RotatedInterp::frame_base(zv, 1, 0, 0)};
			double a[8];
			for (int c {}; c < 8; ++c)
			{
				a[c] = bkg.get_tor_angle().get_data()[base
					+ box.local[c]];
			}
			EXPECT_NEAR(RotatedInterp::tri(box, a, pos[0], pos[1], pos[2]),
				phi, 1e-12);
			double nv[3];
			Sputtering::element_normal(view, e, pos, 1.0, nv);
			const auto want {zw_normal(tilt, top, phi)};
			for (int c {}; c < 3; ++c) EXPECT_NEAR(nv[c], want[c], 1e-12);
		}
		// For dot products with the cell's vectors: the cell's angle
		const auto at_cell {el.normal_at_cell(1.0)};
		const auto want {zw_normal(tilt, top, ZWall::tor_phi(
			zw_centre(0, el.i), zw_centre(1, el.j), zw_centre(2, el.k)))};
		for (int c {}; c < 3; ++c) EXPECT_NEAR(at_cell[c], want[c], 1e-12);
	}
}

// Atoms start on the z faces: x and y uniform over the cell, z a
// thousandth of a cell from the plate, moving into the plasma about the
// normal at the push's angle where they start
TEST_F(SputteringTable, ZWallBirths)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	for (const double tilt : {0.0, 0.4})
	{
		const auto bkg {ZWall::background(30.0, tilt)};
		const Sputtering::Surface surface(bkg);
		const Sputtering::Source source(surface, bkg, table,
			ZWall::options());
		ASSERT_GT(source.source_rate(), 0.0);

		pcg32 rng(11, 3);
		std::array<double, 2> x_sum {};
		std::array<int, 2> count {};
		for (int n {}; n < 4000; ++n)
		{
			const auto b {source.sample_birth(rng)};
			const auto& el {surface.elements()[b.element]};
			EXPECT_GT(source.rate()[b.frame * surface.size() + b.element],
				0.0);
			const bool top {el.face == Zones::zmax};
			EXPECT_NEAR(b.z, top ? 0.025 - 1e-3 * zw_side
				: -0.025 + 1e-3 * zw_side, 1e-15);
			EXPECT_GE(b.x, el.i * zw_side - 1e-15);
			EXPECT_LE(b.x, (el.i + 1) * zw_side + 1e-15);
			EXPECT_GE(b.y, -0.025 + el.j * zw_side - 1e-15);
			EXPECT_LE(b.y, -0.025 + (el.j + 1) * zw_side + 1e-15);
			const auto nv {zw_normal(tilt, top, zw_push_angle(b.x, b.y,
				el.k))};
			EXPECT_GT(b.vX * nv[0] + b.vY * nv[1] + b.vZ * nv[2], 0.0);
			const double fx {b.x / zw_side - el.i};
			x_sum[top] += fx;
			++count[top];
		}
		// Uniform across the cell: the mean fraction 1/2
		for (int t {}; t < 2; ++t)
		{
			if (count[t] < 100) continue;
			EXPECT_NEAR(x_sum[t] / count[t], 0.5, 4.0 * std::sqrt(1.0
				/ 12.0 / count[t])) << tilt << " " << t;
		}
	}
}

// Landings on the z faces go on the element of the cell crossed, with y
// wrapped first (the zone is periodic in y); a crossing of an x face,
// which has no elements, is only counted
TEST(ZWall, Deposition)
{
	const auto bkg {ZWall::background()};
	const Zones::Zones& zones {bkg.get_zones()};
	const Sputtering::Surface surface(bkg);
	Sputtering::Deposition dep(surface, 74);
	auto find = [&](const int i, const int j, const Zones::Face f)
	{
		for (std::size_t e {}; e < surface.size(); ++e)
		{
			const auto& el {surface.elements()[e]};
			if (el.i == i && el.j == j && el.face == f) return e;
		}
		return surface.size();
	};
	const std::size_t low {find(2, 5, Zones::zmin)};
	const std::size_t high {find(6, 1, Zones::zmax)};
	const std::size_t wrapped {find(4, 0, Zones::zmax)};
	ASSERT_LT(low, surface.size());
	ASSERT_LT(high, surface.size());
	ASSERT_LT(wrapped, surface.size());

	dep.add_at_wall_face(zones, 0, Zones::zmin, {zw_centre(0, 2) + 0.1
		* zw_side, zw_centre(1, 5), -0.0251}, 1e-6, 1, 1.0);
	dep.add_at_wall_face(zones, 0, Zones::zmax, {zw_centre(0, 6),
		zw_centre(1, 1) - 0.4 * zw_side, 0.0252}, 1e-6, 1, 2.0);
	dep.add_at_wall_face(zones, 0, Zones::zmax, {zw_centre(0, 4),
		0.025 + 0.3 * zw_side, 0.0251}, 1e-6, 1, 4.0);
	dep.add_at_wall_face(zones, 0, Zones::xmin, {-0.0001, 0.0, 0.0}, 1e-6,
		1, 8.0);

	EXPECT_DOUBLE_EQ(dep.redeposited()[low], 1.0);
	EXPECT_DOUBLE_EQ(dep.redeposited()[high], 2.0);
	EXPECT_DOUBLE_EQ(dep.redeposited()[wrapped], 4.0);
	EXPECT_DOUBLE_EQ(dep.wall_face(), 8.0);
	EXPECT_DOUBLE_EQ(dep.total(), 15.0);
}

// A W ion landing on a z plate carries on as an atom it sputtered, just
// inside the end cell where it hit, moving back into the plasma
TEST_F(SputteringTable, ZWallRebirth)
{
	write(constant_table(0.02));
	write(self_table(0.5), m_self_path);
	auto opts {ZWall::options()};
	opts.set_imp_num(100);
	opts.set_sput_self("on");
	opts.set_sput_self_min_weight(0.1);
	opts.set_sput_self_max_gen(3);
	const auto bkg {ZWall::background()};
	const Sputtering::Surface surface(bkg);
	const Sputtering::Source source(surface, bkg,
		Sputtering::YieldTable {m_path}, opts);
	Sputtering::SelfSource self(source, Sputtering::YieldTable {m_self_path},
		opts, false);
	std::size_t e {surface.size()};
	for (std::size_t k {}; k < surface.size(); ++k)
	{
		const auto& el {surface.elements()[k]};
		if (el.i == 2 && el.j == 5 && el.face == Zones::zmax) e = k;
	}
	ASSERT_LT(e, surface.size());

	const double mass {183.84 * Constants::amu_to_kg};
	const Sputtering::Impact impact {{0.0, 0.0, 1e4}, mass};
	const std::array<double, 3> pos {zw_centre(0, 2) + 0.2 * zw_side,
		zw_centre(1, 5) - 0.3 * zw_side, 0.0251};
	pcg32 rng(5, 2);
	for (int n {}; n < 100; ++n)
	{
		const auto r {self.rebirth(e, 0, pos, impact, 3,
			source.source_rate() / 100.0, 0, rng)};
		ASSERT_TRUE(r.alive);
		EXPECT_NEAR(r.x, pos[0], 1e-15);
		EXPECT_NEAR(r.y, pos[1], 1e-15);
		EXPECT_NEAR(r.z, 0.025 - 1e-3 * zw_side, 1e-15);
		EXPECT_EQ(r.i, 2);
		EXPECT_EQ(r.j, 5);
		EXPECT_EQ(r.k, 7);
		EXPECT_LT(r.vZ, 0.0);
	}
	// Normal incidence onto the plate
	EXPECT_NEAR(self.mean_angle(), 0.0, 1e-9);
}

// On a curvilinear element the source and the sheath take b . n from the
// element (on the face), not from the plasma cell's B: with the faces'
// b . n halved, the parallel flux halves (both the flow and the Bohm
// floor are in proportion to it) and the sheath's theta follows it
TEST_F(SputteringTable, ZWallElementBn)
{
	write(constant_table(0.02));
	const Sputtering::YieldTable table(m_path);
	const auto bkg {ZWall::background(30.0)};
	auto halved {ZWall::background(30.0)};
	auto faces {halved.get_wall_faces()};
	for (auto& f : faces) for (auto& b : f.b_n) b *= 0.5;
	halved.set_wall_faces(std::move(faces));

	const Sputtering::Surface s1(bkg);
	const Sputtering::Surface s2(halved);
	const Sputtering::Source a(s1, bkg, table, ZWall::options());
	const Sputtering::Source b(s2, halved, table, ZWall::options());
	ASSERT_EQ(a.flux_par().size(), b.flux_par().size());
	int compared {};
	for (std::size_t n {}; n < a.flux_par().size(); ++n)
	{
		if (!(a.flux_par()[n] > 0.0)) continue;
		EXPECT_NEAR(b.flux_par()[n], 0.5 * a.flux_par()[n],
			1e-12 * a.flux_par()[n]);
		++compared;
	}
	EXPECT_GT(compared, 0);

	// theta: B at 30 degrees to the plates, so b . n = sin 30 = 0.5, and
	// halved, 0.25
	const Sheath::Sheath sh1(s1, bkg, Sheath::Model::brooks);
	const Sheath::Sheath sh2(s2, halved, Sheath::Model::brooks);
	EXPECT_NEAR(std::cos(sh1.params(0, 0).theta), 0.5, 1e-12);
	EXPECT_NEAR(std::cos(sh2.params(0, 0).theta), 0.25, 1e-12);
}

namespace
{
	// The slab with a wall at y min: 5 cm, x from 0 to 0.05 m and y and z
	// from -0.025 to 0.025 m, 8 cells a side, so 64 elements
	Background::Background slab_with_wall()
	{
		Options::Options opts {};
		opts.set_imp_atom_num(74);
		opts.set_bkg_source("slab");
		opts.set_slab_tmax(1e-5);
		opts.set_slab_wall("ymin");
		return Background::read_bkg(opts);
	}

	// Writes text to a file in the temporary directory, returning its path
	std::string write_regions(const std::string& name,
		const std::string& text)
	{
		const std::string path {(std::filesystem::temp_directory_path()
			/ ("flan_test_" + name + "_" + std::to_string(getpid())
			+ ".txt")).string()};
		std::ofstream(path) << text;
		return path;
	}

	// Length of [a, b] inside [lo, hi]
	double overlap(const double a, const double b, const double lo,
		const double hi)
	{
		return std::max(0.0, std::min(b, hi) - std::max(a, lo));
	}
}

// The coverage of the slab wall's elements from wall regions in (X, Y)
// with a Z range: the strip 0.015 < X < 0.035, Z < 0 at coverage 0.5,
// with a hole at 0.02 < X < 0.025 after it. The strip's edges cut cells 2
// and 5 at 0.6 of them, so the coverage is fractional there.
TEST(WallRegionsSurface, Slab)
{
	const auto bkg {slab_with_wall()};
	Sputtering::Surface surface(bkg);
	ASSERT_EQ(surface.size(), 64u);
	EXPECT_EQ(surface.regions(), nullptr);
	for (const double c : surface.coverage()) EXPECT_EQ(c, 1.0);
	EXPECT_DOUBLE_EQ(surface.covered_area(), surface.total_area());

	const std::string path {write_regions("slab_regions",
		"region strip\ncoverage 0.5\nphi -0.03 0\n"
		"0.015 -0.03\n0.035 -0.03\n0.035 -0.02\n0.015 -0.02\nend\n"
		"region hole\ncoverage 0\n"
		"0.02 -0.03\n0.025 -0.03\n0.025 -0.02\n0.02 -0.02\nend\n"
		"region nowhere\n1 1\n2 1\n2 2\nend\n")};
	surface.set_regions(WallRegions::Regions(path));
	std::filesystem::remove(path);
	ASSERT_NE(surface.regions(), nullptr);
	EXPECT_EQ(surface.regions()->regions().size(), 3u);

	const double side {0.05 / 8.0};
	for (std::size_t n {}; n < surface.size(); ++n)
	{
		const auto& e {surface.elements()[n]};
		const double x0 {e.i * side};
		const double z0 {-0.025 + e.k * side};
		const double x_share {(0.5 * overlap(x0, x0 + side, 0.015, 0.035)
			- 0.5 * overlap(x0, x0 + side, 0.02, 0.025)) / side};
		const double z_share {overlap(z0, z0 + side, -0.03, 0.0) / side};
		EXPECT_NEAR(e.coverage, x_share * z_share, 1e-12) << "i " << e.i
			<< ", k " << e.k;
		EXPECT_EQ(surface.coverage()[n], e.coverage);
	}
	EXPECT_NEAR(surface.covered_area(), 0.5 * 0.015 * 0.025, 1e-15);

	// The summary gives the area and warns about the region that has none
	// of the wall in it
	std::ostringstream out {};
	Output::reset();
	Output::set_stream(&out);
	surface.print_summary();
	Output::set_stream(nullptr);
	ASSERT_EQ(Output::warnings().size(), 1u);
	EXPECT_NE(Output::warnings()[0].find("\"nowhere\""), std::string::npos);
	Output::reset();
	EXPECT_NE(out.str().find("Coverage"), std::string::npos);
	EXPECT_NE(out.str().find("1.88e-4 m^2 of 0.00250 m^2"), std::string::npos)
		<< out.str();
}

// Wall regions that cover none of the wall stop the run, since nothing
// could be sputtered
TEST(WallRegionsSurface, NoneCovered)
{
	const auto bkg {slab_with_wall()};
	Sputtering::Surface surface(bkg);
	const std::string away {write_regions("away_regions",
		"region\n1 1\n2 1\n2 2\nend\n")};
	const std::string zero {write_regions("zero_regions",
		"region\ncoverage 0\n-1 -1\n1 -1\n1 1\n-1 1\nend\n")};
	EXPECT_EXIT(surface.set_regions(WallRegions::Regions(away)),
		testing::ExitedWithCode(EXIT_FAILURE), "None of the wall");
	EXPECT_EXIT(surface.set_regions(WallRegions::Regions(zero)),
		testing::ExitedWithCode(EXIT_FAILURE), "None of the wall");
	std::filesystem::remove(away);
	std::filesystem::remove(zero);
}

namespace
{
	// The slab with a wall at y min and a plasma hot enough for D to
	// sputter W, with the field at 10 degrees to the wall and the flow
	// onto it at least the sound speed
	struct SlabSource
	{
		Options::Options opts {};
		Background::Background bkg {};
		Sputtering::Surface surface {};
		std::vector<Sputtering::Projectile> impurities {};

		SlabSource()
		{
			opts.set_imp_atom_num(74);
			opts.set_bkg_source("slab");
			opts.set_slab_te(60.0);
			opts.set_slab_ti(60.0);
			opts.set_slab_tmax(1e-5);
			opts.set_slab_wall("ymin");
			opts.set_slab_b_angle(10.0);
			opts.set_sput_bohm_floor("on");
			bkg = Background::read_bkg(opts);
			surface = Sputtering::Surface(bkg);

			// O4+ at 1% of ne sputtering too
			Options::SputProjectile spec {};
			spec.atom_num = 8;
			spec.conc = 0.01;
			spec.charge = 4;
			impurities.push_back(Sputtering::make_projectile(spec,
				Sputtering::YieldTable {data("O_on_W.h5")}, opts));
		}

		static std::string data(const std::string& name)
		{
			return std::string {FLAN_SOURCE_DIR} + "/data/sputtering/"
				+ name;
		}

		Sputtering::Source source(const Sputtering::Surface& s,
			const Sheath::Model model) const
		{
			return Sputtering::Source(s, bkg,
				Sputtering::YieldTable {data("D_on_W.h5")}, opts, model,
				impurities);
		}
	};
}

// The sputtered source with wall regions is the one without them with
// every sputtered rate scaled by the element's coverage, and nothing
// about the ions changed. With the same coverage everywhere, the totals
// and the histograms of what sputters scale by it too, and the mean
// charges of what sputters don't change. With the impacts from the
// formula on a strip of the wall and on all of it, and from the sheath
// (slower) on all of it. Births only come from covered elements.
TEST(WallRegionsSource, ScalesByCoverage)
{
	const SlabSource slab {};
	const std::string strip {write_regions("strip_regions",
		"region strip\ncoverage 0.5\nphi -0.03 0\n"
		"0.015 -0.03\n0.035 -0.03\n0.035 -0.02\n0.015 -0.02\nend\n")};
	const std::string even {write_regions("even_regions",
		"outside 0.3\nregion nowhere\n1 1\n2 1\n2 2\nend\n")};
	Sputtering::Surface s_strip {slab.surface};
	Sputtering::Surface s_even {slab.surface};
	s_strip.set_regions(WallRegions::Regions(strip));
	s_even.set_regions(WallRegions::Regions(even));
	std::filesystem::remove(strip);
	std::filesystem::remove(even);

	// src against full, element by element
	auto check_scaled = [](const Sputtering::Source& full,
		const Sputtering::Source& src, const std::vector<double>& cov)
	{
		EXPECT_EQ(src.flux(), full.flux());
		EXPECT_EQ(src.yield(), full.yield());
		EXPECT_EQ(src.energy(), full.energy());
		EXPECT_EQ(src.channel_weight(), full.channel_weight());
		EXPECT_EQ(src.projectile_fractions(1), full.projectile_fractions(1));

		// Added up over threads in any order, so equal to rounding
		for (std::size_t b {}; b < full.ion_energy().size(); ++b)
		{
			EXPECT_NEAR(src.ion_energy()[b], full.ion_energy()[b], 1e-12
				* full.ion_energy()[b]);
		}

		const std::size_t n {full.size()};
		const std::array<std::vector<double>, 2> p_full {
			full.projectile_rate(0), full.projectile_rate(1)};
		const std::array<std::vector<double>, 2> p_src {
			src.projectile_rate(0), src.projectile_rate(1)};
		for (std::size_t idx {}; idx < full.rate().size(); ++idx)
		{
			const double c {cov[idx % n]};
			EXPECT_NEAR(src.rate()[idx], c * full.rate()[idx], 1e-12
				* full.rate()[idx]);
			for (std::size_t p : {0u, 1u})
			{
				EXPECT_NEAR(p_src[p][idx], c * p_full[p][idx], 1e-12
					* p_full[p][idx]);
			}
		}
		double sum {};
		for (std::size_t e {}; e < n; ++e)
		{
			EXPECT_NEAR(src.mean_rate()[e], cov[e] * full.mean_rate()[e],
				1e-12 * full.mean_rate()[e]);
			sum += src.mean_rate()[e];
		}
		EXPECT_NEAR(src.source_rate(), sum, 1e-12 * sum);
	};

	// src against full, with coverage c on every element
	auto check_uniform = [](const Sputtering::Source& full,
		const Sputtering::Source& src, const double c)
	{
		const double tol {1e-12 * full.source_rate()};
		EXPECT_NEAR(src.source_rate(), c * full.source_rate(), tol);
		for (std::size_t p : {0u, 1u})
		{
			EXPECT_NEAR(src.projectile_source_rate(p), c
				* full.projectile_source_rate(p), tol);
			EXPECT_NEAR(src.projectile_sputtering_charge(p),
				full.projectile_sputtering_charge(p), 1e-12);
		}
		for (std::size_t b {}; b < full.sputtering_ion_energy().size(); ++b)
		{
			EXPECT_NEAR(src.sputtering_ion_energy()[b], c
				* full.sputtering_ion_energy()[b], tol);
			EXPECT_NEAR(src.projectile_sputtering_ion_energy(1)[b], c
				* full.projectile_sputtering_ion_energy(1)[b], tol);
		}
		for (std::size_t b {}; b < full.sputtering_ion_angle().size(); ++b)
		{
			EXPECT_NEAR(src.sputtering_ion_angle()[b], c
				* full.sputtering_ion_angle()[b], tol);
		}
	};
	const std::vector<double> c_even(slab.surface.size(), 0.3);

	// Impacts from the formula
	{
		const auto full {slab.source(slab.surface, Sheath::Model::off)};
		const auto part {slab.source(s_strip, Sheath::Model::off)};
		const auto third {slab.source(s_even, Sheath::Model::off)};
		ASSERT_GT(full.source_rate(), 0.0);
		check_scaled(full, part, s_strip.coverage());
		check_scaled(full, third, c_even);
		check_uniform(full, third, 0.3);

		pcg32 rng(7, 1);
		for (int b {}; b < 2000; ++b)
			EXPECT_GT(s_strip.coverage()[part.sample_birth(rng).element], 0.0);
	}

	// Impacts from the sheath, which has the histograms
	{
		const auto full {slab.source(slab.surface, Sheath::Model::brooks)};
		const auto third {slab.source(s_even, Sheath::Model::brooks)};
		ASSERT_GT(full.source_rate(), 0.0);
		check_scaled(full, third, c_even);
		check_uniform(full, third, 0.3);
		double total {};
		for (const double h : full.sputtering_ion_energy()) total += h;
		EXPECT_GT(total, 0.0);
	}
}
