/**
* Tests for the directions of the anomalous diffusion
* (anom_diffusion_hd.h) and the radial coordinate each background reader
* sets (Background::get_radial_coord).
*
* The helper is checked on hand-made vectors, then on every cell of the
* slab (straight, with the field turned, and bent), a SOLEDGE3X test case
* and a HERMES test grid, each against what the geometry says the radial
* direction must be, worked out independently of the background's basis
* vectors.
*/

#include <cmath>
#include <filesystem>
#include <functional>
#include <gtest/gtest.h>
#include <string>
#include <unistd.h>

#include "anom_diffusion_hd.h"
#include "background.h"
#include "hermes_test_files.h"
#include "options.h"
#include "read_bkg.h"
#include "read_s3xe.h"
#include "s3x_test_files.h"

namespace
{
	constexpr double pi {3.14159265358979323846};

	double dot(const double* a, const double* b)
		{return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];}

	/**
	* The directions in one cell of a background, at its first time frame,
	* and the cell's center.
	*/
	struct CellDirs
	{
		int zone, i, j, k;
		double b[3];		///< B (T)
		double r[3];		///< Radial unit vector
		double bn[3];		///< Binormal unit vector
		double X, Y, Z;		///< Cell center (m)
	};

	/**
	* Works out the directions in every cell of a background with
	* AnomDiffusion::radial_dirs, as the diffusion step will, checks that
	* they exist and form a right-handed set of unit vectors with b, and
	* hands each cell to check for the background's own expectations.
	*/
	void for_each_cell(const Background::Background& bkg,
		const std::function<void(const CellDirs&)>& check)
	{
		const auto& zones {bkg.get_zones()};
		const int coord {bkg.get_radial_coord()};
		int ncells {};
		for (int zone {}; zone < zones.get_nzones(); ++zone)
		for (int i {}; i < zones.get_nx(zone); ++i)
		for (int j {}; j < zones.get_ny(zone); ++j)
		for (int k {}; k < zones.get_nz(zone); ++k)
		{
			CellDirs c {zone, i, j, k};
			c.b[0] = bkg.get_bX()(zone, 0, i, j, k);
			c.b[1] = bkg.get_bY()(zone, 0, i, j, k);
			c.b[2] = bkg.get_bZ()(zone, 0, i, j, k);
			const double recp[9] {
				bkg.get_dxdX()(zone, i, j, k), bkg.get_dxdY()(zone, i, j, k),
				bkg.get_dxdZ()(zone, i, j, k), bkg.get_dydX()(zone, i, j, k),
				bkg.get_dydY()(zone, i, j, k), bkg.get_dydZ()(zone, i, j, k),
				bkg.get_dzdX()(zone, i, j, k), bkg.get_dzdY()(zone, i, j, k),
				bkg.get_dzdZ()(zone, i, j, k)};
			c.X = bkg.get_X()(zone, i, j, k);
			c.Y = bkg.get_Y()(zone, i, j, k);
			c.Z = bkg.get_Z()(zone, i, j, k);

			double grad[3];
			AnomDiffusion::coord_gradient(recp, coord, grad);
			ASSERT_TRUE(AnomDiffusion::radial_dirs(c.b, grad, c.r, c.bn))
				<< "zone " << zone << " cell " << i << " " << j << " " << k;

			const double bmag {std::sqrt(dot(c.b, c.b))};
			EXPECT_NEAR(dot(c.r, c.r), 1.0, 1e-12);
			EXPECT_NEAR(dot(c.bn, c.bn), 1.0, 1e-12);
			EXPECT_NEAR(dot(c.r, c.b) / bmag, 0.0, 1e-12);
			EXPECT_NEAR(dot(c.bn, c.b) / bmag, 0.0, 1e-12);
			EXPECT_NEAR(dot(c.r, c.bn), 0.0, 1e-12);

			check(c);
			++ncells;
		}
		EXPECT_GT(ncells, 0);
	}
}

// coord_gradient picks the row of the reciprocal basis for the coordinate
TEST(AnomDiffusion, CoordGradient)
{
	const double recp[9] {1, 2, 3, 4, 5, 6, 7, 8, 9};
	for (int coord {}; coord < 3; ++coord)
	{
		double grad[3];
		AnomDiffusion::coord_gradient(recp, coord, grad);
		for (int j {}; j < 3; ++j) EXPECT_EQ(grad[j], recp[3 * coord + j]);
	}
}

// B along X and a gradient along Y: r = Y and b x r = Z, which flips with
// B. The size of B and of the gradient don't matter.
TEST(AnomDiffusion, StraightField)
{
	const double grad[3] {0.0, 20.0, 0.0};
	double r[3], bn[3];

	const double b[3] {2.5, 0.0, 0.0};
	ASSERT_TRUE(AnomDiffusion::radial_dirs(b, grad, r, bn));
	EXPECT_DOUBLE_EQ(r[1], 1.0);
	EXPECT_DOUBLE_EQ(bn[2], 1.0);
	EXPECT_EQ(r[0], 0.0);
	EXPECT_EQ(bn[0], 0.0);

	const double b_rev[3] {-0.1, 0.0, 0.0};
	ASSERT_TRUE(AnomDiffusion::radial_dirs(b_rev, grad, r, bn));
	EXPECT_DOUBLE_EQ(r[1], 1.0);
	EXPECT_DOUBLE_EQ(bn[2], -1.0);
}

// A gradient partly along B: only the part across B is kept
TEST(AnomDiffusion, GradientPartlyAlongB)
{
	const double a {30.0 * pi / 180.0};
	const double b[3] {std::cos(a), -std::sin(a), 0.0};
	const double grad[3] {0.0, 1.0, 0.0};
	double r[3], bn[3];
	ASSERT_TRUE(AnomDiffusion::radial_dirs(b, grad, r, bn));

	// Y - (b.Y) b, normalized, is (sin a, cos a, 0); b x r is Z
	EXPECT_NEAR(r[0], std::sin(a), 1e-15);
	EXPECT_NEAR(r[1], std::cos(a), 1e-15);
	EXPECT_NEAR(r[2], 0.0, 1e-15);
	EXPECT_NEAR(bn[2], 1.0, 1e-15);
}

// No B, no gradient, or a gradient along B: no directions
TEST(AnomDiffusion, Degenerate)
{
	double r[3], bn[3];
	const double zero[3] {0.0, 0.0, 0.0};
	const double x[3] {1.0, 0.0, 0.0};
	const double x_ish[3] {3.0, 1e-14, 0.0};
	const double y[3] {0.0, 1.0, 0.0};

	EXPECT_FALSE(AnomDiffusion::radial_dirs(zero, y, r, bn));
	EXPECT_FALSE(AnomDiffusion::radial_dirs(x, zero, r, bn));
	EXPECT_FALSE(AnomDiffusion::radial_dirs(x, x_ish, r, bn));
	for (int j {}; j < 3; ++j)
	{
		EXPECT_EQ(r[j], 0.0);
		EXPECT_EQ(bn[j], 0.0);
	}

	const double nan[3] {NAN, 0.0, 0.0};
	EXPECT_FALSE(AnomDiffusion::radial_dirs(nan, y, r, bn));
}

// Straight slab: y labels the flux surfaces, r = Y and b x r = Z
TEST(AnomDiffusion, StraightSlab)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	const auto bkg {Background::read_bkg(opts)};
	EXPECT_EQ(bkg.get_radial_coord(), 1);

	for_each_cell(bkg, [](const CellDirs& c)
	{
		EXPECT_NEAR(c.r[1], 1.0, 1e-12);
		EXPECT_NEAR(c.bn[2], 1.0, 1e-12);
	});
}

// Slab with the field turned toward -Y by slab_b_angle: r is the part of
// Y across B, (sin a, cos a, 0), and b x r is still Z
TEST(AnomDiffusion, TurnedSlab)
{
	const double deg {30.0};
	const double a {deg * pi / 180.0};
	Options::Options opts {};
	opts.set_bkg_source("slab");
	opts.set_slab_b_angle(deg);
	const auto bkg {Background::read_bkg(opts)};
	EXPECT_EQ(bkg.get_radial_coord(), 1);

	for_each_cell(bkg, [a](const CellDirs& c)
	{
		EXPECT_NEAR(c.r[0], std::sin(a), 1e-6);
		EXPECT_NEAR(c.r[1], std::cos(a), 1e-6);
		EXPECT_NEAR(c.bn[2], 1.0, 1e-6);
	});
}

// Bent slab: x = R labels the flux surfaces of the toroidal field, so r is
// the major-radius direction at the cell, and b x r is along Z
TEST(AnomDiffusion, BentSlab)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	opts.set_slab_major_radius(1.0);
	const auto bkg {Background::read_bkg(opts)};
	EXPECT_EQ(bkg.get_radial_coord(), 0);

	for_each_cell(bkg, [](const CellDirs& c)
	{
		const double R {std::hypot(c.X, c.Y)};
		const double R_hat[3] {c.X / R, c.Y / R, 0.0};
		EXPECT_NEAR(dot(c.r, R_hat), 1.0, 1e-12);
		EXPECT_NEAR(std::abs(c.bn[2]), 1.0, 1e-12);
	});
}

// SOLEDGE3X test case, circular flux surfaces R = R0 + a0 r cos(theta),
// Z = a0 r sin(theta): r is along the minor radius at the cell, up to the
// discretization of the basis vectors on the cell corners
TEST(AnomDiffusion, Soledge3x)
{
	const S3XTest::TestMesh mesh {};
	const std::filesystem::path dir {std::filesystem::temp_directory_path()
		/ ("flan_test_anom_diff_s3x_" + std::to_string(getpid()))};
	std::filesystem::create_directories(dir);
	const int nphi {mesh.nphi};
	S3XTest::write_case(dir.string(), mesh,
		[nphi](const std::string& path)
		{return S3X::read_mesh(path, nphi).zones;});

	Options::Options opts {};
	opts.set_bkg_source("soledge3x");
	opts.set_s3x_dir(dir.string());
	opts.set_s3x_frame_start(0);
	opts.set_s3x_frame_end(1);
	const auto bkg {Background::read_bkg(opts)};
	std::filesystem::remove_all(dir);
	EXPECT_EQ(bkg.get_radial_coord(), 0);

	const double R0 {mesh.R0};
	for_each_cell(bkg, [R0](const CellDirs& c)
	{
		const double R {std::hypot(c.X, c.Y)};
		const double rho {std::hypot(R - R0, c.Z)};
		const double rho_hat[3] {(R - R0) / rho * c.X / R,
			(R - R0) / rho * c.Y / R, c.Z / rho};
		EXPECT_NEAR(std::abs(dot(c.r, rho_hat)), 1.0, 1e-3)
			<< "zone " << c.zone << " cell " << c.i << " " << c.j << " "
			<< c.k;
	});
}

// HERMES test grid, a rectangle in (R, Z) with x along R and the same
// B = (Br, Bt, Bz) everywhere: r is the part of R across B
TEST(AnomDiffusion, Hermes)
{
	const HermesTest::TestGrid grid {};
	const std::filesystem::path dir {std::filesystem::temp_directory_path()
		/ ("flan_test_anom_diff_hermes_" + std::to_string(getpid()))};
	std::filesystem::create_directories(dir / "snaps");
	HermesTest::write_grid((dir / "grid.nc").string(), grid);
	for (int t {}; t < 2; ++t)
	{
		HermesTest::write_snapshot((dir / "snaps").string(), grid, 4,
			100 * (t + 1), t, 100.0 * (t + 1));
	}

	Options::Options opts {};
	opts.set_bkg_source("hermes");
	opts.set_hermes_grid_file((dir / "grid.nc").string());
	opts.set_hermes_snap_dir((dir / "snaps").string());
	opts.set_hermes_snap_start(0);
	opts.set_hermes_snap_end(-1);
	const auto bkg {Background::read_bkg(opts)};
	std::filesystem::remove_all(dir);
	EXPECT_EQ(bkg.get_radial_coord(), 0);

	// (R, z, Z) is right handed for HERMES (phi_sign = +1), so at
	// toroidal angle phi, R_hat = (cos, sin, 0), phi_hat = (-sin, cos, 0)
	const double Br {grid.Br};
	const double Bt {grid.Bt};
	const double Bz {grid.Bz};
	for_each_cell(bkg, [=](const CellDirs& c)
	{
		const double R {std::hypot(c.X, c.Y)};
		const double cp {c.X / R};
		const double sp {c.Y / R};
		const double B {std::sqrt(Br * Br + Bt * Bt + Bz * Bz)};
		const double b[3] {(Br * cp - Bt * sp) / B, (Br * sp + Bt * cp) / B,
			Bz / B};
		const double R_hat[3] {cp, sp, 0.0};
		const double bR {dot(b, R_hat)};
		double r[3];
		for (int j {}; j < 3; ++j) r[j] = R_hat[j] - bR * b[j];
		const double rmag {std::sqrt(dot(r, r))};
		EXPECT_NEAR(std::abs(dot(c.r, r)) / rmag, 1.0, 1e-6)
			<< "zone " << c.zone << " cell " << c.i << " " << c.j << " "
			<< c.k;
	});
}
