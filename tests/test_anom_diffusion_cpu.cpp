/**
* Tests for the anomalous diffusion (anom_diffusion_hd.h,
* anom_diffusion.h) and the radial coordinate each background reader sets
* (Background::get_radial_coord).
*
* The direction helper is checked on hand-made vectors, then on every cell
* of the slab (straight, with the field turned, and bent), a SOLEDGE3X test
* case and a HERMES test grid, each against what the geometry says the
* radial direction must be, worked out independently of the background's
* basis vectors. The per-cell fields of AnomDiffusion::Diffusion, and the
* geometric drift in particular, are checked against div(r r) worked out
* by hand for the bent slab (a cylinder) and the SOLEDGE3X case (a torus
* with circular flux surfaces), and the CPU step against the mean and
* variance it should have.
*/

#include <cmath>
#include <filesystem>
#include <functional>
#include <gtest/gtest.h>
#include <omp.h>
#include <string>
#include <unistd.h>
#include <vector>

#include "anom_diffusion.h"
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

	/// Options with the given coefficients and time step
	Options::Options diff_options(Options::Options opts, const double D_r,
		const double D_b, const double dt = 1e-8)
	{
		opts.set_imp_anom_diff_rad(D_r);
		opts.set_imp_anom_diff_binorm(D_b);
		opts.set_imp_time_step(dt);
		return opts;
	}

	/// The fields of a Diffusion in one cell, in the DiffusionView order
	std::array<double, AnomDiffusion::num_fields> cell_fields(
		const AnomDiffusion::Diffusion& diff, const int zone, const int i,
		const int j, const int k)
	{
		std::array<double, AnomDiffusion::num_fields> v {};
		for (int n {}; n < AnomDiffusion::num_fields; ++n)
			v[n] = diff.field(n)(zone, i, j, k);
		return v;
	}

	/// One generator per OpenMP thread, as the main loop makes them
	std::vector<pcg32> make_rngs(const int seed)
	{
		std::vector<pcg32> rngs {};
		for (int t {}; t < omp_get_max_threads(); ++t)
			rngs.push_back(pcg32(seed, t));
		return rngs;
	}

	/// n alive slots of charge q at one point of zone 0
	Slots::Slots point_slots(const int n, const double x, const double y,
		const double z, const int q = 1)
	{
		Slots::Slots slots(n);
		for (int i {}; i < n; ++i)
		{
			slots.set_state(i, 0);
			slots.set_q(i, q);
			slots.set_zone(i, 0);
			slots.set_x(i, x);
			slots.set_y(i, y);
			slots.set_z(i, z);
		}
		return slots;
	}

	/// Writes the SOLEDGE3X test case and reads it
	Background::Background read_s3x_case(const S3XTest::TestMesh& mesh)
	{
		const std::filesystem::path dir {
			std::filesystem::temp_directory_path()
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
		auto bkg {Background::read_bkg(opts)};
		std::filesystem::remove_all(dir);
		return bkg;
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
	const auto bkg {read_s3x_case(mesh)};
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

// enabled is false unless a coefficient is above 0
TEST(AnomDiffusion, Enabled)
{
	Options::Options opts {};
	EXPECT_FALSE(AnomDiffusion::enabled(opts));
	EXPECT_TRUE(AnomDiffusion::enabled(diff_options(opts, 0.1, 0.0)));
	EXPECT_TRUE(AnomDiffusion::enabled(diff_options(opts, 0.0, 0.1)));
}

// Negative coefficients stop the run
TEST(AnomDiffusionDeathTest, Negative)
{
	GTEST_FLAG_SET(death_test_style, "threadsafe");
	Options::Options opts {};
	EXPECT_EXIT(opts.set_imp_anom_diff_rad(-1.0),
		testing::ExitedWithCode(EXIT_FAILURE), "imp_anom_diff_rad");
	EXPECT_EXIT(opts.set_imp_anom_diff_binorm(NAN),
		testing::ExitedWithCode(EXIT_FAILURE), "imp_anom_diff_binorm");
}

// Straight slab: r = Y and b x r = Z everywhere, so their components are
// (0, 1, 0) and (0, 0, 1), there's no geometric drift, and the smallest
// cell widths along them are the y and z widths
TEST(AnomDiffusion, FieldsStraightSlab)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	const auto bkg {Background::read_bkg(opts)};
	const AnomDiffusion::Diffusion diff {bkg, diff_options(opts, 1.0, 1.0),
		false};
	EXPECT_EQ(diff.num_no_dirs(), 0);

	const auto& zones {bkg.get_zones()};
	for (int i {}; i < zones.get_nx(0); ++i)
	for (int j {}; j < zones.get_ny(0); ++j)
	for (int k {}; k < zones.get_nz(0); ++k)
	{
		const auto v {cell_fields(diff, 0, i, j, k)};
		const double expect[12] {0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0};
		for (int n {}; n < 12; ++n) EXPECT_NEAR(v[n], expect[n], 1e-12);
	}
	EXPECT_NEAR(diff.min_width_r(), 0.05 / 8, 1e-12);
	EXPECT_NEAR(diff.min_width_b(), 0.05 / 8, 1e-12);
}

// Bent slab, a cylinder: r = R, so its components are (1, 0, 0), and
// div(R R) = R / R, which is (1 / R, 0, 0). b x r is along Z (y), and
// Z Z is constant, so there's no binormal drift. z is the toroidal angle
// but the slab isn't marked toroidal, so this checks the differences in
// z. The Cartesian components of R R go as cos(2 phi) and sin(2 phi), so
// the second-order differences are off by (2 dphi)^2 / 6 = 1.6e-3 inside
// (dphi = pi / 64) and twice that at the one-sided ends.
TEST(AnomDiffusion, FieldsBentSlab)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	opts.set_slab_major_radius(1.0);
	const auto bkg {Background::read_bkg(opts)};
	const AnomDiffusion::Diffusion diff {bkg, diff_options(opts, 1.0, 1.0),
		false};

	const auto& zones {bkg.get_zones()};
	for (int i {}; i < zones.get_nx(0); ++i)
	for (int j {}; j < zones.get_ny(0); ++j)
	for (int k {}; k < zones.get_nz(0); ++k)
	{
		const auto v {cell_fields(diff, 0, i, j, k)};
		const double R {zones.center(0, 0, i)};
		EXPECT_NEAR(v[0], 1.0, 1e-12);
		EXPECT_NEAR(v[1], 0.0, 1e-12);
		EXPECT_NEAR(v[2], 0.0, 1e-12);
		EXPECT_NEAR(std::abs(v[4]), 1.0, 1e-12);
		const bool end {k == 0 || k == zones.get_nz(0) - 1};
		EXPECT_NEAR(v[6] * R, 1.0, end ? 3.5e-3 : 1.7e-3);
		EXPECT_NEAR(v[7] * R, 0.0, 1e-12);
		EXPECT_NEAR(v[8] * R, 0.0, 1e-3);
		for (int n {9}; n < 12; ++n) EXPECT_NEAR(v[n], 0.0, 1e-12);
	}
}

// SOLEDGE3X test case, a torus with circular flux surfaces: r is the
// minor-radius direction rho, and div(rho rho) = (div rho) rho with
// div rho = 1 / rho + cos(theta) / R (the 2D divergence in the poloidal
// plane plus the toroidal part). The zones are toroidal, so the z part is
// the exact rotation; x and y are differences on the psi and theta cells
// (second order inside, so the tolerance is a few percent).
TEST(AnomDiffusion, FieldsSoledge3x)
{
	const S3XTest::TestMesh mesh {};
	const auto bkg {read_s3x_case(mesh)};
	const AnomDiffusion::Diffusion diff {bkg,
		diff_options(Options::Options {}, 1.0, 1.0), false};
	EXPECT_EQ(diff.num_no_dirs(), 0);

	const auto& zones {bkg.get_zones()};
	double max_err {};
	for (int zone {}; zone < zones.get_nzones(); ++zone)
	for (int i {}; i < zones.get_nx(zone); ++i)
	for (int j {}; j < zones.get_ny(zone); ++j)
	for (int k {}; k < zones.get_nz(zone); ++k)
	{
		const double X {bkg.get_X()(zone, i, j, k)};
		const double Y {bkg.get_Y()(zone, i, j, k)};
		const double Z {bkg.get_Z()(zone, i, j, k)};
		const double R {std::hypot(X, Y)};
		const double rho {std::hypot(R - mesh.R0, Z)};
		const double cos_th {(R - mesh.R0) / rho};
		const double rho_hat[3] {cos_th * X / R, cos_th * Y / R, Z / rho};
		const double div {1.0 / rho + cos_th / R};

		const auto v {cell_fields(diff, zone, i, j, k)};
		for (int d {}; d < 3; ++d)
		{
			// The expected drift's component, grad(coord d) . V
			const double g[3] {
				d == 0 ? bkg.get_dxdX()(zone, i, j, k)
				: d == 1 ? bkg.get_dydX()(zone, i, j, k)
				: bkg.get_dzdX()(zone, i, j, k),
				d == 0 ? bkg.get_dxdY()(zone, i, j, k)
				: d == 1 ? bkg.get_dydY()(zone, i, j, k)
				: bkg.get_dzdY()(zone, i, j, k),
				d == 0 ? bkg.get_dxdZ()(zone, i, j, k)
				: d == 1 ? bkg.get_dydZ()(zone, i, j, k)
				: bkg.get_dzdZ()(zone, i, j, k)};
			const double expect {div * dot(g, rho_hat)};

			// Relative to the size of the drift in coordinate units
			const double scale {div * std::sqrt(dot(g, g))};
			const double err {std::abs(v[6 + d] - expect) / scale};
			max_err = std::max(max_err, err);
			EXPECT_LT(err, 0.05) << "zone " << zone << " cell " << i << " "
				<< j << " " << k << " component " << d;
		}
	}
	std::cout << "Largest error of div(r r): " << max_err << '\n';
}

// Straight slab, many particles at one point: one step moves them by
// sqrt(2 D_r dt) xi_r in y and sqrt(2 D_b dt) xi_b in z, and not at all
// in x (along B)
TEST(AnomDiffusion, StepStatistics)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	const auto bkg {Background::read_bkg(opts)};
	const double D_r {1.0};
	const double D_b {0.25};
	const double dt {1e-8};
	const AnomDiffusion::Diffusion diff {bkg, diff_options(opts, D_r, D_b,
		dt), false};

	constexpr int n {200000};
	auto slots {point_slots(n, 0.025, 0.001, -0.002)};
	auto rngs {make_rngs(1234)};
	diff.step_cpu(slots, bkg, dt, rngs);

	double sum_y {}, sum_z {}, sum_yy {}, sum_zz {}, sum_yz {}, max_dx {};
	for (int i {}; i < n; ++i)
	{
		const double dy {slots.y()[i] - 0.001};
		const double dz {slots.z()[i] + 0.002};
		sum_y += dy;
		sum_z += dz;
		sum_yy += dy * dy;
		sum_zz += dz * dz;
		sum_yz += dy * dz;
		max_dx = std::max(max_dx, std::abs(slots.x()[i] - 0.025));
	}
	const double var_r {2.0 * D_r * dt};
	const double var_b {2.0 * D_b * dt};

	// Means within 5 standard errors, variances within 2% (the standard
	// error of a variance is sqrt(2 / n) = 0.3%), no correlation
	EXPECT_LT(std::abs(sum_y / n), 5.0 * std::sqrt(var_r / n));
	EXPECT_LT(std::abs(sum_z / n), 5.0 * std::sqrt(var_b / n));
	EXPECT_NEAR(sum_yy / n / var_r, 1.0, 0.02);
	EXPECT_NEAR(sum_zz / n / var_b, 1.0, 0.02);
	EXPECT_LT(std::abs(sum_yz / n) / std::sqrt(var_r * var_b), 0.02);
	EXPECT_EQ(max_dx, 0.0);
}

// Neutrals and dead particles don't move, and with D_b = 0 nothing moves
// in the binormal direction
TEST(AnomDiffusion, StepSkips)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	const auto bkg {Background::read_bkg(opts)};
	const AnomDiffusion::Diffusion diff {bkg, diff_options(opts, 1.0, 0.0),
		false};

	auto slots {point_slots(300, 0.025, 0.0, 0.0)};
	for (int i {}; i < 100; ++i) slots.set_q(i, 0);
	for (int i {100}; i < 200; ++i) slots.set_state(i, 1);
	auto rngs {make_rngs(99)};
	diff.step_cpu(slots, bkg, 1e-8, rngs);

	int moved_y {};
	for (int i {}; i < 300; ++i)
	{
		EXPECT_EQ(slots.z()[i], 0.0);
		if (i < 200)
		{
			EXPECT_EQ(slots.y()[i], 0.0);
		}
		else if (slots.y()[i] != 0.0)
		{
			++moved_y;
		}
	}
	EXPECT_EQ(moved_y, 100);
}

// One normal is drawn per charged, alive particle and coefficient above
// 0, and none for the others: with one thread the generator ends where
// one that drew those normals does
TEST(AnomDiffusion, StepDraws)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	const auto bkg {Background::read_bkg(opts)};
	const AnomDiffusion::Diffusion diff {bkg, diff_options(opts, 1.0, 0.0),
		false};

	const int threads {omp_get_max_threads()};
	omp_set_num_threads(1);
	auto slots {point_slots(10, 0.025, 0.0, 0.0)};
	slots.set_q(3, 0);
	slots.set_state(7, 1);
	std::vector<pcg32> rngs {pcg32(5, 0)};
	diff.step_cpu(slots, bkg, 1e-8, rngs);
	omp_set_num_threads(threads);

	pcg32 ref(5, 0);
	for (int i {}; i < 8; ++i) ref.normal(0.0, 1.0);
	EXPECT_EQ(rngs[0].normal(0.0, 1.0), ref.normal(0.0, 1.0));
	EXPECT_EQ(rngs[0].next_double(), ref.next_double());
}

// Bent slab, without the random part: the step is the geometric drift,
// D_r dt / R outward, interpolated to the particle (to the accuracy of
// the differences in phi, see FieldsBentSlab)
TEST(AnomDiffusion, StepDriftBentSlab)
{
	Options::Options opts {};
	opts.set_bkg_source("slab");
	opts.set_slab_major_radius(1.0);
	const auto bkg {Background::read_bkg(opts)};
	const double D_r {0.5};
	const double dt {1e-7};
	const AnomDiffusion::Diffusion diff {bkg, diff_options(opts, D_r, 0.0,
		dt), false};

	for (const double R : {0.98, 1.0, 1.013, 1.02})
	{
		double dc[3];
		AnomDiffusion::step_one(diff.view(), bkg.get_zones().view(), 0, R,
			0.003, 0.4, dt, 0.0, 0.0, dc);
		EXPECT_NEAR(dc[0] / (D_r * dt / R), 1.0, 1.7e-3) << "R = " << R;
		EXPECT_NEAR(dc[1], 0.0, 1e-15);
		EXPECT_NEAR(dc[2], 0.0, 1e-15);
	}
}
