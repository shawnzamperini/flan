/*
* Tests for reading a SOLEDGE3X mesh (read_s3xe.cpp): the zones and their
* faces, the geometry, the magnetic field and the wall mask, on a small
* mesh with a circular cross-section written by the test (see
* s3x_test_files.h), where everything is known analytically.
*/

#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <unistd.h>
#include <vector>

#include "background.h"
#include "braginskii.h"
#include "boris.h"
#include "constants.h"
#include "options.h"
#include "output.h"
#include "read_s3xe.h"
#include "multizone_cases.h"
#include "s3x_test_files.h"
#include "utilities.h"
#include "zones.h"

namespace
{
	/// The readers' details (reference values, the ghost-cell table, the
	/// face flux constant, conduction coefficients) are printed at
	/// verbose, and some tests check them
	class VerboseOutput : public ::testing::Environment
	{
	public:
		void SetUp() override {Output::set_level(Output::Level::verbose);}
	};
	[[maybe_unused]] const auto* const verbose_output
		{::testing::AddGlobalTestEnvironment(new VerboseOutput)};

	/// The output with each run of spaces and newlines made one space, so
	/// a phrase can be found wherever wrapping broke its lines
	std::string flat(const std::string& out)
	{
		std::string f {};
		bool space {};
		for (const char c : out)
		{
			const bool blank {c == ' ' || c == '\n'};
			if (blank && space) continue;
			f += blank ? ' ' : c;
			space = blank;
		}
		return f;
	}
}


namespace
{
	using S3XTest::pi;
	using Vec3 = std::array<double, 3>;

	// Unique path in the temp directory, removed by the fixture
	std::string temp_path(const std::string& name)
	{
		return (std::filesystem::temp_directory_path() / ("flan_test_"
			+ name + "_" + std::to_string(getpid()) + ".h5")).string();
	}

	// Cylindrical unit vectors in the Cartesian frame, with SOLEDGE3X's
	// phi going clockwise seen from above, since SOLEDGE3X's (R, Z, phi)
	// is right-handed
	Vec3 R_hat(double phi) {return {std::cos(phi), -std::sin(phi), 0.0};}
	Vec3 phi_hat(double phi) {return {-std::sin(phi), -std::cos(phi), 0.0};}

	class ReadS3XE : public testing::Test
	{
	protected:
		S3XTest::TestMesh m_mesh {};
		std::string m_path {temp_path("s3x_mesh")};

		void TearDown() override {std::filesystem::remove(m_path);}

		// Writes the mesh and loads it into a background with nframes
		// frames
		Background::Background load(int nframes = 2)
		{
			S3XTest::write_mesh(m_path, m_mesh);
			auto mesh {S3X::read_mesh(m_path, m_mesh.nphi)};
			Background::Background bkg {};
			std::vector<double> times(nframes);
			for (int t {}; t < nframes; ++t) times[t] = t;
			bkg.move_into_times(times);
			auto zones {mesh.zones};
			bkg.move_into_zones(zones);
			const auto geom {S3X::to_axisym(mesh)};
			Axisym::calc_geometry(geom, bkg);
			Axisym::calc_bfield(geom, nframes, bkg);
			S3X::load_chi(mesh, bkg);
			return bkg;
		}

		// Normalized r and theta at the center of a cell, for the analytic
		// expectations
		double r_center(int zone, int i)
		{
			return 0.5 * (S3XTest::corner_r(m_mesh, zone, i)
				+ S3XTest::corner_r(m_mesh, zone, i + 1));
		}

		double theta_center(int zone, int j)
		{
			return 0.5 * (S3XTest::corner_theta(m_mesh, zone, j)
				+ S3XTest::corner_theta(m_mesh, zone, j + 1));
		}
	};
}

// The zones, their sizes and faces come from the file, including how many
// there are
TEST_F(ReadS3XE, Zones)
{
	S3XTest::write_mesh(m_path, m_mesh);
	const auto mesh {S3X::read_mesh(m_path, m_mesh.nphi)};
	const auto& zones {mesh.zones};

	ASSERT_EQ(zones.get_nzones(), 3);
	EXPECT_EQ(zones.get_ghost(), 2);
	EXPECT_EQ(zones.get_nx(0), 12);
	EXPECT_EQ(zones.get_nx(2), 8);
	EXPECT_EQ(zones.get_ny(1), 40);
	EXPECT_EQ(zones.get_nz(0), 6);
	EXPECT_DOUBLE_EQ(zones.get_x_max(2), 8.0);
	EXPECT_DOUBLE_EQ(zones.get_y_max(0), 40.0);
	EXPECT_DOUBLE_EQ(zones.get_z_max(0), 2.0 * pi);
	EXPECT_DOUBLE_EQ(zones.get_z(0)[0], 2.0 * pi / 12.0);

	using Zones::face_absorbing, Zones::face_core, Zones::face_wall;
	EXPECT_EQ(zones.get_face(0, Zones::xmin), face_core);
	EXPECT_EQ(zones.get_face(0, Zones::xmax), 2);
	EXPECT_EQ(zones.get_face(2, Zones::xmin), 0);
	EXPECT_EQ(zones.get_face(1, Zones::xmax), face_absorbing);
	EXPECT_EQ(zones.get_face(0, Zones::ymin), 1);
	EXPECT_EQ(zones.get_face(0, Zones::ymax), 1);
	EXPECT_EQ(zones.get_face(2, Zones::ymin), face_wall);
	EXPECT_EQ(zones.get_face(2, Zones::ymax), face_wall);
	EXPECT_EQ(zones.get_face(2, Zones::xmax), face_absorbing);
	EXPECT_EQ(zones.get_face(1, Zones::zmin), 1);
	EXPECT_EQ(zones.get_core_zones(), (std::vector<int> {0, 1}));

	EXPECT_DOUBLE_EQ(mesh.R0, 1.7);
	EXPECT_DOUBLE_EQ(mesh.a0, 0.5);
	EXPECT_DOUBLE_EQ(mesh.B0, 2.0);
}

// Cell centers are in meters, with (R, Z, phi) right-handed
TEST_F(ReadS3XE, Positions)
{
	const auto bkg {load()};
	for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
		{{0, 0, 0, 0}, {1, 5, 17, 3}, {2, 7, 39, 5}})
	{
		const double R {S3XTest::cell_R(m_mesh, zone, i, j)};
		const double phi {bkg.get_z(zone)[k]};
		double Z {};
		for (int di {}; di < 2; ++di)
		for (int dj {}; dj < 2; ++dj)
		{
			Z += 0.25 * m_mesh.a0 * S3XTest::corner_r(m_mesh, zone, i + di)
				* std::sin(S3XTest::corner_theta(m_mesh, zone, j + dj));
		}
		EXPECT_NEAR(bkg.get_X()(zone, i, j, k), R * std::cos(phi), 1e-12);
		EXPECT_NEAR(bkg.get_Y()(zone, i, j, k), -R * std::sin(phi), 1e-12);
		EXPECT_NEAR(bkg.get_Z()(zone, i, j, k), Z, 1e-12);
	}

	// Cell corners too
	const int nt {m_mesh.ntheta};
	EXPECT_NEAR(bkg.get_grid_X()(0, 0, 0, 0),
		m_mesh.R0 + m_mesh.a0 * m_mesh.r_in, 1e-12);
	EXPECT_NEAR(bkg.get_grid_Z()(2, 8, nt / 2, 0), m_mesh.a0 * m_mesh.r_out,
		1e-12);
}

// The reciprocal basis and Jacobian match the analytic ones of the
// circular cross-section, to within the error of the straight-sided cells:
// grad x = r_hat / (a0 dr), grad y = theta_hat / (a0 r dtheta), grad z =
// phi_hat / R and |J| = (a0 dr) (a0 r dtheta) R
TEST_F(ReadS3XE, BasisAndJacobian)
{
	const auto bkg {load()};
	const double dtheta {pi / m_mesh.ntheta};
	for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
		{{0, 3, 7, 0}, {1, 11, 25, 2}, {2, 0, 0, 5}, {2, 4, 31, 1}})
	{
		const double dr {S3XTest::corner_r(m_mesh, zone, 1)
			- S3XTest::corner_r(m_mesh, zone, 0)};
		const double r {r_center(zone, i)};
		const double th {theta_center(zone, j)};
		const double phi {bkg.get_z(zone)[k]};
		const double R {S3XTest::cell_R(m_mesh, zone, i, j)};
		const Vec3 Rh {R_hat(phi)};
		const Vec3 r_hat {std::cos(th) * Rh[0], std::cos(th) * Rh[1],
			std::sin(th)};
		const Vec3 th_hat {-std::sin(th) * Rh[0], -std::sin(th) * Rh[1],
			std::cos(th)};
		const Vec3 ph {phi_hat(phi)};

		const std::array<Vec3, 3> want {{
			{r_hat[0] / (m_mesh.a0 * dr), r_hat[1] / (m_mesh.a0 * dr),
				r_hat[2] / (m_mesh.a0 * dr)},
			{th_hat[0] / (m_mesh.a0 * r * dtheta), th_hat[1] / (m_mesh.a0
				* r * dtheta), th_hat[2] / (m_mesh.a0 * r * dtheta)},
			{ph[0] / R, ph[1] / R, 0.0}}};
		const std::array<std::array<double, 3>, 3> got {{
			{bkg.get_dxdX()(zone, i, j, k), bkg.get_dxdY()(zone, i, j, k),
				bkg.get_dxdZ()(zone, i, j, k)},
			{bkg.get_dydX()(zone, i, j, k), bkg.get_dydY()(zone, i, j, k),
				bkg.get_dydZ()(zone, i, j, k)},
			{bkg.get_dzdX()(zone, i, j, k), bkg.get_dzdY()(zone, i, j, k),
				bkg.get_dzdZ()(zone, i, j, k)}}};

		for (int d {}; d < 3; ++d)
		{
			const double scale {std::hypot(want[d][0], want[d][1],
				want[d][2])};
			for (int c {}; c < 3; ++c)
			{
				// grad phi is exact, the others are within the chord error
				const double tol {(d == 2 ? 1e-12 : 2e-3) * scale};
				EXPECT_NEAR(got[d][c], want[d][c], tol) << "zone " << zone
					<< " cell (" << i << ", " << j << ", " << k << ") grad "
					<< "xyz"[d] << " component " << c;
			}
		}

		const double J {(m_mesh.a0 * dr) * (m_mesh.a0 * r * dtheta) * R};
		EXPECT_NEAR(bkg.get_J()(zone, i, j, k), J, 2e-3 * J);
	}
}

// Geometry ghost cells come from the zone across the face
TEST_F(ReadS3XE, GeometryGhosts)
{
	const auto bkg {load()};

	// Zone 1's psi+ ghost is zone 3's first psi cell
	EXPECT_DOUBLE_EQ(bkg.get_X()(0, 12, 9, 2), bkg.get_X()(2, 0, 9, 2));
	EXPECT_DOUBLE_EQ(bkg.get_dxdZ()(0, 13, 9, 2),
		bkg.get_dxdZ()(2, 1, 9, 2));

	// Around the ring in theta, and periodic in phi
	EXPECT_DOUBLE_EQ(bkg.get_Z()(0, 4, 40, 0), bkg.get_Z()(1, 4, 0, 0));
	EXPECT_DOUBLE_EQ(bkg.get_Y()(1, 4, -1, 0), bkg.get_Y()(0, 4, 39, 0));
	EXPECT_DOUBLE_EQ(bkg.get_Y()(1, 4, 5, -1), bkg.get_Y()(1, 4, 5, 5));
}

// B is B0 R0 / R in the phi direction, the same in every time frame, and
// grad |B| = -B0 R0 / R^2 R_hat. The gradient is a central difference
// inside the zones and across shared faces, and one-sided at the outer
// boundary.
TEST_F(ReadS3XE, MagneticField)
{
	const int nframes {3};
	const auto bkg {load(nframes)};
	const double B0R0 {m_mesh.B0 * m_mesh.R0};

	for (const auto [zone, i, j, k, tol] : std::vector<std::tuple<int, int,
		int, int, double>> {{0, 5, 10, 1, 3e-3}, {0, 11, 3, 4, 3e-3},
		{2, 0, 20, 0, 3e-3}, {1, 6, 39, 2, 3e-3}, {2, 7, 15, 3, 6e-2}})
	{
		const double R {S3XTest::cell_R(m_mesh, zone, i, j)};
		const double phi {bkg.get_z(zone)[k]};
		const Vec3 ph {phi_hat(phi)};
		const Vec3 Rh {R_hat(phi)};
		for (int t {}; t < nframes; ++t)
		{
			EXPECT_NEAR(bkg.get_bX()(zone, t, i, j, k), B0R0 / R * ph[0],
				1e-12);
			EXPECT_NEAR(bkg.get_bY()(zone, t, i, j, k), B0R0 / R * ph[1],
				1e-12);
			EXPECT_NEAR(bkg.get_bZ()(zone, t, i, j, k), 0.0, 1e-12);
			EXPECT_NEAR(bkg.get_bmag()(zone, t, i, j, k), B0R0 / R, 1e-12);

			const double grad {B0R0 / (R * R)};
			EXPECT_NEAR(bkg.get_gradbX()(zone, t, i, j, k), -grad * Rh[0],
				tol * grad) << zone << " " << i << " " << j;
			EXPECT_NEAR(bkg.get_gradbY()(zone, t, i, j, k), -grad * Rh[1],
				tol * grad) << zone << " " << i << " " << j;
			EXPECT_NEAR(bkg.get_gradbZ()(zone, t, i, j, k), 0.0,
				tol * grad) << zone << " " << i << " " << j;
		}
	}
}

// chi is loaded in every toroidal plane
TEST_F(ReadS3XE, Chi)
{
	const auto bkg {load()};
	for (int k {}; k < m_mesh.nphi; ++k)
	{
		EXPECT_DOUBLE_EQ(bkg.get_chi()(2, 7, 3, k), 1.0);
		EXPECT_DOUBLE_EQ(bkg.get_chi()(2, 6, 3, k), 0.0);
		EXPECT_DOUBLE_EQ(bkg.get_chi()(0, 11, 3, k), 0.0);
	}
}

// The wall outline is read in meters, as written, and a mesh file without
// one has no outlines
TEST_F(ReadS3XE, Walls)
{
	S3XTest::write_mesh(m_path, m_mesh);
	const auto mesh {S3X::read_mesh(m_path, m_mesh.nphi)};
	ASSERT_EQ(mesh.walls.size(), 1u);
	const auto& wall {mesh.walls[0]};
	ASSERT_EQ(wall.R.size(), static_cast<std::size_t>(m_mesh.wall_points + 1));
	ASSERT_EQ(wall.Z.size(), wall.R.size());
	const double r {m_mesh.a0 * S3XTest::wall_r(m_mesh)};
	EXPECT_DOUBLE_EQ(wall.R.front(), m_mesh.R0 + r);
	EXPECT_DOUBLE_EQ(wall.Z.front(), 0.0);
	EXPECT_NEAR(wall.R.back(), wall.R.front(), 1e-12);
	EXPECT_NEAR(wall.Z.back(), wall.Z.front(), 1e-12);

	S3XTest::TestMesh no_walls {m_mesh};
	no_walls.write_walls = false;
	S3XTest::write_mesh(m_path, no_walls);
	EXPECT_TRUE(S3X::read_mesh(m_path, m_mesh.nphi).walls.empty());
}

// The number of toroidal planes comes from the plasma file, and every zone
// must have the same
TEST_F(ReadS3XE, Nphi)
{
	const std::string plasma {temp_path("s3x_plasma")};
	S3XTest::write_nphi_only(plasma, m_mesh, m_mesh.nphi);
	EXPECT_EQ(S3X::read_nphi(plasma), m_mesh.nphi);

	S3XTest::write_nphi_only(plasma, m_mesh, m_mesh.nphi + 1);
	EXPECT_EXIT(S3X::read_nphi(plasma),
		testing::ExitedWithCode(EXIT_FAILURE), "zone 3 has Nphi = 7");
	std::filesystem::remove(plasma);
}

// Inconsistent mesh files stop the run with a message saying what's wrong
TEST_F(ReadS3XE, BadMeshes)
{
	auto expect_fail = [&](const S3XTest::TestMesh& bad,
		const std::string& message)
	{
		S3XTest::write_mesh(m_path, bad);
		EXPECT_EXIT(S3X::read_mesh(m_path, bad.nphi),
			testing::ExitedWithCode(EXIT_FAILURE), message);
	};

	S3XTest::TestMesh bad {m_mesh};
	bad.neighbors_cols = 4;
	expect_fail(bad, "/neighbors .* has shape \\(6, 4\\), but should have "
		"shape \\(6, 3\\)");

	bad = m_mesh;
	bad.nzones_written = 4;
	expect_fail(bad, "/neighbors .* should have shape \\(6, 4\\)");

	bad = m_mesh;
	bad.skip_zone3 = true;
	expect_fail(bad, "/zone3/Npsi .* does not exist");

	bad = m_mesh;
	bad.bad_code = -5;
	expect_fail(bad, "zone 3 has neighbor code -5");

	bad = m_mesh;
	bad.mesh_nphi = 4;
	expect_fail(bad, "Only axisymmetric meshes");

	bad = m_mesh;
	bad.corner_extra = 1;
	expect_fail(bad, "/zone1/Rcorners .* has shape \\(14, 41, 1\\)");
}

// The reference values are read from their file and must agree with the
// mesh on R0, a0 and B0
TEST_F(ReadS3XE, Reference)
{
	const std::string ref_path {temp_path("s3x_ref")};
	S3XTest::write_mesh(m_path, m_mesh);
	const auto mesh {S3X::read_mesh(m_path, m_mesh.nphi)};

	S3XTest::write_reference(ref_path, m_mesh);
	const auto ref {S3X::read_reference(ref_path)};
	EXPECT_DOUBLE_EQ(ref.n0, 1e19);
	EXPECT_DOUBLE_EQ(ref.T0, 100.0);
	EXPECT_DOUBLE_EQ(ref.c0, 98227.0);
	EXPECT_DOUBLE_EQ(ref.tau0, 5.23951e-9);
	EXPECT_DOUBLE_EQ(ref.phi0, 100.0);
	S3X::check_reference(ref, mesh);

	S3XTest::write_reference(ref_path, m_mesh, 2.5);
	const auto other {S3X::read_reference(ref_path)};
	EXPECT_EXIT(S3X::check_reference(other, mesh),
		testing::ExitedWithCode(EXIT_FAILURE), "B0 is 2.5.* same case");

	S3XTest::write_reference(ref_path, m_mesh, 0.0, -1.0);
	EXPECT_EXIT(S3X::read_reference(ref_path),
		testing::ExitedWithCode(EXIT_FAILURE), "/T0 .* should be positive");
	std::filesystem::remove(ref_path);
}


// -------------------------------------------------------------------------
// Plasma frames and the whole reader
// -------------------------------------------------------------------------

namespace
{
	// A directory with the test mesh, reference file and two plasma frames,
	// read with S3X::read_s3xe
	class ReadS3XEPlasma : public testing::Test
	{
	protected:
		S3XTest::TestMesh m_mesh {};
		std::filesystem::path m_dir {std::filesystem::temp_directory_path()
			/ ("flan_test_s3x_" + std::to_string(getpid()))};
		std::array<S3XTest::TestFrame, 2> m_frames {};

		void SetUp() override
		{
			std::filesystem::create_directories(m_dir);
			m_frames[0].tsimu = 1.0e7;
			m_frames[1].tsimu = 1.0e7 + 1000.0;
		}

		void TearDown() override {std::filesystem::remove_all(m_dir);}

		// Writes the files with the current m_frames
		void write_files()
		{
			const std::string mesh_path {(m_dir / "mesh_S3X.h5").string()};
			S3XTest::write_mesh(mesh_path, m_mesh);
			S3XTest::write_reference((m_dir / "refParam_raptorX.h5")
				.string(), m_mesh);
			const auto mesh {S3X::read_mesh(mesh_path, m_mesh.nphi)};
			for (int t {}; t < 2; ++t)
			{
				char name[32];
				std::snprintf(name, sizeof(name), "plasma_%05d.h5", t);
				S3XTest::write_plasma((m_dir / name).string(), m_mesh,
					mesh.zones, t, m_frames[t]);
			}
		}

		Options::Options options()
		{
			Options::Options opts {};
			opts.set_s3x_dir(m_dir.string());
			opts.set_s3x_frame_start(0);
			opts.set_s3x_frame_end(1);
			return opts;
		}

		Background::Background read()
		{
			write_files();
			return S3X::read_s3xe(options());
		}
	};

	constexpr double n0 {1e19};
	constexpr double T0 {100.0};
	constexpr double c0 {98227.0};
	constexpr double tau0 {5.23951e-9};
	constexpr double phi0 {100.0};
}

// Densities, temperatures and potential are unnormalized with the
// reference values, in every zone and frame, and so are the times. The
// masses come from the plasma file.
TEST_F(ReadS3XEPlasma, Plasma)
{
	const auto bkg {read()};
	ASSERT_EQ(bkg.get_nzones(), 3);
	EXPECT_DOUBLE_EQ(bkg.get_times()[0], 1.0e7 * tau0);
	EXPECT_DOUBLE_EQ(bkg.get_times()[1], (1.0e7 + 1000.0) * tau0);
	EXPECT_DOUBLE_EQ(bkg.get_elec_mass_amu(), 0.00054858);
	EXPECT_DOUBLE_EQ(bkg.get_ion_mass_amu(), 2.014);

	for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
		{{0, 0, 0, 0}, {1, 6, 21, 3}, {2, 7, 39, 5}})
	for (int t {}; t < 2; ++t)
	{
		const double R {S3XTest::cell_R(m_mesh, zone, i, j)};
		const double Z {S3XTest::cell_Z(m_mesh, zone, i, j)};
		EXPECT_DOUBLE_EQ(bkg.get_ne()(zone, t, i, j, k),
			S3XTest::test_ne(R, Z, t) * n0);
		EXPECT_DOUBLE_EQ(bkg.get_te()(zone, t, i, j, k),
			S3XTest::test_te(R, Z, t) * T0);
		EXPECT_DOUBLE_EQ(bkg.get_ti()(zone, t, i, j, k),
			S3XTest::test_ti(R, Z, t) * T0);
		EXPECT_DOUBLE_EQ(bkg.get_vp()(zone, t, i, j, k),
			S3XTest::test_phi(R, Z, t) * phi0);
	}

	// Ghost cells come from the zone across the face
	EXPECT_DOUBLE_EQ(bkg.get_ne()(0, 1, 12, 5, 2), bkg.get_ne()(2, 1, 0, 5, 2));
}

// E = -grad vp = -0.5 phi0 Z_hat, to within the error of the curved grid.
// The flow is u_par b + E x B / B^2 + Ti (B x grad B) / B^3, with
// u_par = 0.3 c0.
TEST_F(ReadS3XEPlasma, EfieldAndFlows)
{
	const auto bkg {read()};
	const double E_want {0.5 * phi0};
	for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
		{{0, 5, 10, 1}, {0, 11, 3, 4}, {2, 0, 20, 0}, {1, 6, 39, 2},
		{2, 7, 15, 3}, {1, 0, 7, 5}})
	for (int t {}; t < 2; ++t)
	{
		EXPECT_NEAR(bkg.get_eX()(zone, t, i, j, k), 0.0, 5e-3 * E_want)
			<< zone << " " << i << " " << j;
		EXPECT_NEAR(bkg.get_eY()(zone, t, i, j, k), 0.0, 5e-3 * E_want)
			<< zone << " " << i << " " << j;
		EXPECT_NEAR(bkg.get_eZ()(zone, t, i, j, k), -E_want, 5e-3 * E_want)
			<< zone << " " << i << " " << j;

		const Vec3 E {bkg.get_eX()(zone, t, i, j, k),
			bkg.get_eY()(zone, t, i, j, k), bkg.get_eZ()(zone, t, i, j, k)};
		EXPECT_DOUBLE_EQ(bkg.get_emag()(zone, t, i, j, k),
			std::hypot(E[0], E[1], E[2]));

		const Vec3 B {bkg.get_bX()(zone, t, i, j, k),
			bkg.get_bY()(zone, t, i, j, k), bkg.get_bZ()(zone, t, i, j, k)};
		const Vec3 gB {bkg.get_gradbX()(zone, t, i, j, k),
			bkg.get_gradbY()(zone, t, i, j, k),
			bkg.get_gradbZ()(zone, t, i, j, k)};
		const double Ti {bkg.get_ti()(zone, t, i, j, k)};
		const double B2 {B[0] * B[0] + B[1] * B[1] + B[2] * B[2]};
		const double Bm {std::sqrt(B2)};
		const Vec3 ExB {E[1] * B[2] - E[2] * B[1], E[2] * B[0] - E[0] * B[2],
			E[0] * B[1] - E[1] * B[0]};
		const Vec3 BxgB {B[1] * gB[2] - B[2] * gB[1],
			B[2] * gB[0] - B[0] * gB[2], B[0] * gB[1] - B[1] * gB[0]};
		const Vec3 u {bkg.get_uX()(zone, t, i, j, k),
			bkg.get_uY()(zone, t, i, j, k), bkg.get_uZ()(zone, t, i, j, k)};
		for (int c {}; c < 3; ++c)
		{
			const double want {0.3 * c0 * B[c] / Bm + ExB[c] / B2
				+ Ti * BxgB[c] / (B2 * Bm)};
			EXPECT_NEAR(u[c], want, 1e-9 * c0);
		}

		// The drifts are perpendicular to B, so u . b is u_par
		EXPECT_NEAR((u[0] * B[0] + u[1] * B[1] + u[2] * B[2]) / Bm,
			0.3 * c0, 1e-9 * c0);
	}
}

// The ghost cells in the files are the ones fill_ghosts would give, so the
// report shows no differences, along with the reference values
TEST_F(ReadS3XEPlasma, Messages)
{
	write_files();
	testing::internal::CaptureStdout();
	S3X::read_s3xe(options());
	const std::string out {flat(testing::internal::GetCapturedStdout())};
	EXPECT_NE(out.find("n0 = 1e19 m^-3, T0 = 100 eV, c0 = 98227 m/s"),
		std::string::npos) << out;
	EXPECT_NE(out.find("Ghost cells match SOLEDGE3X's across zone faces"),
		std::string::npos) << out;
	EXPECT_NE(out.find(" ne 0 0 0 0 "), std::string::npos) << out;
	EXPECT_NE(out.find(" u_par 0 0 0 0 "), std::string::npos) << out;
}

// The electron and ion parallel conductive heat fluxes come back from the
// phi-face fluxes: the energy carried by the flow is taken out, the face
// constant C is fitted, and the result is unnormalized with n0 c0 T0 e.
// The two species are read from their own groups, with their own masses.
TEST_F(ReadS3XEPlasma, HeatFlux)
{
	// With s3x_heat_flux = "off" there's no heat flux, and a message says
	// so. (Without face fluxes, "auto" would use the conduction.)
	write_files();
	auto opts_off {options()};
	opts_off.set_s3x_heat_flux("off");
	testing::internal::CaptureStdout();
	auto bkg {S3X::read_s3xe(opts_off)};
	std::string out {flat(testing::internal::GetCapturedStdout())};
	EXPECT_TRUE(bkg.get_q_par_i().get_data().empty());
	EXPECT_TRUE(bkg.get_q_par_e().get_data().empty());
	EXPECT_NE(out.find("Heat fluxes off, so no thermal force"),
		std::string::npos) << out;
	EXPECT_EQ(bkg.interp_q_par_i(2, bkg.get_times()[0], 3.5, 10.5, 1.0),
		0.0);
	EXPECT_EQ(bkg.interp_q_par_e(2, bkg.get_times()[0], 3.5, 10.5, 1.0),
		0.0);

	// With them, q_par is recovered in every zone and frame, and C is
	// printed next to -2 pi c0 / a0
	for (auto& f : m_frames) f.face_fluxes = true;
	write_files();
	testing::internal::CaptureStdout();
	bkg = S3X::read_s3xe(options());
	out = flat(testing::internal::GetCapturedStdout());
	for (const std::string sp : {"spec0", "spec1"})
	{
		EXPECT_NE(out.find("fitted constant C = -1.2"), std::string::npos)
			<< out;
		EXPECT_NE(out.find(" from " + sp + ", against -2 pi c0 / a0 = "),
			std::string::npos) << out;
	}
	EXPECT_EQ(out.find("Warning:"), std::string::npos) << out;

	const double q0 {n0 * c0 * T0 * Constants::ev_to_j};
	auto check = [&](const Background::Background& b)
	{
		for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
			{{0, 0, 0, 0}, {1, 6, 21, 3}, {2, 3, 39, 5}, {2, 7, 10, 2}})
		for (int t {}; t < 2; ++t)
		{
			const double R {S3XTest::cell_R(m_mesh, zone, i, j)};
			const double Z {S3XTest::cell_Z(m_mesh, zone, i, j)};
			const double want {S3XTest::test_q_par(R, Z, t) * q0};
			EXPECT_NEAR(b.get_q_par_i()(zone, t, i, j, k), want,
				1e-9 * std::abs(want)) << zone << " " << i << " " << j;
			const double want_e {S3XTest::test_q_par_e(R, Z, t) * q0};
			EXPECT_NEAR(b.get_q_par_e()(zone, t, i, j, k), want_e,
				1e-9 * std::abs(want_e)) << zone << " " << i << " " << j;
		}

		// Ghost cells are filled from the zone across the face
		EXPECT_DOUBLE_EQ(b.get_q_par_i()(0, 1, 12, 5, 2),
			b.get_q_par_i()(2, 1, 0, 5, 2));

		// At a cell center, interpolating gives the cell's value
		const double x {3.5};
		const double y {10.5};
		const double zc {b.get_zones().get_z(2)[1]};
		EXPECT_NEAR(b.interp_q_par_i(2, b.get_times()[1], x, y, zc),
			b.get_q_par_i()(2, 1, 3, 10, 1),
			1e-9 * std::abs(b.get_q_par_i()(2, 1, 3, 10, 1)));
		EXPECT_NEAR(b.interp_q_par_e(2, b.get_times()[1], x, y, zc),
			b.get_q_par_e()(2, 1, 3, 10, 1),
			1e-9 * std::abs(b.get_q_par_e()(2, 1, 3, 10, 1)));
	};
	check(bkg);

	// With the thermal force off, a C far from -2 pi c0 / a0 gives a
	// warning, but since C is fitted, q_par is still right. So does the
	// opposite sign.
	for (auto& f : m_frames) f.flux_C = 3.0 * 2.0 * S3XTest::pi * c0 / 0.5;
	write_files();
	auto opts {options()};
	opts.set_imp_thermal_force("off");
	testing::internal::CaptureStdout();
	bkg = S3X::read_s3xe(opts);
	out = flat(testing::internal::GetCapturedStdout());
	EXPECT_NE(out.find("Warning: The face flux constant fitted to"),
		std::string::npos) << out;
	check(bkg);

	// With it on (the default), the heat flux is used, so that C stops the
	// run instead
	EXPECT_EXIT(S3X::read_s3xe(options()),
		testing::ExitedWithCode(EXIT_FAILURE),
		"is more than 5% from -2 pi c0 / a0");

	// Every frame needs them, or none
	m_frames[1].face_fluxes = false;
	write_files();
	EXPECT_EXIT(S3X::read_s3xe(opts),
		testing::ExitedWithCode(EXIT_FAILURE), "plasma_00001.h5 doesn't "
		"have the spec0 fluxes on the phi faces");
}

// Problems with the frames stop the run with a message saying what's
// wrong
TEST_F(ReadS3XEPlasma, BadFrames)
{
	auto expect_fail = [&](const std::string& message)
	{
		write_files();
		EXPECT_EXIT(S3X::read_s3xe(options()),
			testing::ExitedWithCode(EXIT_FAILURE), message);
	};

	// The last frame before the first
	write_files();
	auto opts {options()};
	opts.set_s3x_frame_start(1);
	opts.set_s3x_frame_end(0);
	EXPECT_EXIT(S3X::read_s3xe(opts), testing::ExitedWithCode(EXIT_FAILURE),
		"s3x_frame_end \\(0\\) is before s3x_frame_start \\(1\\)");

	// A frame that doesn't exist
	opts.set_s3x_frame_start(0);
	opts.set_s3x_frame_end(2);
	EXPECT_EXIT(S3X::read_s3xe(opts), testing::ExitedWithCode(EXIT_FAILURE),
		"plasma_00002.h5 does not exist");

	m_frames[1].tsimu = m_frames[0].tsimu;
	expect_fail("times don't increase");
	SetUp();

	m_frames[1].nzones_written = 4;
	expect_fail("plasma_00001.h5 has 4 zones, but the mesh has 3");
	m_frames[1].nzones_written = 3;

	m_frames[0].nghosts = 3;
	expect_fail("has 3 ghost cells on a side, but Flan expects 2");
	m_frames[0].nghosts = 2;

	m_frames[1].extra_theta = 1;
	expect_fail("/zone2/spec0/n .* has shape \\(16, 45, 10\\), but should "
		"have shape \\(16, 44, 10\\)");
}

// One plasma file gives a steady background with one time frame, the same
// as that frame of a two-frame read: either one numbered frame
// (s3x_frame_start = s3x_frame_end) or a named file (s3x_plasma_file). The
// mesh and reference file can be given by full path, from elsewhere.
TEST_F(ReadS3XEPlasma, SteadyOneFile)
{
	const auto both {read()};

	// A named file in another directory, with the mesh and reference
	// given by full path
	const std::filesystem::path other {m_dir / "steady"};
	std::filesystem::create_directories(other);
	std::filesystem::copy_file(m_dir / "plasma_00001.h5",
		other / "plasmaFinal.h5");
	Options::Options named {options()};
	named.set_s3x_dir(other.string());
	named.set_s3x_plasma_file("plasmaFinal.h5");
	named.set_s3x_mesh_file((m_dir / "mesh_S3X.h5").string());
	named.set_s3x_ref_file((m_dir / "refParam_raptorX.h5").string());

	Options::Options numbered {options()};
	numbered.set_s3x_frame_start(1);
	numbered.set_s3x_frame_end(1);

	for (const auto& opts : {named, numbered})
	{
		const auto bkg {S3X::read_s3xe(opts)};
		ASSERT_EQ(bkg.get_times().size(), 1u);
		EXPECT_DOUBLE_EQ(bkg.get_times()[0], both.get_times()[1]);
		EXPECT_EQ(bkg.get_t_min(), bkg.get_t_max());
		for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
			{{0, 0, 0, 0}, {1, 6, 21, 3}, {2, 7, 39, 5}})
		{
			EXPECT_DOUBLE_EQ(bkg.get_ne()(zone, 0, i, j, k),
				both.get_ne()(zone, 1, i, j, k));
			EXPECT_DOUBLE_EQ(bkg.get_te()(zone, 0, i, j, k),
				both.get_te()(zone, 1, i, j, k));
			EXPECT_DOUBLE_EQ(bkg.get_eX()(zone, 0, i, j, k),
				both.get_eX()(zone, 1, i, j, k));
			EXPECT_DOUBLE_EQ(bkg.get_uZ()(zone, 0, i, j, k),
				both.get_uZ()(zone, 1, i, j, k));
			EXPECT_DOUBLE_EQ(bkg.get_bmag()(zone, 0, i, j, k),
				both.get_bmag()(zone, 1, i, j, k));
		}
	}

	// A named file that doesn't exist
	named.set_s3x_plasma_file("nothere.h5");
	EXPECT_EXIT(S3X::read_s3xe(named), testing::ExitedWithCode(EXIT_FAILURE),
		"nothere.h5 does not exist");
}

// The push on a steady background (one frame) uses that frame's fields at
// any time: the same velocities as on the two-frame background for
// particles exactly at that frame's time (where the time weight is 0),
// and the same again for particles at times far from it, which the time
// interpolation must not extrapolate to (or divide by a frame spacing of
// 0).
TEST(ReadS3XESteady, PushUsesTheOneFrame)
{
	const auto dir {std::filesystem::temp_directory_path()
		/ ("flan_test_s3x_steady_push_" + std::to_string(getpid()))};
	const Background::Background two {MultiZone::s3x_background(dir)};
	const Background::Background one {MultiZone::s3x_background(dir, 1, 1)};
	std::filesystem::remove_all(dir);
	ASSERT_EQ(one.get_times().size(), 1u);
	const double t1 {two.get_times()[1]};

	// Particles in every zone, at the second frame's time
	Slots::Slots base {MultiZone::spread_particles(one, 100, 3)};
	for (int i {}; i < base.N(); ++i) base.set_t(i, t1);
	Slots::Slots ref {base};
	for (int i {}; i < ref.N(); ++i) ref.set_tidx(i, 1);

	const Options::Options opts {};
	const double dt {1e-8};
	Boris::update_velocity_cpu(ref, two, opts, dt);

	for (const double t : {t1, 0.0, 10.0 * t1})
	{
		Slots::Slots s {base};
		for (int i {}; i < s.N(); ++i) s.set_t(i, t);
		Boris::update_velocity_cpu(s, one, opts, dt);
		for (int i {}; i < s.N(); ++i)
		{
			ASSERT_TRUE(std::isfinite(s.vX()[i])) << "t " << t << " i " << i;
			EXPECT_NEAR(s.vX()[i], ref.vX()[i], 1e-9 * 1e4);
			EXPECT_NEAR(s.vY()[i], ref.vY()[i], 1e-9 * 1e4);
			EXPECT_NEAR(s.vZ()[i], ref.vZ()[i], 1e-9 * 1e4);
		}
	}

	// interp_vec4d too
	const auto& zones {one.get_zones()};
	for (const double t : {0.0, t1, 10.0 * t1})
	{
		const double x {0.5 * (zones.get_min(1, 0) + zones.get_max(1, 0))};
		const double y {0.3 * zones.get_min(1, 1) + 0.7 * zones.get_max(1, 1)};
		const double z {zones.get_min(1, 2)};
		const std::vector<double> t_one(one.get_times().begin(),
			one.get_times().end());
		const std::vector<double> t_two(two.get_times().begin(),
			two.get_times().end());
		EXPECT_DOUBLE_EQ(Utilities::interp_vec4d(one.get_ne(), 1, zones,
			t_one, t, x, y, z), Utilities::interp_vec4d(two.get_ne(), 1,
			two.get_zones(), t_two, t1, x, y, z));
	}
}

// A 2D save (one toroidal plane, no ghost cells in phi) reads the same as
// the same plasma written with the phi ghost cells, heat fluxes from the
// phi face fluxes included: the reader makes the ghosts as the periodic
// copies of the plane. A phi ghost count other than 0 or
// Flan's 2 stops the run.
TEST_F(ReadS3XEPlasma, TwoDimensionalSave)
{
	m_mesh.nphi = 1;
	for (auto& f : m_frames) f.face_fluxes = true;
	const auto with_ghosts {read()};
	ASSERT_EQ(with_ghosts.get_zones().get_nz(0), 1);

	for (auto& f : m_frames) f.no_phi_ghosts = true;
	const auto without {read()};

	for (const auto* name : {"ne", "te", "ti", "vp", "eX", "eZ", "uX",
		"uZ"})
	{
		const std::string n {name};
		auto get = [&](const Background::Background& b)
			-> const Vectors::ZonedVector<double>&
		{
			if (n == "ne") return b.get_ne();
			if (n == "te") return b.get_te();
			if (n == "ti") return b.get_ti();
			if (n == "vp") return b.get_vp();
			if (n == "eX") return b.get_eX();
			if (n == "eZ") return b.get_eZ();
			if (n == "uX") return b.get_uX();
			return b.get_uZ();
		};
		const auto& a {get(with_ghosts).get_data()};
		const auto& b {get(without).get_data()};
		ASSERT_EQ(a.size(), b.size()) << n;
		std::size_t bad {};
		for (std::size_t i {}; i < a.size(); ++i)
			if (a[i] != b[i]) ++bad;
		EXPECT_EQ(bad, 0u) << n;
	}

	// The heat fluxes from the phi face fluxes too, whose cells across
	// the phi faces are the plane itself
	ASSERT_GT(with_ghosts.get_q_par_i().get_data().size(), 0u);
	for (const bool ions : {true, false})
	{
		const auto& a {(ions ? with_ghosts.get_q_par_i()
			: with_ghosts.get_q_par_e()).get_data()};
		const auto& b {(ions ? without.get_q_par_i()
			: without.get_q_par_e()).get_data()};
		ASSERT_EQ(a.size(), b.size());
		std::size_t bad {};
		for (std::size_t i {}; i < a.size(); ++i)
			if (a[i] != b[i]) ++bad;
		EXPECT_EQ(bad, 0u);
	}

	// One phi ghost cell isn't something Flan can use
	for (auto& f : m_frames) f.no_phi_ghosts = false;
	m_frames[0].nghosts = 1;
	write_files();
	EXPECT_EXIT(S3X::read_s3xe(options()),
		testing::ExitedWithCode(EXIT_FAILURE),
		"has 1 ghost cells on a side, but Flan expects 2");
}

// -------------------------------------------------------------------------
// Heat fluxes from the conduction (s3x_heat_flux = "conduction")
// -------------------------------------------------------------------------

namespace
{
	/// Unlimited Braginskii kappa_par of the electrons and ions at a cell,
	/// for one ion species of charge 1 with ni = ne, as the SOLEDGE3X
	/// reader has Axisym::calc_conductive_heat_fluxes calculate them:
	/// 3.16 with the electron-ion collision time for the electrons, 3.9
	/// with the ion-ion one (plus the negligible ion-electron) for the ions
	std::array<double, 2> kappas(const Background::Background& b,
		const int zone, const int t, const int i, const int j, const int k)
	{
		const double n {b.get_ne()(zone, t, i, j, k)};
		const double te {b.get_te()(zone, t, i, j, k)};
		const double ti {b.get_ti()(zone, t, i, j, k)};
		const double aa {b.get_ion_mass_amu()};
		const double mi {Braginskii::mp * aa};
		const double me {Braginskii::me};
		const double nu_ei {Braginskii::nu_ei(n, n, te, ti, 1.0, aa)};
		const double nu_e {nu_ei};
		const double nu_i {Braginskii::nu_ii(n, ti, 1.0, aa, n, ti, 1.0, aa)
			+ nu_ei * me / mi};
		return {Braginskii::kappa_par(3.16, n, te, nu_e, me),
			Braginskii::kappa_par(3.9, n, ti, nu_i, mi)};
	}

	/// b . grad y at a cell, from the background's field and basis
	double b_grad_y(const Background::Background& b, const int zone,
		const int t, const int i, const int j, const int k)
	{
		const Vec3 B {b.get_bX()(zone, t, i, j, k), b.get_bY()(zone, t, i, j,
			k), b.get_bZ()(zone, t, i, j, k)};
		const Vec3 gy {b.get_dydX()(zone, i, j, k), b.get_dydY()(zone, i, j,
			k), b.get_dydZ()(zone, i, j, k)};
		return (B[0] * gy[0] + B[1] * gy[1] + B[2] * gy[2])
			/ std::sqrt(B[0] * B[0] + B[1] * B[1] + B[2] * B[2]);
	}

	/// The test case with a poloidal field (so T, which changes with R,
	/// has a parallel gradient) and a block of wall cells across zone 3
	class S3XConduction : public ReadS3XEPlasma
	{
	protected:
		static constexpr double bpol {0.3};
		static constexpr std::array<int, 2> block {20, 21};

		void SetUp() override
		{
			ReadS3XEPlasma::SetUp();
			m_mesh.bpol = bpol;
			m_mesh.chi_zone3_theta = block;
		}

		/// Options for the conduction, with no flux limiters
		Options::Options conduction()
		{
			auto opts {options()};
			opts.set_s3x_heat_flux("conduction");
			opts.set_s3x_kappa_limit_e(0.0);
			opts.set_s3x_kappa_limit_i(0.0);
			return opts;
		}
	};
}

// In the interior, q_par = -kappa_par grad_par T, with grad_par T the
// analytic b . grad T: T = T0 (a + 0.1 R) changes along R only, and B has
// the poloidal part bpol Bphi along theta-hat, so b . grad T = 0.1 T0
// (b . R-hat) = -0.1 T0 bpol sin(theta) / sqrt(1 + bpol^2) per meter. That
// holds in every zone and frame, across the faces between the core zones
// (zone 1 at j = 0 takes its lower neighbor from zone 2), and next to the
// wall row in psi, since the psi term is left out of the gradient.
TEST_F(S3XConduction, Interior)
{
	write_files();
	testing::internal::CaptureStdout();
	const auto bkg {S3X::read_s3xe(conduction())};
	const std::string out {flat(testing::internal::GetCapturedStdout())};
	EXPECT_NE(out.find("Heat fluxes from the conduction"),
		std::string::npos) << out;
	EXPECT_NE(out.find("flux limiters none and none"), std::string::npos)
		<< out;

	// The test case has 6 planes, so the 3D warning is printed
	EXPECT_NE(out.find("Warning: The heat fluxes come from the conduction "
		"on a 3D"), std::string::npos) << out;

	const double T0 {100.0};
	for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
		{{0, 5, 7, 0}, {0, 5, 0, 3}, {1, 3, 25, 2}, {2, 3, 10, 1},
		{2, 6, 30, 4}})
	for (int t {}; t < 2; ++t)
	{
		const double R {S3XTest::cell_R(m_mesh, zone, i, j)};
		const double Z {S3XTest::cell_Z(m_mesh, zone, i, j)};
		const double th {std::atan2(Z, R - m_mesh.R0)};
		const double g {-0.1 * T0 * bpol * std::sin(th)
			/ std::sqrt(1.0 + bpol * bpol)};
		const auto [k_e, k_i] = kappas(bkg, zone, t, i, j, k);
		const std::string where {std::to_string(zone) + " "
			+ std::to_string(i) + " " + std::to_string(j)};
		EXPECT_NEAR(bkg.get_q_par_e()(zone, t, i, j, k), -k_e * g,
			3e-3 * std::abs(k_e * g)) << where;
		EXPECT_NEAR(bkg.get_q_par_i()(zone, t, i, j, k), -k_i * g,
			3e-3 * std::abs(k_i * g)) << where;
	}
}

// Cells inside the wall (chi = 1) conduct nothing. A cell with a wall on
// one side in y, a target face or a wall cell, has q_par = half the flux
// through the face to its other neighbor: -1/2 (kappa_c + kappa_n) / 2
// times the one-sided gradient between them.
TEST_F(S3XConduction, WallsAndTargets)
{
	write_files();
	testing::internal::CaptureStdout();
	const auto bkg {S3X::read_s3xe(conduction())};
	testing::internal::GetCapturedStdout();
	const int t {1};
	const int k {2};
	const int ny {m_mesh.ntheta};

	// In the wall: the block across zone 3 and its last psi row
	for (int i {}; i < m_mesh.npsi_sol; ++i)
	for (const int j : {block[0], block[1]})
	{
		EXPECT_EQ(bkg.get_q_par_e()(2, t, i, j, k), 0.0) << i << " " << j;
		EXPECT_EQ(bkg.get_q_par_i()(2, t, i, j, k), 0.0) << i << " " << j;
	}
	for (const int j : {0, 10, ny - 1})
	{
		EXPECT_EQ(bkg.get_q_par_e()(2, t, m_mesh.npsi_sol - 1, j, k), 0.0);
		EXPECT_EQ(bkg.get_q_par_i()(2, t, m_mesh.npsi_sol - 1, j, k), 0.0);
	}

	// {cell, neighbor away from the wall}: the targets at both ends of
	// zone 3, and the cells on either side of the block
	for (const auto [j, nb] : std::vector<std::array<int, 2>> {{0, 1},
		{ny - 1, ny - 2}, {block[0] - 1, block[0] - 2},
		{block[1] + 1, block[1] + 2}})
	for (const int i : {0, 4})
	{
		const auto kc {kappas(bkg, 2, t, i, j, k)};
		const auto kn {kappas(bkg, 2, t, i, nb, k)};
		const double dy {static_cast<double>(j - nb)};
		const double g_e {b_grad_y(bkg, 2, t, i, j, k)
			* (bkg.get_te()(2, t, i, j, k) - bkg.get_te()(2, t, i, nb, k))
			/ dy};
		const double g_i {b_grad_y(bkg, 2, t, i, j, k)
			* (bkg.get_ti()(2, t, i, j, k) - bkg.get_ti()(2, t, i, nb, k))
			/ dy};
		const double want_e {-0.25 * (kc[0] + kn[0]) * g_e};
		const double want_i {-0.25 * (kc[1] + kn[1]) * g_i};
		EXPECT_NEAR(bkg.get_q_par_e()(2, t, i, j, k), want_e,
			1e-5 * std::abs(want_e)) << i << " " << j;
		EXPECT_NEAR(bkg.get_q_par_i()(2, t, i, j, k), want_i,
			1e-5 * std::abs(want_i)) << i << " " << j;
	}
}

// The flux limiter divides kappa by 1 + |q_SH / q_fl|, with q_fl = alpha n
// T sqrt(T / m), so q_par = q_SH / (1 + |q_SH| / q_fl), each species with
// its own alpha. Left negative, the limiters come from KappaFluxLimiter
// in s3x_dir/param_raptorX.txt (electrons first), and set in the input
// they're used instead.
TEST_F(S3XConduction, FluxLimiter)
{
	write_files();
	testing::internal::CaptureStdout();
	const auto free {S3X::read_s3xe(conduction())};
	testing::internal::GetCapturedStdout();

	const double a_e {2e-3};
	const double a_i {5e-2};
	auto opts {conduction()};
	opts.set_s3x_kappa_limit_e(a_e);
	opts.set_s3x_kappa_limit_i(a_i);
	testing::internal::CaptureStdout();
	const auto lim {S3X::read_s3xe(opts)};
	testing::internal::GetCapturedStdout();

	const double e {Braginskii::qe};
	const double mi {Braginskii::mp * lim.get_ion_mass_amu()};
	int limited_e {}, limited_i {};
	for (const auto [zone, i, j, k] : std::vector<std::array<int, 4>>
		{{0, 5, 7, 0}, {1, 3, 25, 2}, {2, 3, 10, 1}, {2, 6, 30, 4}})
	{
		const int t {0};
		const double n {lim.get_ne()(zone, t, i, j, k)};
		const double te {lim.get_te()(zone, t, i, j, k)};
		const double ti {lim.get_ti()(zone, t, i, j, k)};
		const double qfl_e {a_e * n * e * te * std::sqrt(e * te
			/ Braginskii::me)};
		const double qfl_i {a_i * n * e * ti * std::sqrt(e * ti / mi)};
		const double q_e {free.get_q_par_e()(zone, t, i, j, k)};
		const double q_i {free.get_q_par_i()(zone, t, i, j, k)};
		const double want_e {q_e / (1.0 + std::abs(q_e) / qfl_e)};
		const double want_i {q_i / (1.0 + std::abs(q_i) / qfl_i)};
		EXPECT_NEAR(lim.get_q_par_e()(zone, t, i, j, k), want_e,
			1e-6 * std::abs(want_e));
		EXPECT_NEAR(lim.get_q_par_i()(zone, t, i, j, k), want_i,
			1e-6 * std::abs(want_i));
		if (std::abs(want_e) < 0.9 * std::abs(q_e)) ++limited_e;
		if (std::abs(want_i) < 0.9 * std::abs(q_i)) ++limited_i;
	}

	// The limiters were chosen to matter, or this checks nothing
	EXPECT_GT(limited_e, 0);
	EXPECT_GT(limited_i, 0);

	// The same limiters from the run's input file
	{
		std::ofstream param {m_dir / "param_raptorX.txt"};
		param << "&FL_LST\n  ! KappaFluxLimiter = 9., 9.\n"
			"  KappaFluxLimiter = 2.d-3, 5.E-2  ! electrons, ions\n"
			"  ZhdanovFluxLimiter = 0.2, 0.2\n/\n";
	}
	testing::internal::CaptureStdout();
	const auto from_file {S3X::read_s3xe([&]
		{
			auto o {conduction()};
			o.set_s3x_kappa_limit_e(-1.0);
			o.set_s3x_kappa_limit_i(-1.0);
			return o;
		}())};
	const std::string out {testing::internal::GetCapturedStdout()};
	EXPECT_NE(out.find("param_raptorX.txt"), std::string::npos) << out;
	EXPECT_EQ(from_file.get_q_par_e().get_data(), lim.get_q_par_e()
		.get_data());
	EXPECT_EQ(from_file.get_q_par_i().get_data(), lim.get_q_par_i()
		.get_data());

	// Set in the input, the file's are not used
	testing::internal::CaptureStdout();
	const auto input {S3X::read_s3xe(conduction())};
	testing::internal::GetCapturedStdout();
	EXPECT_EQ(input.get_q_par_e().get_data(), free.get_q_par_e().get_data());
}

// KappaFluxLimiter is read from a Fortran namelist line, in any case, with
// "!" comments and numbers like "2.", "1.E5" or "1.d5". Commented-out
// lines, other keys that contain the name, and a missing file give
// nothing.
TEST(S3XKappaFluxLimiter, Parse)
{
	const std::string path {temp_path("param") + ".txt"};
	auto parse = [&](const std::string& text)
	{
		{
			std::ofstream f {path};
			f << text;
		}
		return S3X::read_kappa_flux_limiter(path);
	};

	auto a {parse("  KappaFluxLimiter = 0.2, 2.\n")};
	ASSERT_TRUE(a);
	EXPECT_DOUBLE_EQ((*a)[0], 0.2);
	EXPECT_DOUBLE_EQ((*a)[1], 2.0);

	a = parse("! KappaFluxLimiter = 9, 9\n kappafluxlimiter=1.d5,3.E-1 ! x\n");
	ASSERT_TRUE(a);
	EXPECT_DOUBLE_EQ((*a)[0], 1e5);
	EXPECT_DOUBLE_EQ((*a)[1], 0.3);

	EXPECT_FALSE(parse("  ! KappaFluxLimiter = 0.2, 2.\n"));
	EXPECT_FALSE(parse("  OtherKappaFluxLimiter = 0.2, 2.\n"));
	EXPECT_FALSE(parse("  KappaFluxLimiter = 0.2\n"));
	std::filesystem::remove(path);
	EXPECT_FALSE(S3X::read_kappa_flux_limiter(path));
}

// A 2D save (one plane, no phi ghost cells) gives the same heat fluxes as
// a 3D one whose planes are all the same, in every plane: nothing changes
// along phi, so only the theta term of the parallel gradient counts.
TEST_F(S3XConduction, TwoDimensionalSave)
{
	m_mesh.nphi = 6;
	write_files();
	testing::internal::CaptureStdout();
	const auto three {S3X::read_s3xe(conduction())};
	testing::internal::GetCapturedStdout();

	m_mesh.nphi = 1;
	for (auto& f : m_frames) f.no_phi_ghosts = true;
	write_files();
	testing::internal::CaptureStdout();
	const auto two {S3X::read_s3xe(conduction())};
	const std::string out {testing::internal::GetCapturedStdout()};
	ASSERT_EQ(two.get_zones().get_nz(0), 1);
	EXPECT_EQ(out.find("on a 3D"), std::string::npos) << out;

	const auto& zones {two.get_zones()};
	std::size_t bad {};
	for (int zone {}; zone < zones.get_nzones(); ++zone)
	for (int t {}; t < 2; ++t)
	for (int i {}; i < zones.get_nx(zone); ++i)
	for (int j {}; j < zones.get_ny(zone); ++j)
	for (int k {}; k < three.get_zones().get_nz(zone); ++k)
	for (const bool ions : {false, true})
	{
		const auto& a {ions ? three.get_q_par_i() : three.get_q_par_e()};
		const auto& b {ions ? two.get_q_par_i() : two.get_q_par_e()};
		const double want {b(zone, t, i, j, 0)};
		if (std::abs(a(zone, t, i, j, k) - want)
			> 1e-9 * std::abs(want) + 1e-12) ++bad;
	}
	EXPECT_EQ(bad, 0u);
}

// "auto" uses the conduction for files without the phi face fluxes and
// says so. "faces" stops the run for them, pointing to the conduction.
TEST_F(S3XConduction, Choice)
{
	write_files();
	testing::internal::CaptureStdout();
	const auto bkg {S3X::read_s3xe(options())};
	const std::string out {flat(testing::internal::GetCapturedStdout())};
	EXPECT_NE(out.find("Heat fluxes from the conduction (auto)"),
		std::string::npos) << out;
	EXPECT_FALSE(bkg.get_q_par_e().get_data().empty());

	auto opts {options()};
	opts.set_s3x_heat_flux("faces");
	EXPECT_EXIT(S3X::read_s3xe(opts), testing::ExitedWithCode(EXIT_FAILURE),
		"doesn't have the spec0 fluxes on the phi faces, which "
		"s3x_heat_flux = \"faces\" needs");
}
