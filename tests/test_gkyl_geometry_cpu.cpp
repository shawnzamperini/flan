/*
* Tests for the Gkeyll geometry built from the grid nodes (gkyl_geometry.h),
* E and grad B calculated on it (Gkyl::calc_gradients),
* the interpolation that turns vectors to a point's toroidal angle
* (rotated_interp_hd.h), and the velocity turn when a particle wraps in y
* on a grid whose y period is a toroidal wedge (Zones::set_y_turn).
*
* The geometries are analytic, with known basis vectors: one where z is a
* poloidal angle (circular flux surfaces, helical field lines, with phi
* changing by more than pi over some z cells) and one where z is a length
* along the field line (a helix on cylinders).
*/

#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <gtest/gtest.h>
#include <numbers>
#include <omp.h>
#include <vector>

#include "background.h"
#include "boundary.h"
#include "gkyl_geometry.h"
#include "options.h"
#include "pcg32.h"
#include "read_gkyl.h"
#include "read_bkg.h"
#include "rotated_interp_hd.h"
#include "slots.h"
#include "zones_hd.h"

namespace
{
	using Vec3 = std::array<double, 3>;
	constexpr double pi {std::numbers::pi};

	/**
	* An analytic geometry: (R, Z, phi) of a point and their derivatives
	* along x, y and z.
	*/
	struct Geometry
	{
		int type {1};
		std::array<double, 2> xr {}, yr {}, zr {};
		std::function<Vec3(double, double, double)> pos;	///< R, Z, phi
		/// d(R, Z, phi)/d(axis)
		std::function<Vec3(double, double, double, int)> deriv;
	};

	// Circular flux surfaces around R0, z the poloidal angle, and phi
	// = -y + q (z + a sin z), so dphi/dz = q (1 + a cos z) ranges over
	// [0.4 q, 1.6 q]: over pi per z cell where it's largest, but well
	// under on most cells.
	Geometry torus(const double q = 8.0, const double a = 0.6)
	{
		constexpr double R0 {2.0};
		Geometry g {};
		g.type = 1;
		g.xr = {0.3, 0.5};
		g.yr = {0.0, 1.0};
		g.zr = {-pi, pi};
		g.pos = [=](double x, double y, double z) -> Vec3
			{return {R0 + x * std::cos(z), x * std::sin(z),
				-y + q * (z + a * std::sin(z))};};
		g.deriv = [=](double x, double, double z, int ax) -> Vec3
		{
			if (ax == 0) return {std::cos(z), std::sin(z), 0.0};
			if (ax == 1) return {0.0, 0.0, -1.0};
			return {-x * std::sin(z), x * std::cos(z),
				q * (1.0 + a * std::cos(z))};
		};
		return g;
	}

	// Cylinders R = x, z a length along Z, and helical field lines phi
	// = y + k z
	Geometry helix(const double k = 1.5)
	{
		Geometry g {};
		g.type = 2;
		g.xr = {0.5, 1.0};
		g.yr = {0.0, 0.8};
		g.zr = {0.0, 2.0};
		g.pos = [=](double x, double y, double z) -> Vec3
			{return {x, z, y + k * z};};
		g.deriv = [=](double, double, double, int ax) -> Vec3
		{
			if (ax == 0) return {1.0, 0.0, 0.0};
			if (ax == 1) return {0.0, 0.0, 1.0};
			return {0.0, 1.0, k};
		};
		return g;
	}

	std::vector<double> linspace(const std::array<double, 2>& r,
		const int n)
	{
		std::vector<double> v(n);
		for (int i {}; i < n; ++i)
			v[i] = r[0] + (r[1] - r[0]) * i / (n - 1);
		return v;
	}

	// Points halfway between neighbouring nodes, as Flan's points sit
	// inside the cells
	std::vector<double> mids(const std::vector<double>& v)
	{
		std::vector<double> m {};
		for (std::size_t i {}; i + 1 < v.size(); ++i)
		{
			m.push_back(0.75 * v[i] + 0.25 * v[i + 1]);
			m.push_back(0.25 * v[i] + 0.75 * v[i + 1]);
		}
		return m;
	}

	// The nodes of a geometry, with phi wrapped to (-pi, pi] as Gkeyll
	// stores it. theta maps the node's z to the z the position is taken
	// at (for making jumps).
	GkylGeometry::Nodes make_nodes(const Geometry& g, const int nx,
		const int ny, const int nz,
		const std::function<double(double)>& theta = [](double z)
			{return z;})
	{
		GkylGeometry::Nodes n {};
		n.geometry_type = g.type;
		n.coords = {linspace(g.xr, nx + 1), linspace(g.yr, ny + 1),
			linspace(g.zr, nz + 1)};
		n.pos = Vectors::Vector4D<double>(3, nx + 1, ny + 1, nz + 1);
		for (int i {}; i <= nx; ++i)
			for (int j {}; j <= ny; ++j)
				for (int k {}; k <= nz; ++k)
				{
					const Vec3 p {g.pos(n.coords[0][i], n.coords[1][j],
						theta(n.coords[2][k]))};
					n.pos(0, i, j, k) = p[0];
					n.pos(1, i, j, k) = p[1];
					n.pos(2, i, j, k) = std::remainder(p[2], 2.0 * pi);
				}
		return n;
	}

	// A Cartesian tangent vector from d(R, Z, phi)
	Vec3 cartesian(const Vec3& p, const Vec3& d)
	{
		const double c {std::cos(p[2])};
		const double s {std::sin(p[2])};
		return {d[0] * c - p[0] * d[2] * s, d[0] * s + p[0] * d[2] * c,
			d[1]};
	}

	double norm(const Vec3& v)
		{return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);}

	double triple(const std::array<Vec3, 3>& e)
	{
		return e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1])
			- e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0])
			+ e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
	}

	/**
	* Checks a basis from the nodes against the analytic geometry at every
	* point, skipping z points for which skip_z returns true: tangents to
	* within tol of their length, J to within tol, the reciprocal basis
	* dual to rounding, and phi equal to the analytic one up to the same
	* multiple of 2 pi everywhere.
	*/
	void check_basis(const Geometry& g, const GkylGeometry::Basis& b,
		const std::vector<double>& x, const std::vector<double>& y,
		const std::vector<double>& z, const double tol,
		const std::function<double(double)>& theta = [](double v)
			{return v;},
		const std::function<bool(int)>& skip_z = [](int) {return false;})
	{
		double worst_e {}, worst_J {}, worst_dual {};
		double offset {std::nan("")};
		for (std::size_t i {}; i < x.size(); ++i)
		for (std::size_t j {}; j < y.size(); ++j)
		for (std::size_t k {}; k < z.size(); ++k)
		{
			if (skip_z(static_cast<int>(k))) continue;
			const double zt {theta(z[k])};
			const double dt {(theta(z[k] + 1e-6) - theta(z[k] - 1e-6))
				/ 2e-6};
			const Vec3 p {g.pos(x[i], y[j], zt)};
			std::array<Vec3, 3> e {};
			for (int a {}; a < 3; ++a)
			{
				Vec3 d {g.deriv(x[i], y[j], zt, a)};
				if (a == 2) for (auto& v : d) v *= dt;
				e[a] = cartesian(p, d);
				for (int c {}; c < 3; ++c)
				{
					worst_e = std::max(worst_e, std::abs(
						b.tang[3 * a + c](0, i, j, k) - e[a][c])
						/ norm(e[a]));
				}
			}
			worst_J = std::max(worst_J, std::abs(b.J(0, i, j, k)
				/ std::abs(triple(e)) - 1.0));
			for (int a {}; a < 3; ++a)
				for (int c {}; c < 3; ++c)
				{
					double dot {};
					for (int m {}; m < 3; ++m)
					{
						dot += b.recp[3 * a + m](0, i, j, k)
							* b.tang[3 * c + m](0, i, j, k);
					}
					worst_dual = std::max(worst_dual,
						std::abs(dot - (a == c)));
				}

			// phi continuous: the same whole number of turns off
			const double turns {(b.phi(i, j, k) - p[2]) / (2.0 * pi)};
			if (std::isnan(offset)) offset = std::round(turns);
			EXPECT_NEAR(turns, offset, 1e-3) << i << " " << j << " " << k;
		}
		EXPECT_LT(worst_e, tol);
		EXPECT_LT(worst_J, tol);
		EXPECT_LT(worst_dual, 1e-10);
	}
}

// Not-a-knot ends reproduce a cubic exactly, and its derivative
TEST(GkylGeometry, SplineReproducesCubic)
{
	const std::vector<double> knots {0.0, 0.3, 0.7, 1.2, 1.5, 2.4};
	auto f = [](double t) {return 1.0 - 2.0 * t + 0.5 * t * t - t * t * t;};
	auto df = [](double t) {return -2.0 + t - 3.0 * t * t;};
	std::vector<double> y {};
	for (const double k : knots) y.push_back(f(k));
	const GkylGeometry::Spline1D s {knots};
	const auto m2 {s.second_derivatives(y.data(), 1)};
	for (double t {0.05}; t < 2.4; t += 0.17)
	{
		EXPECT_NEAR(s.eval(y.data(), 1, m2, t, 0), f(t), 1e-12) << t;
		EXPECT_NEAR(s.eval(y.data(), 1, m2, t, 1), df(t), 1e-11) << t;
	}
}

// z a poloidal angle, phi stepping by more than pi over some z cells
TEST(GkylGeometry, TorusBasis)
{
	const Geometry g {torus()};
	const int nx {8}, ny {6}, nz {24};
	const auto nodes {make_nodes(g, nx, ny, nz)};
	const auto x {mids(nodes.coords[0])};
	const auto y {mids(nodes.coords[1])};
	const auto z {mids(nodes.coords[2])};
	const auto b {GkylGeometry::basis_from_nodes(nodes, x, y, z)};

	// The steps really are over pi somewhere
	EXPECT_GT(b.max_dphi, pi);
	EXPECT_TRUE(b.split_cells.empty());

	// (x, y, z) is left handed here (phi falls with y): J has one sign
	EXPECT_EQ(b.n_positive_J, 0);
	EXPECT_NEAR(b.dphi_dy, -1.0, 1e-9);
	EXPECT_LT(b.dphi_dy_spread, 1e-9);
	check_basis(g, b, x, y, z, 2e-3);
}

/*
* E = -grad Vp, |E|, grad B and E_par = b . E from Gkyl::calc_gradients
* on the basis built from the nodes, against the analytic values. Vp
* depends on R, Z and phi, so all three Cartesian components and the
* conversion from the computational derivatives are tested; B = B0 R0 / R
* as in a tokamak, so grad B = -(B / R) R-hat. The differences are central,
* so only interior points are checked (the edges use one-sided ones).
*/
TEST(GkylGeometry, GradientsFromNodes)
{
	const Geometry g {torus(1.0, 0.3)};
	const int nx {8}, ny {6}, nz {32};
	const auto nodes {make_nodes(g, nx, ny, nz)};
	auto x {mids(nodes.coords[0])};
	auto y {mids(nodes.coords[1])};
	auto z {mids(nodes.coords[2])};
	const auto b {GkylGeometry::basis_from_nodes(nodes, x, y, z)};
	const int nxp {static_cast<int>(x.size())};
	const int nyp {static_cast<int>(y.size())};
	const int nzp {static_cast<int>(z.size())};

	// The potential and B, and their exact Cartesian gradients
	constexpr double B0R0 {4.0};
	auto vp = [](const Vec3& p)
		{return 100.0 * p[0] * p[0] + 50.0 * p[1] + 30.0 * p[0] * p[1]
			+ 20.0 * std::sin(p[2]);};
	auto grad_vp = [](const Vec3& p) -> Vec3
	{
		const double dR {200.0 * p[0] + 30.0 * p[1]};
		const double dZ {50.0 + 30.0 * p[0]};
		const double dphi {20.0 * std::cos(p[2]) / p[0]};
		const double c {std::cos(p[2])}, s {std::sin(p[2])};
		return {dR * c - dphi * s, dR * s + dphi * c, dZ};
	};

	Vectors::Vector4D<double> vp4(1, nxp, nyp, nzp), bmag(1, nxp, nyp, nzp);
	Vectors::Vector4D<double> bX(1, nxp, nyp, nzp), bY(1, nxp, nyp, nzp),
		bZ(1, nxp, nyp, nzp);
	for (int i {}; i < nxp; ++i)
	for (int j {}; j < nyp; ++j)
	for (int k {}; k < nzp; ++k)
	{
		const Vec3 p {g.pos(x[i], y[j], z[k])};
		vp4(0, i, j, k) = vp(p);
		bmag(0, i, j, k) = B0R0 / p[0];
		const Vec3 ez {b.tang[6](0, i, j, k), b.tang[7](0, i, j, k),
			b.tang[8](0, i, j, k)};
		bX(0, i, j, k) = bmag(0, i, j, k) * ez[0] / norm(ez);
		bY(0, i, j, k) = bmag(0, i, j, k) * ez[1] / norm(ez);
		bZ(0, i, j, k) = bmag(0, i, j, k) * ez[2] / norm(ez);
	}

	std::vector<double> t {0.0}, gx {}, gy {}, gz {};
	Vectors::Vector3D<double> v3[6] {};
	Gkyl::grid_data_t grid {t, x, y, z, gx, gy, gz, v3[0], v3[1], v3[2],
		v3[3], v3[4], v3[5]};
	Vectors::Vector4D<double> eX, eY, eZ, emag, dbdX, dbdY, dbdZ, epar;
	const Options::Options opts {};
	Gkyl::calc_gradients(grid, vp4, eX, eY, eZ, emag, bmag, dbdX, dbdY,
		dbdZ, b.recp[0], b.recp[1], b.recp[2], b.recp[3], b.recp[4],
		b.recp[5], b.recp[6], b.recp[7], b.recp[8], bX, bY, bZ, epar, opts);

	double worst_e {}, worst_mag {}, worst_b {}, worst_par {};
	for (int i {1}; i < nxp - 1; ++i)
	for (int j {1}; j < nyp - 1; ++j)
	for (int k {1}; k < nzp - 1; ++k)
	{
		const Vec3 p {g.pos(x[i], y[j], z[k])};
		const Vec3 gv {grad_vp(p)};
		const Vec3 e {eX(0, i, j, k), eY(0, i, j, k), eZ(0, i, j, k)};
		const Vec3 db {dbdX(0, i, j, k), dbdY(0, i, j, k), dbdZ(0, i, j, k)};
		const Vec3 bh {bX(0, i, j, k) / bmag(0, i, j, k),
			bY(0, i, j, k) / bmag(0, i, j, k),
			bZ(0, i, j, k) / bmag(0, i, j, k)};

		// grad B = -(B0 R0 / R^2) R-hat
		const double gb {B0R0 / (p[0] * p[0])};
		const Vec3 gbv {-gb * std::cos(p[2]), -gb * std::sin(p[2]), 0.0};
		double epar_exact {};
		for (int c {}; c < 3; ++c)
		{
			worst_e = std::max(worst_e, std::abs(e[c] + gv[c]) / norm(gv));
			worst_b = std::max(worst_b, std::abs(db[c] - gbv[c]) / gb);
			epar_exact -= bh[c] * gv[c];
		}
		worst_mag = std::max(worst_mag,
			std::abs(emag(0, i, j, k) / norm(gv) - 1.0));

		// E_par is far smaller than |E|, so it's compared to |E|
		worst_par = std::max(worst_par,
			std::abs(epar(0, i, j, k) - epar_exact) / norm(gv));
	}
	EXPECT_LT(worst_e, 1e-2);
	EXPECT_LT(worst_mag, 1e-2);
	EXPECT_LT(worst_b, 1e-2);
	EXPECT_LT(worst_par, 1e-2);
}

// z a length along the field line, on a different geometry type
TEST(GkylGeometry, HelixBasis)
{
	const Geometry g {helix()};
	const auto nodes {make_nodes(g, 6, 5, 20)};
	const auto x {mids(nodes.coords[0])};
	const auto y {mids(nodes.coords[1])};
	const auto z {mids(nodes.coords[2])};
	const auto b {GkylGeometry::basis_from_nodes(nodes, x, y, z)};
	EXPECT_TRUE(b.split_cells.empty());
	EXPECT_NEAR(b.dphi_dy, 1.0, 1e-9);
	check_basis(g, b, x, y, z, 1e-9);
}

// A jump in the nodes (part of the field line skipped, as when Gkeyll
// clips the top of a flux surface) is found, and the spline is split
// there, so the cells beside it are as good as anywhere else
TEST(GkylGeometry, JumpIsSplit)
{
	const Geometry g {torus(2.0, 0.0)};
	const int nz {32};
	const auto zn {linspace(g.zr, nz + 1)};
	const int k0 {20};
	const double dz {zn[1] - zn[0]};
	const double skip {0.5};	// skipped poloidal angle, ~4 cells
	auto theta = [=](double z) {return z > zn[k0] + 0.5 * dz ? z + skip : z;};

	// The node positions follow theta (k0 + 1 onward shifted)
	const auto nodes {make_nodes(g, 6, 4, nz, theta)};
	const auto x {mids(nodes.coords[0])};
	const auto y {mids(nodes.coords[1])};
	const auto z {mids(nodes.coords[2])};
	const auto b {GkylGeometry::basis_from_nodes(nodes, x, y, z)};
	ASSERT_EQ(b.split_cells, std::vector<int> {k0});

	// Points in the jump cell (2 k0 and 2 k0 + 1) are a straight line
	// across it; everywhere else, the cells next to it included, the
	// basis is right
	check_basis(g, b, x, y, z, 2e-3, theta,
		[=](int k) {return k == 2 * k0 || k == 2 * k0 + 1;});
}

// Geometry types other than tokamak and mirror stop the run
TEST(GkylGeometry, UnsupportedTypeStops)
{
	auto nodes {make_nodes(helix(), 2, 2, 4)};
	nodes.geometry_type = 3;
	const std::vector<double> v {0.6, 0.7};
	EXPECT_EXIT(GkylGeometry::basis_from_nodes(nodes, v, {0.1, 0.2},
		{0.5, 1.0}), testing::ExitedWithCode(EXIT_FAILURE),
		"only the tokamak");
}

namespace
{
	// A slab background, for its zones
	Background::Background slab(const bool periodic_y)
	{
		Options::Options opts {};
		opts.set_bkg_source("slab");
		if (periodic_y)
		{
			opts.set_min_ybound_type("periodic");
			opts.set_max_ybound_type("periodic");
		}
		return Background::read_bkg(opts);
	}
}

// A field that is the same in local cylindrical components everywhere,
// on points a radian apart in phi, is interpolated exactly when each
// corner is turned to the point's angle; the push's B and E keep |B| and
// b . E = E_par exactly
TEST(RotatedInterp, CylindricalFieldExact)
{
	const auto bkg {slab(false)};
	const auto& zones {bkg.get_zones()};
	const auto& view {zones.view()};
	const int nx {zones.get_nx(0)}, ny {zones.get_ny(0)};
	const int nz {zones.get_nz(0)};
	ASSERT_GE(std::min({nx, ny, nz}), 2);
	const std::size_t n {view.cell_offset[1]};

	// phi linear in x, y and z, so the interpolated angle is exact; about
	// a radian per cell in y
	const double dy {zones.center(0, 1, 1) - zones.center(0, 1, 0)};
	auto phi_at = [&](double x, double y, double z)
		{return 0.2 * x + y / dy + 0.3 * z;};
	const Vec3 cyl {0.7, -1.3, 0.4};	// B in (R, phi, Z)
	auto field = [&](double ph) -> Vec3
	{
		return {cyl[0] * std::cos(ph) - cyl[1] * std::sin(ph),
			cyl[0] * std::sin(ph) + cyl[1] * std::cos(ph), cyl[2]};
	};

	std::vector<double> ang(n), bX(n), bY(n), bZ(n), bm(n), eX(n), eY(n),
		eZ(n), ep(n);
	const double bl {norm(cyl)};
	for (int i {}; i < nx; ++i)
	for (int j {}; j < ny; ++j)
	for (int k {}; k < nz; ++k)
	{
		const std::size_t f {Zones::flat_index(view, 1, 0, 0, i, j, k)};
		const double xc {zones.center(0, 0, i)};
		const double yc {zones.center(0, 1, j)};
		const double zc {zones.center(0, 2, k)};
		ang[f] = phi_at(xc, yc, zc);
		const Vec3 B {field(ang[f])};
		bX[f] = B[0];  bY[f] = B[1];  bZ[f] = B[2];  bm[f] = bl;

		// A large E perpendicular to b, and a small E_par varying in x
		const Vec3 perp {field(ang[f] + 0.5 * pi)};	// not along B
		const double along {(perp[0] * B[0] + perp[1] * B[1]
			+ perp[2] * B[2]) / (bl * bl)};
		ep[f] = 0.01 * (1.0 + xc);
		for (int c {}; c < 3; ++c)
		{
			const double Ec {1e3 * (perp[c] - along * B[c])
				+ ep[f] * B[c] / bl};
			(c == 0 ? eX : c == 1 ? eY : eZ)[f] = Ec;
		}
	}

	const RotatedInterp::PushFields<double> pf {bX.data(), bY.data(),
		bZ.data(), bm.data(), eX.data(), eY.data(), eZ.data(), ep.data()};
	pcg32 rng {7, 1};
	for (int s {}; s < 200; ++s)
	{
		const int i {static_cast<int>(rng.next_uint() % static_cast<uint32_t>(nx - 1))};
		const int j {static_cast<int>(rng.next_uint() % static_cast<uint32_t>(ny - 1))};
		const int k {static_cast<int>(rng.next_uint() % static_cast<uint32_t>(nz - 1))};
		auto between = [&](int d, int c)
		{
			const double a {zones.center(0, d, c)};
			return a + rng.next_double() * (zones.center(0, d, c + 1) - a);
		};
		const double x {between(0, i)}, y {between(1, j)}, z {between(2, k)};
		RotatedInterp::Box box {};
		RotatedInterp::build_box(view, 0, i, i + 1, j, j + 1, k, k + 1, box);
		double cs[8], sn[8];
		RotatedInterp::corner_turns(ang.data(), 0, box, x, y, z, cs, sn);

		double v[3];
		RotatedInterp::vec_frame(bX.data(), bY.data(), bZ.data(), 0, box,
			cs, sn, x, y, z, v);
		const Vec3 want {field(phi_at(x, y, z))};
		for (int c {}; c < 3; ++c) EXPECT_NEAR(v[c], want[c], 1e-12);

		double pv[RotatedInterp::n_push], B[4], E[4];
		RotatedInterp::push_frame(pf, 0, box, cs, sn, x, y, z, pv);
		RotatedInterp::assemble(pv, B, E);
		EXPECT_NEAR(B[3], bl, 1e-12);
		EXPECT_NEAR(norm({B[0], B[1], B[2]}), bl, 1e-12);
		EXPECT_NEAR((B[0] * E[0] + B[1] * E[1] + B[2] * E[2]) / B[3],
			0.01 * (1.0 + x), 1e-12);
	}
}

// A particle wrapping in y, where the y period is a toroidal wedge, has
// its velocity turned by the wedge (dphi/dy times the change in y); with
// no turn set the velocity is unchanged
TEST(YTurn, WrapTurnsVelocity)
{
	for (const double rate : {0.0, -1.0, 2.5})
	{
		auto bkg {slab(true)};
		Zones::Zones zones {bkg.get_zones()};
		if (rate != 0.0) zones.set_y_turn(0, rate);
		bkg.move_into_zones(zones);
		const auto& z {bkg.get_zones()};
		const int ny {z.get_ny(0)};
		const double dy {z.center(0, 1, 1) - z.center(0, 1, 0)};
		const double ylo {z.center(0, 1, 0) - 0.5 * dy};
		const double yhi {z.center(0, 1, ny - 1) + 0.5 * dy};
		const double ly {yhi - ylo};

		Options::Options opts {};
		opts.set_bkg_source("slab");
		opts.set_min_ybound_type("periodic");
		opts.set_max_ybound_type("periodic");
		std::vector<pcg32> rngs {};
		for (int t {}; t < omp_get_max_threads(); ++t)
			rngs.push_back(pcg32(3, t));

		for (const double y : {yhi + 0.1 * dy, ylo - 0.1 * dy})
		{
			Slots::Slots slots(1);
			slots.set_t(0, bkg.get_times()[0]);
			slots.set_x(0, z.center(0, 0, 0));
			slots.set_y(0, y);
			slots.set_z(0, z.center(0, 2, 0));
			slots.set_zone(0, 0);
			slots.set_vX(0, 300.0);
			slots.set_vY(0, -200.0);
			slots.set_vZ(0, 50.0);
			Boundary::check_bounds_cpu(slots, bkg, opts, rngs);

			ASSERT_EQ(slots.state()[0], 0);
			const double moved {y > yhi ? -ly : ly};
			EXPECT_NEAR(slots.y()[0], y + moved, 1e-12);
			const double ang {rate * moved};
			EXPECT_NEAR(slots.vX()[0], 300.0 * std::cos(ang)
				+ 200.0 * std::sin(ang), 1e-9) << rate;
			EXPECT_NEAR(slots.vY()[0], 300.0 * std::sin(ang)
				- 200.0 * std::cos(ang), 1e-9) << rate;
			EXPECT_EQ(slots.vZ()[0], 50.0);
		}
	}
}

// A failed read_gkyl.py call (here, a run directory that doesn't exist)
// stops the run for needed data, naming it, and is skipped for optional
// data, leaving the array empty
TEST(GkylRead, MissingFiles)
{
	namespace fs = std::filesystem;
	setenv("READ_GKYL_PY", FLAN_SOURCE_DIR "/python/read_gkyl.py", 1);
	const fs::path dir {fs::temp_directory_path() / "flan_test_gkyl_read"};
	fs::remove_all(dir);
	fs::create_directories(dir);
	const fs::path here {fs::current_path()};
	fs::current_path(dir);

	// The DG settings an earlier dataset would have saved, needed by the
	// geometry data types
	std::ofstream {"bkg_from_pgkyl_interp_settings.csv"} << "ms\n1\n";

	Options::Options opts {};
	opts.set_gkyl_dir((dir / "no_such_run").string());
	opts.set_gkyl_casename("none");
	opts.set_gkyl_frame_start(0);
	opts.set_gkyl_frame_end(1);
	std::vector<double> t, x, y, z, gx, gy, gz;
	Vectors::Vector3D<double> X, Y, Z, gX, gY, gZ;
	Gkyl::grid_data_t grid {t, x, y, z, gx, gy, gz, X, Y, Z, gX, gY, gZ};

	Vectors::Vector4D<double> v {};
	EXPECT_FALSE(Gkyl::read_data_pgkyl(std::string {"null"},
		std::string {"metric_coeff00"}, grid, v, opts, 0.0, false, true));
	EXPECT_TRUE(v.get_data().empty());
	EXPECT_EXIT(Gkyl::read_data_pgkyl(std::string {"null"},
		std::string {"potential"}, grid, v, opts),
		testing::ExitedWithCode(EXIT_FAILURE),
		"couldn't read the Gkeyll potential");

	fs::current_path(here);
	fs::remove_all(dir);
}
