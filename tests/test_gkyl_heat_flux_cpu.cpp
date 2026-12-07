/*
* Tests of the parallel conductive heat flux of a Gkeyll background,
* calculated from its moments (Gkyl::conductive_q_par, Gkyl::calc_q_par).
*
* Gkeyll's third moments are M3par = int v_par^3 f d^3v and M3perp = int
* v_par v_perp^2 f d^3v, in the lab frame. The heat flux is what is left
* of m/2 (M3par + M3perp) once the part carried by the flow is taken
* out.
*/
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <unistd.h>

#include "braginskii.h"
#include "collisions.h"
#include "constants.h"
#include "options.h"
#include "pcg32.h"
#include "read_gkyl.h"
#include "vectors.h"

namespace
{
	const double m_d {2.014 * Constants::amu_to_kg};

	/**
	* Lab-frame third moments of a distribution with density n, flow u
	* along B, T_par / m = vpar_sq and T_perp / m = vperp_sq, whose
	* rest-frame third moments are c3par = int c_par^3 f and c3perp = int
	* c_par v_perp^2 f. Expanding v_par = u + c_par, with int c_par f = 0:
	*   M3par  = n u^3 + 3 u n vpar_sq + c3par
	*   M3perp = u n <v_perp^2> + c3perp = 2 u n vperp_sq + c3perp
	*/
	std::pair<double, double> lab_m3(const double n, const double u,
		const double vpar_sq, const double vperp_sq, const double c3par,
		const double c3perp)
	{
		return {n * u * u * u + 3.0 * u * n * vpar_sq + c3par,
			2.0 * u * n * vperp_sq + c3perp};
	}
}

// A drifting bi-Maxwellian carries energy with its flow but has no
// conductive heat flux, whatever the flow and anisotropy.
TEST(GkylHeatFlux, DriftingBiMaxwellianHasNone)
{
	const double n {3e19};
	const double vpar_sq {20.0 * Constants::ev_to_j / m_d};
	const double vperp_sq {35.0 * Constants::ev_to_j / m_d};
	for (const double u : {-8e4, -1e3, 0.0, 2e4, 1.5e5})
	{
		const auto [m3par, m3perp] = lab_m3(n, u, vpar_sq, vperp_sq,
			0.0, 0.0);

		// Compare with the total energy flux, which q is the small
		// difference of
		const double total {0.5 * m_d * (m3par + m3perp)};
		const double q {Gkyl::conductive_q_par(m_d, n, u, vpar_sq,
			vperp_sq, m3par, m3perp)};
		EXPECT_NEAR(q, 0.0, 1e-12 * std::abs(total) + 1e-30);
	}
}

// With a rest-frame heat flux, the result is that heat flux, at any
// flow: q = m/2 (c3par + c3perp), positive along B.
TEST(GkylHeatFlux, RestFrameHeatFlux)
{
	const double n {1e19};
	const double vpar_sq {40.0 * Constants::ev_to_j / m_d};
	const double vperp_sq {30.0 * Constants::ev_to_j / m_d};
	const double v_th {std::sqrt(vpar_sq)};

	// Split between the two moments as for an isotropic skew, in which
	// c_par^3 is 3/5 of c_par c^2 and c_par c_perp^2 the other 2/5
	const double q_want {-2.5e5};
	const double c3par {0.6 * 2.0 * q_want / m_d};
	const double c3perp {0.4 * 2.0 * q_want / m_d};
	for (const double u : {-2.0 * v_th, -0.3 * v_th, 0.0, v_th})
	{
		const auto [m3par, m3perp] = lab_m3(n, u, vpar_sq, vperp_sq,
			c3par, c3perp);
		EXPECT_NEAR(Gkyl::conductive_q_par(m_d, n, u, vpar_sq, vperp_sq,
			m3par, m3perp), q_want, 1e-9 * std::abs(q_want));
	}
}

// End to end with the thermal force's own skewed distribution: draw
// velocities from it with a known eps and flow, take their lab-frame
// moments as Gkeyll would, and get back the heat flux eps n T v_th. This
// checks the M3perp convention (v_perp^2, not mu B / m) and the sign
// along B against the sampler the heat flux is used in.
TEST(GkylHeatFlux, SkewedSamplerRoundTrip)
{
	const double T {25.0};
	const double v_th {std::sqrt(T * Constants::ev_to_j / m_d)};
	const double b[3] {2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0};
	const double u_par {0.4 * v_th};
	const double u[3] {u_par * b[0], u_par * b[1], u_par * b[2]};
	const Collisions::SkewShape shape {Collisions::skew_shape(
		Collisions::skew_push_ion)};

	// eps small enough that the sampler clips almost nothing, so the
	// sampled heat flux is the target to well under the tolerance
	const double eps {0.05};
	constexpr int nsamp {8000000};
	pcg32 rng(2026, 12);
	Collisions::SkewCounts counts {};

	// Per unit density, so n = 1
	double sum_v {}, sum_v2 {}, sum_vperp2 {}, sum_v3 {}, sum_vvperp2 {};
	for (int k {}; k < nsamp; ++k)
	{
		const auto [vX, vY, vZ] = Collisions::sample_bkg_velocity(T, u[0],
			u[1], u[2], m_d, eps, shape, b[0], b[1], b[2], rng, counts);
		const double v_par {vX * b[0] + vY * b[1] + vZ * b[2]};
		const double v_perp2 {vX * vX + vY * vY + vZ * vZ - v_par * v_par};
		sum_v += v_par;
		sum_v2 += v_par * v_par;
		sum_vperp2 += v_perp2;
		sum_v3 += v_par * v_par * v_par;
		sum_vvperp2 += v_par * v_perp2;
	}
	const double mean_u {sum_v / nsamp};
	const double vpar_sq {sum_v2 / nsamp - mean_u * mean_u};
	const double vperp_sq {0.5 * sum_vperp2 / nsamp};
	const double q {Gkyl::conductive_q_par(m_d, 1.0, mean_u, vpar_sq,
		vperp_sq, sum_v3 / nsamp, sum_vvperp2 / nsamp)};

	// Target heat flux per unit density, eps n T v_th. q is m/2 <c_par c^2>
	// of the samples, whose scatter is about sqrt(<c_par^2 c^4>) / 2 ~ 3
	// in units of n m v_th^3, against eps = 0.05 for q itself: one
	// standard deviation is 3 / (0.05 sqrt(N)) ~ 2 percent of q, so the
	// tolerance is about 5 of them.
	const double q_want {eps * T * Constants::ev_to_j * v_th};
	EXPECT_NEAR(q, q_want, 0.1 * q_want);
	EXPECT_GT(q, 0.0);
}

// calc_q_par fills every point and time, and sets the heat flux to 0
// (and counts it) where the moments give n or a temperature <= 0, as at
// a few DG nodes in low-density regions.
TEST(GkylHeatFlux, CalcQParZeroesBadPoints)
{
	const int nt {2}, nx {2}, ny {1}, nz {3};
	Gkyl::HeatFluxMoments moms {};
	for (auto* v : {&moms.n, &moms.u_par, &moms.vpar_sq, &moms.vperp_sq,
		&moms.m3par, &moms.m3perp})
	{
		*v = Vectors::Vector4D<double>(nt, nx, ny, nz);
	}

	const double vt2 {30.0 * Constants::ev_to_j / m_d};
	for (int t {}; t < nt; ++t)
	for (int i {}; i < nx; ++i)
	for (int k {}; k < nz; ++k)
	{
		moms.n(t,i,0,k) = 1e19 * (1 + i + k);
		moms.u_par(t,i,0,k) = 1e4 * (k - 1);
		moms.vpar_sq(t,i,0,k) = vt2;
		moms.vperp_sq(t,i,0,k) = 1.2 * vt2;
		moms.m3par(t,i,0,k) = 1e33 * (t + 1);
		moms.m3perp(t,i,0,k) = -2e32 * (i + 1);
	}
	moms.n(0,1,0,2) = 0.0;
	moms.vperp_sq(1,0,0,1) = -1.0;

	Vectors::Vector4D<double> q {};
	const auto zeroed {Gkyl::calc_q_par(moms, m_d, q)};
	EXPECT_EQ(zeroed, 2);
	ASSERT_EQ(q.get_dim1(), nt);
	ASSERT_EQ(q.get_dim4(), nz);
	EXPECT_EQ(q(0,1,0,2), 0.0);
	EXPECT_EQ(q(1,0,0,1), 0.0);
	EXPECT_DOUBLE_EQ(q(1,1,0,0), Gkyl::conductive_q_par(m_d,
		moms.n(1,1,0,0), moms.u_par(1,1,0,0), vt2, 1.2 * vt2,
		moms.m3par(1,1,0,0), moms.m3perp(1,1,0,0)));
}

// dfdz is exact for a linear profile, on a stretched grid too, and
// one-sided at the two ends.
TEST(GkylHeatFlux, DfdzLinear)
{
	const std::vector<double> z {-2.0, -1.5, -0.2, 0.1, 0.9, 3.0};
	Vectors::Vector4D<double> f(1, 1, 1, static_cast<int>(z.size()));
	for (int k {}; k < std::ssize(z); ++k) f(0,0,0,k) = 5.0 - 2.5 * z[k];
	for (int k {}; k < std::ssize(z); ++k)
		EXPECT_NEAR(Gkyl::dfdz(f, z, 0, 0, 0, k), -2.5, 1e-12);

	// A single point has no gradient
	Vectors::Vector4D<double> one(1, 1, 1, 1);
	EXPECT_EQ(Gkyl::dfdz(one, {0.0}, 0, 0, 0, 0), 0.0);
}

namespace
{
	// A uniform plasma with T linear in z, B of 2 T along a fixed
	// direction b, and the tangent vector e_z = dr/dz = g along it (as in
	// field-aligned coordinates), so b . grad z = (b . g) / |g|^2: the
	// conduction everywhere is -kappa (b . grad z) dT/dz.
	struct ConductionCase
	{
		std::vector<double> z {0.0, 0.3, 0.7, 1.0};
		Vectors::Vector4D<double> ne {2, 2, 1, 4};
		Vectors::Vector4D<double> te {2, 2, 1, 4};
		Vectors::Vector4D<double> ti {2, 2, 1, 4};
		Vectors::Vector4D<double> bX {1, 2, 1, 4};
		Vectors::Vector4D<double> bY {1, 2, 1, 4};
		Vectors::Vector4D<double> bZ {1, 2, 1, 4};
		Vectors::Vector4D<double> gX {1, 2, 1, 4};
		Vectors::Vector4D<double> gY {1, 2, 1, 4};
		Vectors::Vector4D<double> gZ {1, 2, 1, 4};
		double dte_dz {-30.0};	// eV per unit z
		double dti_dz {-50.0};
		double b_grad_z {};

		ConductionCase(const double sign_b)
		{
			const double b[3] {0.6 * sign_b, 0.0, 0.8 * sign_b};
			const double g[3] {2.4, 0.0, 3.2};	// |g| = 4, along +b
			b_grad_z = (b[0] * g[0] + b[1] * g[1] + b[2] * g[2]) / 16.0;
			for (int t {}; t < 2; ++t)
			for (int i {}; i < 2; ++i)
			for (int k {}; k < 4; ++k)
			{
				ne(t,i,0,k) = 2e19;
				te(t,i,0,k) = 60.0 + dte_dz * z[k];
				ti(t,i,0,k) = 90.0 + dti_dz * z[k];
				if (t == 0)
				{
					bX(0,i,0,k) = 2.0 * b[0];
					bY(0,i,0,k) = 2.0 * b[1];
					bZ(0,i,0,k) = 2.0 * b[2];
					gX(0,i,0,k) = g[0];
					gY(0,i,0,k) = g[1];
					gZ(0,i,0,k) = g[2];
				}
			}
		}

		std::pair<Vectors::Vector4D<double>, Vectors::Vector4D<double>>
			run(const Gkyl::Conduction& c) const
		{
			Vectors::Vector4D<double> qe {}, qi {};
			Gkyl::calc_conduction(c, z, ne, te, ti, bX, bY, bZ, gX, gY, gZ,
				qe, qi);
			return {qe, qi};
		}
	};
}

// q = -kappa (b . grad z) dT/dz with Braginskii's kappa at each point;
// it flips with B, and grows as 1 / nu_frac.
TEST(GkylHeatFlux, Conduction)
{
	Gkyl::Conduction c {};
	c.ion_aa = 2.014;
	const double me {Braginskii::me};
	const double mi {Braginskii::mp * c.ion_aa};

	for (const double sign_b : {1.0, -1.0})
	{
		const ConductionCase cc(sign_b);
		const auto [qe, qi] = cc.run(c);
		for (int t {}; t < 2; ++t)
		for (int k {}; k < 4; ++k)
		{
			const double n {cc.ne(t,1,0,k)};
			const double te {cc.te(t,1,0,k)};
			const double ti {cc.ti(t,1,0,k)};
			const double ke {Braginskii::kappa_par(c.coef_e, n, te,
				Braginskii::nu_ei(n, n, te, ti, 1.0, c.ion_aa), me)};
			const double ki {Braginskii::kappa_par(c.coef_i, n, ti,
				Braginskii::nu_ii(n, ti, 1.0, c.ion_aa, n, ti, 1.0,
				c.ion_aa), mi)};
			const double want_e {-ke * cc.b_grad_z * cc.dte_dz};
			const double want_i {-ki * cc.b_grad_z * cc.dti_dz};
			EXPECT_NEAR(qe(t,1,0,k), want_e, 1e-9 * std::abs(want_e));
			EXPECT_NEAR(qi(t,1,0,k), want_i, 1e-9 * std::abs(want_i));

			// Down the temperature gradient: here T falls along +z, so
			// the heat flows along +z, which is along B for sign_b > 0
			EXPECT_GT(qe(t,1,0,k) * sign_b, 0.0);
			EXPECT_GT(qi(t,1,0,k) * sign_b, 0.0);
		}
	}

	// Half the collisions, twice the conduction
	const ConductionCase cc(1.0);
	const auto [qe1, qi1] = cc.run(c);
	c.nu_frac = 0.5;
	const auto [qe2, qi2] = cc.run(c);
	EXPECT_NEAR(qe2(1,0,0,2), 2.0 * qe1(1,0,0,2), 1e-9 * qe2(1,0,0,2));
	EXPECT_NEAR(qi2(1,0,0,2), 2.0 * qi1(1,0,0,2), 1e-9 * qi2(1,0,0,2));
}

// A flux limiter keeps each heat flux below alpha times the free-
// streaming one, n T sqrt(T / m), and doesn't change its sign.
TEST(GkylHeatFlux, ConductionFluxLimit)
{
	const ConductionCase cc(1.0);
	Gkyl::Conduction c {};
	const auto [qe0, qi0] = cc.run(c);
	c.limit_alpha_e = 0.2;
	c.limit_alpha_i = 0.5;
	const auto [qe, qi] = cc.run(c);
	for (int k {}; k < 4; ++k)
	{
		const double n {cc.ne(0,0,0,k)};
		const double te {cc.te(0,0,0,k)};
		const double ti {cc.ti(0,0,0,k)};
		const double ev {Braginskii::qe};
		const double fs_e {n * te * ev * std::sqrt(te * ev / Braginskii::me)};
		const double fs_i {n * ti * ev * std::sqrt(ti * ev
			/ (Braginskii::mp * c.ion_aa))};
		EXPECT_LT(std::abs(qe(0,0,0,k)), 0.2 * fs_e);
		EXPECT_LT(std::abs(qi(0,0,0,k)), 0.5 * fs_i);
		EXPECT_LT(std::abs(qe(0,0,0,k)), std::abs(qe0(0,0,0,k)));
		EXPECT_GT(qe(0,0,0,k) * qe0(0,0,0,k), 0.0);
	}
}

namespace
{
	/**
	* A Gkeyll directory with empty placeholder files for the third
	* moments of chosen frames (has_third_moments only checks that they
	* exist), removed when it goes out of scope.
	*/
	struct MomentDir
	{
		std::filesystem::path dir {};

		MomentDir()
		{
			dir = std::filesystem::temp_directory_path()
				/ ("flan_gkyl_m3_" + std::to_string(::getpid()));
			std::filesystem::create_directories(dir);
		}

		~MomentDir() {std::filesystem::remove_all(dir);}

		/// Adds the files of a frame: M3par and M3perp of each species,
		/// leaving out one if skip names it (e.g. "ion_M3perp")
		void add_frame(const int frame, const std::string& skip = "")
		{
			for (const std::string sp : {"elc", "ion"})
			for (const std::string m : {"M3par", "M3perp"})
			{
				if (sp + "_" + m == skip) continue;
				std::ofstream(dir / ("case-" + sp + "_" + m + "_"
					+ std::to_string(frame) + ".gkyl"));
			}
		}

		Options::Options options() const
		{
			Options::Options opts {};
			opts.set_gkyl_dir(dir.string());
			opts.set_gkyl_casename("case");
			opts.set_gkyl_frame_start(3);
			opts.set_gkyl_frame_end(4);
			return opts;
		}
	};
}

// has_third_moments needs all four files of the frame.
TEST(GkylHeatFlux, HasThirdMoments)
{
	MomentDir md {};
	const auto opts {md.options()};
	EXPECT_FALSE(Gkyl::has_third_moments(opts, 3));
	md.add_frame(3, "ion_M3perp");
	EXPECT_FALSE(Gkyl::has_third_moments(opts, 3));
	md.add_frame(3);
	EXPECT_TRUE(Gkyl::has_third_moments(opts, 3));
	EXPECT_FALSE(Gkyl::has_third_moments(opts, 4));
}

// gkyl_heat_flux: "auto" takes the moments if the first frame has them and
// the conduction otherwise; "moments" and "conduction" are taken as they
// are; "off", or the thermal force or Nanbu collisions off, reads nothing.
TEST(GkylHeatFlux, HeatFluxSource)
{
	using Src = Gkyl::HeatFluxSource;
	MomentDir md {};
	auto opts {md.options()};

	// No third moments
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::conduction);
	opts.set_gkyl_heat_flux("conduction");
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::conduction);
	opts.set_gkyl_heat_flux("off");
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::off);

	// Every frame has them
	md.add_frame(3);
	md.add_frame(4);
	opts.set_gkyl_heat_flux("auto");
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::moments);
	opts.set_gkyl_heat_flux("moments");
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::moments);
	opts.set_gkyl_heat_flux("conduction");
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::conduction);

	// Nothing is needed without the thermal force or Nanbu collisions
	opts.set_gkyl_heat_flux("auto");
	opts.set_imp_thermal_force("off");
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::off);
	opts.set_imp_thermal_force("on");
	opts.set_imp_collisions("off");
	EXPECT_EQ(Gkyl::heat_flux_source(opts), Src::off);
}

// With the moments chosen (or found by "auto" in the first frame), a
// later frame without them stops the run rather than switching the
// thermal force off partway through.
TEST(GkylHeatFlux, MissingMomentsStop)
{
	MomentDir md {};
	auto opts {md.options()};
	md.add_frame(3);
	EXPECT_EXIT(Gkyl::heat_flux_source(opts),
		testing::ExitedWithCode(EXIT_FAILURE), "Frame 4 doesn't have");
	opts.set_gkyl_heat_flux("moments");
	EXPECT_EXIT(Gkyl::heat_flux_source(opts),
		testing::ExitedWithCode(EXIT_FAILURE), "Frame 4 doesn't have");

	// Without the first frame's, "moments" stops too
	opts.set_gkyl_frame_start(2);
	EXPECT_EXIT(Gkyl::heat_flux_source(opts),
		testing::ExitedWithCode(EXIT_FAILURE), "Frame 2 doesn't have");
}
