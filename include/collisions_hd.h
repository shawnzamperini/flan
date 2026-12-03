#pragma once
/**
* @file collisions_hd.h
*
* @brief The heat-flux skew of the background distribution (thermal
*        force) and its sampler, shared by the CPU and the GPU (see
*        host_device.h).
*
* Collisions::nanbu_coll (collisions.cpp) and the GPU's nanbu_coll_kernel
* (cuda/collisions.cu) both sample the background particle an impurity
* collides with through sample_bkg, so the thermal force is the same on
* both. skew_shape is host only: the shape is made once per species
* before the loop and handed to the particles.
*/

#include <cmath>

#include "constants.h"
#include "gpu_real.h"
#include "host_device.h"
#include "pcg32.h"


namespace Collisions
{
	/**
	* @name Heat-flux skew of the background distribution (thermal force)
	*
	* A Maxwellian is symmetric about the flow velocity. With a parallel
	* heat flux q_par, it isn't: in the frame moving with the flow, the
	* fast particles lean toward the direction q_par points (they carry the
	* heat) and the slow ones lean the other way (so there's no net flow).
	* Since Coulomb collisions are strongest with slow particles (the rate
	* goes as 1 / g^3), an impurity colliding with this distribution gets a
	* net push opposite to q_par, i.e., toward higher temperature: the
	* thermal force. Sampling the colliding background particle from the
	* skewed distribution gives it with no separate force term.
	*
	* The skewed distribution is
	*
	*   f = f_M [1 + eps w_par (a + b w^2 + c w^4)],
	*
	* where w = (v - u) / v_th is the velocity relative to the flow in units
	* of the thermal speed v_th = sqrt(T / m), w_par its component along B,
	* eps the size of the skew (skew_eps) and a, b, c its shape (SkewShape):
	* at which speeds the particles lean along the heat flux and at which
	* against it. Any shape used here has the same density, flow and
	* temperature as f_M and a heat flux of exactly q_par. What the shape
	* changes is how hard the skew pushes an impurity: the same heat flux
	* carried by a lean among faster particles pushes less, since fast
	* particles collide less.
	*/
	///@{

	/**
	* Counts from sampling a skewed background distribution, summed
	* over every collision with that species on this MPI rank since the
	* start of the run (or the last reset_skew_counts), GPUs included.
	* They show how well the skew was reproduced: draws where the skew
	* factor is negative were dropped (clipped), so negative / draws is
	* about the share of the distribution that was clipped.
	*/
	struct SkewCounts
	{
		long long samples {};		///< Background particles sampled with a skew
		long long draws {};			///< Candidates drawn from the envelope,
									///< accepted or not
		long long negative {};		///< Draws where the skew factor was < 0
		long long eps_capped {};	///< Samples where |eps| > 1 was capped
	};

	/// Number of fields in SkewCounts, the size of each species' block of
	/// counters on a GPU (in the order of the fields)
	inline constexpr int num_skew_counts {4};

	/// Largest |eps| used. The skew is an expansion meant for small eps,
	/// and at |eps| = 1 it is already negative over a few percent of the
	/// Maxwellian; anything larger is treated as 1 (and counted).
	inline constexpr double max_skew_eps {1.0};

	/**
	* Shape of the skew: the coefficients of f / f_M = 1 + eps w_par
	* (a + b w^2 + c w^4), and the weights of the envelope sample_bkg
	* draws from, per unit |eps| (see skew_envelope): |a| <w>, |b| <w^3>
	* and |c| <w^5>, with <w^k> the averages of the speed's powers over the
	* unit Maxwellian. Made by skew_shape.
	*/
	struct SkewShape
	{
		double a {};
		double b {};
		double c {};
		double env_a {};	///< |a| <w>
		double env_b {};	///< |b| <w^3>
		double env_c {};	///< |c| <w^5>
	};

	/**
	* Averages of the speed's powers over the unit Maxwellian (the speed
	* distribution sqrt(2 / pi) w^2 exp(-w^2 / 2)): <w> = 2 sqrt(2 / pi),
	* <w^3> = 8 sqrt(2 / pi) and <w^5> = 48 sqrt(2 / pi).
	*/
	///@{
	inline constexpr double maxwell_w1 {2.0 * 0.79788456080286536};
	inline constexpr double maxwell_w3 {8.0 * 0.79788456080286536};
	inline constexpr double maxwell_w5 {48.0 * 0.79788456080286536};
	///@}

	/**
	* Size of the heat-flux skew, eps = q_par / (n T v_th), v_th =
	* sqrt(T / m).
	*
	* eps is the heat flux relative to n T v_th, roughly the largest heat
	* flux the plasma could carry (its thermal energy moving at the thermal
	* speed). eps = 0 is a Maxwellian, and |eps| ~ 0.1 is a mild skew. Its
	* sign is q_par's: positive when heat flows along B.
	*
	* @param q_par Parallel conductive heat flux (W/m^2), positive along B.
	* @param n Density of the species (m^-3).
	* @param T Temperature of the species (eV).
	* @param mass_kg Mass of the species (kg).
	* @return eps (dimensionless).
	*/
	FLAN_HD inline double skew_eps(const double q_par, const double n,
		const double T, const double mass_kg)
	{
		const double T_J {T * Constants::ev_to_j};
		const double v_th {std::sqrt(T_J / mass_kg)};
		return q_par / (n * T_J * v_th);
	}

	/**
	* The skew of a species at a point, from its heat flux and the
	* magnetic field there: eps (skew_eps, with the species' density n)
	* and the unit vector along B that w_par is measured along.
	*
	* No heat flux (q_par = 0), or no field to measure it along, gives
	* eps = 0, an unskewed Maxwellian.
	*
	* @param q_par Parallel heat flux of the species (W/m^2).
	* @param n Density of the species (m^-3).
	* @param T Temperature of the species (eV).
	* @param mass_kg Mass of the species (kg).
	* @param bX X component of B at the point (any units).
	* @param bY Y component of B.
	* @param bZ Z component of B.
	* @param[out] b Unit vector along B (unchanged if eps is 0).
	* @return eps.
	*/
	FLAN_HD inline double skew_at(const double q_par, const double n,
		const double T, const double mass_kg, const double bX,
		const double bY, const double bZ, double* b)
	{
		if (q_par == 0.0) return 0.0;
		const double B {std::sqrt(bX * bX + bY * bY + bZ * bZ)};
		if (!(B > 0.0)) return 0.0;
		b[0] = bX / B;
		b[1] = bY / B;
		b[2] = bZ / B;
		return skew_eps(q_par, n, T, mass_kg);
	}

	/**
	* Shape of the skew with a given push on impurities.
	*
	* The three coefficients are fixed by three conditions on the skewed
	* distribution (averages over the Maxwellian, per unit eps):
	*   1. No flow, <w_par^2 (a + b w^2 + c w^4)> = 0: the flow is already
	*      the Maxwellian's drift.
	*   2. The heat flux is q_par, 1/2 <w^2 w_par^2 (...)> = 1.
	*   3. The push on a slow, heavy impurity, which is proportional to the
	*      "friction moment" <w_par^2 (...) / w^3>, is push times what the
	*      lowest-order (Grad 13-moment) shape w_par (w^2 / 5 - 1) gives.
	* They give c = (1 - push) / 25, b = 1/5 - 14 c and a = -1 + 35 c.
	* push = 1 is the Grad shape (c = 0). push < 1 moves the lean to faster
	* particles, which collide less. The envelope's weights (see
	* skew_envelope) follow from a, b and c.
	*
	* push is a property of the background's distribution, not of the
	* impurity. For a fluid background it comes from the closure (see
	* skew_push_ion and skew_push_elec). For a kinetic background it could be
	* computed from the distribution itself.
	*
	* @param push Push on a slow, heavy impurity relative to the Grad
	*        shape's, at the same heat flux.
	* @return The shape.
	*/
	inline SkewShape skew_shape(const double push)
	{
		SkewShape s {};
		s.c = (1.0 - push) / 25.0;
		s.b = 0.2 - 14.0 * s.c;
		s.a = -1.0 + 35.0 * s.c;
		s.env_a = std::fabs(s.a) * maxwell_w1;
		s.env_b = std::fabs(s.b) * maxwell_w3;
		s.env_c = std::fabs(s.c) * maxwell_w5;
		return s;
	}

	/**
	* Push of the ion skew, for a collisional (fluid) background.
	*
	* With the heat flux q = -kappa grad T and Braginskii's ion conductivity
	* kappa = 3.906 n T tau_i / m_i, the Grad shape pushes a slow, heavy
	* impurity of charge Z with a thermal force of 0.6 sqrt(2) 3.906 Z^2
	* grad T = 3.31 Z^2 grad T. The accurate result in that limit, from
	* the full distortion of the ion distribution, is 2.65 Z^2 grad T
	* (Chapman 1958; the limit of the coefficient beta_i in Stangeby's
	* book). The Grad shape puts too much of the lean on slow ions.
	*/
	inline constexpr double skew_push_ion {2.6517
		/ (0.6 * 1.4142135623730951 * 3.906)};

	/**
	* Push of the electron skew, for a collisional (fluid) background.
	*
	* With Braginskii's electron conductivity kappa = 3.16 n T tau_e / m_e,
	* the Grad shape gives a thermal force of 0.6 * 3.16 Z^2 grad T = 1.90
	* Z^2 grad T, but Braginskii's is 0.71 Z^2 grad T: collisions with ions
	* slow fast electrons much less than slow ones, so the real
	* (Spitzer-Harm) distortion sits at high speeds. The values 3.16 and
	* 0.71 are for a hydrogenic plasma (Z_eff = 1).
	*/
	inline constexpr double skew_push_elec {0.71 / (0.6 * 3.16)};

	/**
	* Factor the skewed distribution differs from the Maxwellian by at a
	* velocity, 1 + eps w_par (a + b w^2 + c w^4). Fast particles favor
	* moving along the heat flux, and slow ones against it. It is negative
	* for large enough |eps| in the tails, where the expansion breaks
	* down.
	*
	* @tparam R float or double.
	* @param eps Size of the skew, from skew_eps.
	* @param w_par Velocity relative to the flow along B, in units of
	*        v_th.
	* @param w_sq Square of the velocity relative to the flow, in units of
	*        v_th^2.
	* @param shape Shape of the skew, from skew_shape.
	* @return The factor f / f_M.
	*/
	template <typename R>
	FLAN_HD inline R skew_factor(const R eps, const R w_par, const R w_sq,
		const SkewShape& shape)
	{
		return R(1.0) + eps * w_par * (R(shape.a) + R(shape.b) * w_sq
			+ R(shape.c) * w_sq * w_sq);
	}

	/**
	* The envelope sample_bkg draws candidates from, relative to the
	* Maxwellian, at speed w (in units of v_th):
	*
	*   G(w) = 1 + |eps| (|a| w + |b| w^3 + |c| w^5).
	*
	* Since |w_par| <= w, G is at least the skew factor at every velocity
	* with that speed, whatever its direction, so rejection sampling from
	* f_M G is exact at all speeds.
	*
	* @tparam R float or double.
	* @param eps Size of the skew.
	* @param w Speed relative to the flow, in units of v_th.
	* @param shape Shape of the skew.
	* @return G(w).
	*/
	template <typename R>
	FLAN_HD inline R skew_envelope_at(const R eps, const R w,
		const SkewShape& shape)
	{
		const R w2 {w * w};
		return R(1.0) + FlanMath::fabs(eps) * w
			* (R(FlanMath::fabs(shape.a)) + R(FlanMath::fabs(shape.b)) * w2
			+ R(FlanMath::fabs(shape.c)) * w2 * w2);
	}

	/**
	* Total weight of the envelope f_M G (see skew_envelope_at), the
	* integral of G over the unit Maxwellian: 1 + |eps| (env_a + env_b +
	* env_c). It is the mean number of candidates sample_bkg draws per
	* sample, a little less where draws are clipped. At |eps| = 1 it is
	* about 3 for the ion and electron shapes.
	*
	* @param eps Size of the skew.
	* @param shape Shape of the skew.
	* @return The envelope's weight.
	*/
	FLAN_HD inline double skew_envelope(const double eps,
		const SkewShape& shape)
	{
		return 1.0 + std::fabs(eps)
			* (shape.env_a + shape.env_b + shape.env_c);
	}

	/// Velocity of a sampled background particle (m/s, Cartesian), in
	/// the precision R it was sampled in
	template <typename R>
	struct BkgVelocity
	{
		R vX;
		R vY;
		R vZ;
	};

	/**
	* Samples the velocity of a background particle from a drifting
	* Maxwellian, skewed by a parallel heat flux if eps isn't 0.
	*
	* Unskewed (eps = 0): each component is the flow velocity plus a
	* normally distributed number times the thermal speed v_th =
	* sqrt(T / m) (thermal sampling of the background velocity). Nothing
	* is counted, and the random numbers are the same as before the skew
	* was added, so results without a heat flux haven't changed.
	*
	* Skewed (eps != 0): the distribution is f = f_M [1 + eps w_par
	* (a + b w^2 + c w^4)] (see skew_factor and skew_shape), sampled by
	* rejection from the envelope f_M G(w), G = 1 + |eps| (|a| w + |b| w^3
	* + |c| w^5) (skew_envelope_at), which is at least f_M F everywhere.
	* f_M G is a mixture of four isotropic distributions: the Maxwellian,
	* with weight 1, and w^k f_M for k = 1, 3, 5, with weights |eps|
	* env_a, env_b and env_c. A candidate w = (v - u) / v_th is drawn
	* from one of them, picked by weight: the Maxwellian as three normals,
	* the others as a uniform direction and a speed with w^2 from a gamma
	* distribution of shape (k + 3) / 2 = 2, 3 or 4 and scale 2, a sum of
	* that many exponentials. It is accepted with probability max(F, 0) /
	* G, with w_par = w . b. Accepted draws are distributed as f_M max(F,
	* 0), the skewed distribution with its negative parts set to 0
	* (clipped). Clipping removes a little of the heat flux when the skew
	* is strong: with the ion shape, under 1% at eps = 0.07 and about 14%
	* at eps = 0.3.
	*
	* The mean number of candidates per sample is the envelope's weight,
	* skew_envelope (about 1 + 2 |eps|). A bound on F taken from its
	* largest value up to some speed would be much looser, since F grows
	* as w^5 where f_M is tiny: up to 5 v_th it is 1 + 32 |eps| for the
	* ion shape and 1 + 59 |eps| for the electron shape. On a GPU, the
	* threads of a warp wait for the one that needs the most draws, so
	* the number of draws matters more than its cost suggests.
	*
	* In float (R = float) the draws are next_float and normal_float, the
	* same distributions to float precision. Its acceptance test F / G
	* isn't small, so 24-bit uniforms are fine for it.
	*
	* @tparam R float or double.
	* @param T Temperature of the background species (eV).
	* @param uX Cartesian X flow velocity of the background species (m/s).
	* @param uY Cartesian Y flow velocity (m/s).
	* @param uZ Cartesian Z flow velocity (m/s).
	* @param m Mass of the background species (kg).
	* @param eps Size of the skew (see skew_at), positive when the heat
	*        flows along B, 0 for none. |eps| > max_skew_eps is treated as
	*        max_skew_eps.
	* @param shape Shape of the skew (only used if eps isn't 0).
	* @param b Unit vector along B, 3 values (only used if eps isn't 0).
	* @param rng Random number generator for this particle or thread.
	* @param[in,out] counts Counts a skewed sample's draws are added to.
	* @return Sampled velocity.
	*/
	template <typename R>
	FLAN_HD inline BkgVelocity<R> sample_bkg(const R T, const R uX,
		const R uY, const R uZ, const R m, const R eps,
		const SkewShape& shape, const R* b, pcg32& rng,
		SkewCounts& counts)
	{
		const R v_th {FlanMath::sqrt(T * R(Constants::ev_to_j) / m)};  // m/s

		// Unskewed: a single draw from the drifting Maxwellian
		if (eps == R(0.0))
		{
			const R wX {std_normal<R>(rng)};
			const R wY {std_normal<R>(rng)};
			const R wZ {std_normal<R>(rng)};
			return {uX + v_th * wX, uY + v_th * wY, uZ + v_th * wZ};
		}

		// Skewed: rejection sampling
		counts.samples++;
		R e {eps};
		if (FlanMath::fabs(e) > R(max_skew_eps))
		{
			e = FlanMath::copysign(R(max_skew_eps), e);
			counts.eps_capped++;
		}

		// Weights of the envelope's four parts: the Maxwellian, then
		// w f_M, w^3 f_M and w^5 f_M
		const R ae {FlanMath::fabs(e)};
		const R cum_a {R(1.0) + ae * R(shape.env_a)};
		const R cum_b {cum_a + ae * R(shape.env_b)};
		const R total {cum_b + ae * R(shape.env_c)};

		while (true)
		{
			counts.draws++;

			// A candidate from the envelope
			R wX {};
			R wY {};
			R wZ {};
			const R pick {uniform<R>(rng) * total};
			if (pick < R(1.0))
			{
				wX = std_normal<R>(rng);
				wY = std_normal<R>(rng);
				wZ = std_normal<R>(rng);
			}
			else
			{
				// w^k f_M: w^2 is gamma distributed with shape (k + 3) / 2
				// and scale 2, a sum of that many exponentials of mean 2.
				// 1 - U is in (0, 1], so the log is finite.
				const int n_exp {pick < cum_a ? 2 : (pick < cum_b ? 3 : 4)};
				R w2 {};
				for (int k {}; k < n_exp; ++k)
					w2 -= R(2.0) * FlanMath::log(R(1.0) - uniform<R>(rng));
				const R w {FlanMath::sqrt(w2)};

				// Uniform direction
				const R cos_t {R(2.0) * uniform<R>(rng) - R(1.0)};
				const R sin_t {FlanMath::sqrt(FlanMath::fmax(R(0.0),
					R(1.0) - cos_t * cos_t))};
				const R phi {R(2.0 * Constants::pi) * uniform<R>(rng)};
				wX = w * sin_t * FlanMath::cos(phi);
				wY = w * sin_t * FlanMath::sin(phi);
				wZ = w * cos_t;
			}

			// Accept with probability max(F, 0) / G
			const R w_par {wX * b[0] + wY * b[1] + wZ * b[2]};
			const R w_sq {wX * wX + wY * wY + wZ * wZ};
			const R F {skew_factor(e, w_par, w_sq, shape)};
			if (F <= R(0.0))
			{
				counts.negative++;
				continue;
			}
			const R G {skew_envelope_at(e, FlanMath::sqrt(w_sq), shape)};
			if (uniform<R>(rng) * G < F)
				return {uX + v_th * wX, uY + v_th * wY, uZ + v_th * wZ};
		}
	}

	///@}

	/**
	* @name Nanbu's scattering angle and the velocity change
	*
	* Shared by the CPU (collisions.cpp) and the GPU (cuda/collisions.cu),
	* and templated on the real type T, float or double.
	*
	* Both work with u = 1 - cos chi rather than chi or cos chi. With
	* s ~ 1e-4 most collisions turn the velocity by a tiny angle, and the
	* mean of u is what sets the friction and the diffusion. Written as
	* cos chi = 1 + s log U and turned back into 1 - cos chi (or into chi
	* through acos, then cos chi again), u keeps only the digits of cos chi
	* below 1: about 12 of 16 in double at s ~ 1e-4, and about 3 of 7 in
	* float. Computed as u directly, there's no such cancellation, and
	* sin chi = sqrt(u (2 - u)) needs no acos, sin or cos.
	*/
	///@{

	/**
	* Samples u = 1 - cos chi for Nanbu's scattering angle (Eq. 17 of
	* Nanbu, Phys. Rev. E 55, 4642 (1997)), by inverting the cumulative
	* distribution set by A, f(cos chi) ~ exp(A cos chi).
	*
	* The inversion cos chi = log(exp(-A) + 2 U sinh A) / A is rewritten
	* as u = -log(U + (1 - U) exp(-2 A)) / A, the same in exact
	* arithmetic, with no overflow of exp(A) for large A. With
	* x = (1 - U) expm1(-2 A), from 0 to -1, the argument of the log is
	* 1 + x, and it's evaluated in the form without cancellation:
	*
	*     u = -log1p(x) / A                       for x > -1/2,
	*     u = -log(U + (1 - U) exp(-2 A)) / A     for x <= -1/2.
	*
	* log1p alone would be taken near -1 for small U and large A, where it
	* magnifies the rounding of x by 1 / (1 + x); the log alone would be
	* taken near 1 for small A, and lose the digits of x. As before, s < 0.02
	* uses the small-s limit u = -s log U, and s > 6 the isotropic
	* u = 2 (1 - U). U is held to at least 1e-12 so log U is finite, and u
	* to [0, 2] against rounding.
	*
	* @tparam T float or double.
	* @param s Nanbu's s for this collision.
	* @param A Nanbu's A for this s.
	* @param U Uniform random number in [0, 1).
	* @return u = 1 - cos chi, from 0 to 2.
	*/
	template <typename T>
	FLAN_HD inline T nanbu_one_minus_cos(const T s, const T A, T U)
	{
		U = FlanMath::fmax(U, T(1.0e-12));
		T u {};
		if (s < T(0.02)) u = -s * FlanMath::log(U);
		else if (s > T(6.0)) u = T(2.0) * (T(1.0) - U);
		else
		{
			const T x {(T(1.0) - U) * FlanMath::expm1(T(-2.0) * A)};
			if (x > T(-0.5)) u = -FlanMath::log1p(x) / A;
			else u = -FlanMath::log(U + (T(1.0) - U)
				* FlanMath::exp(T(-2.0) * A)) / A;
		}

		// A NaN stays NaN (fmax and fmin return the other argument, so
		// test it first) for the caller to report
		if (u != u) return u;
		return FlanMath::fmin(T(2.0), FlanMath::fmax(T(0.0), u));
	}

	/**
	* The change of the impurity's velocity in one Nanbu collision
	* (Eq. 20a): dv = -mu (g u + h sin chi), with u = 1 - cos chi, g the
	* relative velocity, h perpendicular to g with |h| = |g| at the random
	* azimuth eps, and mu = m_b / (m_a + m_b). The caller adds dv to the
	* velocity, which stays double, so a small dv computed in float isn't
	* lost against the velocity's own rounding.
	*
	* The case of g along X (g_perp, g's part across X, is 0) is handled
	* separately, since h divides by g_perp. Any g_perp above 0 is safe:
	* gY and gZ are at most g_perp, so the ratios stay at most 1.
	*
	* @tparam T float or double.
	* @param gX Cartesian X component of g (m/s).
	* @param gY Cartesian Y component of g (m/s).
	* @param gZ Cartesian Z component of g (m/s).
	* @param u 1 - cos chi, from nanbu_one_minus_cos.
	* @param mu Mass ratio m_b / (m_a + m_b), with a the impurity and b the
	*        background species.
	* @param U_eps Uniform random number in [0, 1) for the azimuth,
	*        eps = 2 pi U_eps.
	* @param[out] dv The velocity change (m/s), 3 values.
	*/
	template <typename T>
	FLAN_HD inline void nanbu_velocity_change(const T gX, const T gY,
		const T gZ, const T u, const T mu, const T U_eps, T* dv)
	{
		const T g_perp {FlanMath::sqrt(gY * gY + gZ * gZ)};
		const T g {FlanMath::sqrt(gX * gX + gY * gY + gZ * gZ)};
		const T eps {T(2.0 * Constants::pi) * U_eps};
		const T cos_eps {FlanMath::cos(eps)};
		const T sin_eps {FlanMath::sin(eps)};

		T hX {};
		T hY {};
		T hZ {};
		if (!(g_perp > T(0.0)))
		{
			hX = T(0.0);
			hY = g * cos_eps;
			hZ = g * sin_eps;
		}
		else
		{
			hX = g_perp * cos_eps;
			hY = -(gY * gX * cos_eps + g * gZ * sin_eps) / g_perp;
			hZ = -(gZ * gX * cos_eps - g * gY * sin_eps) / g_perp;
		}

		const T sin_chi {FlanMath::sqrt(u * (T(2.0) - u))};
		dv[0] = -mu * (gX * u + hX * sin_chi);
		dv[1] = -mu * (gY * u + hY * sin_chi);
		dv[2] = -mu * (gZ * u + hZ * sin_chi);
	}

	///@}

}  // namespace Collisions
