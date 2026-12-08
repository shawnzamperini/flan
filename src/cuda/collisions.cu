/**
* @file  collisions.cu
*
* @brief CUDA routines for updating particle velocity due to Coulomb
*        collisions via the Nanbu algorithm.
*
* GPU version of collisions.cpp. Derivation and steps taken from:
* Nanbu, K. Theory of cumulative small-angle collisions in plasmas.
* Phys. Rev. E 55, 4642–4652 (1997).
*
* Each time step, the cumulative effect of all the small-angle collisions
* with a background species is replaced by a single deflection of the
* relative velocity by an angle chi. How collisional the step is is set by
* s, which sets the shape A(s) of the distribution chi is sampled from.
*/
#include <array>
#include <cuda_runtime.h>
#include <cstdio>
#include <math.h>

#include "background_device.h"
#include "collisions_hd.h"
#include "errors.h"
#include "constants.h"
#include "options_device.h"
#include "pcg32.h"
#include "slots_device.h"

#include "impurity_stats.cuh"
#include "interpolate.cuh"
#include "nanbu_s_a.cuh"
#include "utilities.cuh"


namespace Collisions
{
	/**
	* Values returned from nanbu_calc_s_cuda, in the GPU's working
	* precision: the s term and the Cartesian components of the relative
	* velocity (m/s).
	*/
	struct NanbuSResult
	{
		GpuReal s;
		GpuReal gX;
		GpuReal gY;
		GpuReal gZ;
	};

	/**
	* Calculates the electron Debye length,
	* lambda_D = sqrt(eps0 kTe / (ne e^2)).
	*
	* @param te Electron temperature (eV).
	* @param ne Electron density (m^-3).
	* @return Debye length (m).
	*/
	__device__ __forceinline__
	double calc_debye_length_cuda(const double te, const double ne)
	{
		return sqrt(Constants::eps0 * te * Constants::ev_to_j / 
			(ne * Constants::charge_e * Constants::charge_e)); 
	}


	/**
	* Device version of Collisions::nanbu_s_coeff: the part of the s term
	* in the Nanbu collision model (Eq. 19) that is the same for every
	* background particle the impurity could collide with at this location,
	* s = coeff * dt / g^3. It is calculated once per particle and time
	* step, however many sub-steps the collision is split into.
	*
	* The Coulomb logarithm uses the Debye length and the expectation
	* value of the impact parameter b0, and is held at or above 1. The
	* background species is assumed to be singly charged with ni = ne. A
	* message is printed if the Coulomb logarithm is NaN.
	*
	* @param q Charge state of the impurity. Must not be 0.
	* @param T Temperature of the background species colliding with the
	*        impurity (eV).
	* @param Te Electron temperature (eV), used for the Debye length.
	* @param ne Electron density (m^-3).
	* @param imp_mass Mass of the impurity (kg).
	* @param mass_kg Mass of the background species (kg).
	* @return coeff (m^3/s^4), so that s = coeff * dt / g^3.
	*/
	__device__ __forceinline__
	double nanbu_s_coeff_cuda(const int q, const double T, const double Te,
		const double ne, const double imp_mass, const double mass_kg)
	{
		// Reduced mass
		const double mu_ab = imp_mass * mass_kg / (imp_mass + mass_kg);

		double expect_g_sq = 3.0 * T * Constants::ev_to_j / mu_ab;

		expect_g_sq = fmax(expect_g_sq, 1.0e-3);

		// Impact parameter, b0
		const double expect_b0 = q * Constants::charge_e * Constants::charge_e /
			(2.0 * Constants::pi * Constants::eps0 * mu_ab * expect_g_sq);

		// Debye length
		const double debye_length = calc_debye_length_cuda(Te, ne);

		// Coloumb logarithm, checking for NaNs and not letting it go below 1
		double ln_alpha = log(debye_length / expect_b0);
		if (isnan(ln_alpha)) printf("nan ln_alpha\n");
		ln_alpha = fmax(ln_alpha, 1.0);

		// Everything in s but dt / g^3
		const double square_term = q * Constants::charge_e * 
			Constants::charge_e / (Constants::eps0 * mu_ab);
		return ln_alpha / (4.0 * Constants::pi) * square_term *
			square_term * ne;

	}  // nanbu_s_coeff_cuda


	/**
	* Samples the background particle an impurity collides with from a
	* drifting Maxwellian (flow plus thermal sampling), skewed by the heat
	* flux if eps isn't 0 (the thermal force, see sample_bkg in
	* collisions_hd.h, which the CPU uses too), and calculates the s term
	* in the Nanbu collision model (Eq. 19) for that pair, s = s_coeff * dt
	* / g^3, with g their relative speed. The instantaneous g is used for
	* both its direction and its magnitude, as in Nanbu's paper.
	*
	* Each call samples a new background particle, so calling it once per
	* sub-step is what lets the impurity meet several of them in one time
	* step.
	*
	* Done in GpuReal. The impurity's velocity is a RealPair (gpu_real.h),
	* so the sub-steps' changes to it keep double's precision without
	* FP64 instructions; g is its hi part minus the sample, plus lo.
	* s_coeff * dt is formed by the caller in double: s_coeff alone is up
	* to about 1e29 m^3/s^4 for electrons, and divided by a small g^3 it
	* could pass float's largest value (3e38), where s_coeff * dt / g^3
	* can't for any g a plasma has.
	*
	* @param s_coeff_dt s_coeff (from nanbu_s_coeff_cuda, at the impurity
	*        location) times the time this collision covers (the time
	*        step, or one sub-step of it), in m^3/s^3.
	* @param T Temperature of the background species colliding with the
	*        impurity (eV).
	* @param mass_kg Mass of the background species (kg).
	* @param uX Cartesian X flow velocity of the background at the impurity
	*        location (m/s).
	* @param uY Cartesian Y flow velocity (m/s).
	* @param uZ Cartesian Z flow velocity (m/s).
	* @param v Cartesian velocity of the impurity (m/s), 3 values.
	* @param eps Heat-flux skew of the background species (see skew_at),
	*        0 for none.
	* @param shape Shape of the skew (only used if eps isn't 0).
	* @param b Unit vector along B, 3 values (only used if eps isn't 0).
	* @param rng Random number generator for this particle.
	* @param[in,out] skew_counts Counts for the skewed sampler.
	* @return The s term and the Cartesian components of the relative
	*         velocity (m/s).
	*/
	__device__ __forceinline__
	NanbuSResult nanbu_calc_s_cuda(const GpuReal s_coeff_dt,
		const GpuReal T, const GpuReal mass_kg, const GpuReal uX,
		const GpuReal uY, const GpuReal uZ, const RealPair* v,
		const GpuReal eps, const SkewShape& shape,
		const GpuReal* b, pcg32& rng, SkewCounts& skew_counts)
	{
		// Sample background particle velocity
		const BkgVelocity<GpuReal> bkg_v {sample_bkg(T, uX, uY, uZ, mass_kg,
			eps, shape, b, rng, skew_counts)};

		// Instantaneous relative velocity
		const GpuReal gX {(v[0].hi - bkg_v.vX) + v[0].lo};
		const GpuReal gY {(v[1].hi - bkg_v.vY) + v[1].lo};
		const GpuReal gZ {(v[2].hi - bkg_v.vZ) + v[2].lo};

		// Magnitude, at least 1e-3 m/s
		const GpuReal g {FlanMath::fmax(FlanMath::sqrt(gX * gX + gY * gY
			+ gZ * gZ), GpuReal(1.0e-3))};

		// Calculate s (Eq. 19)
		return {s_coeff_dt / (g * g * g), gX, gY, gZ};

	}  // nanbu_calc_s_cuda


	/**
	* Device version of Collisions::nanbu_s0: the Nanbu s term for a
	* background particle moving at its thermal speed v_th = sqrt(T / m)
	* relative to the impurity, which measures how collisional the time
	* step is.
	*
	* @param s_coeff From nanbu_s_coeff_cuda.
	* @param dt Time step (s).
	* @param T Temperature of the background species (eV).
	* @param mass_kg Mass of the background species (kg).
	* @return s0 (dimensionless).
	*/
	__device__ __forceinline__
	double nanbu_s0_cuda(const double s_coeff, const double dt,
		const double T, const double mass_kg)
	{
		const double v_th = sqrt(T * Constants::ev_to_j / mass_kg);
		return s_coeff * dt / (v_th * v_th * v_th);
	}


	/**
	* Device version of Collisions::nanbu_num_substeps (see collisions.h
	* for why collisions are sub-cycled): the number of sub-steps to split
	* one Nanbu collision into so each has s0 at or below target, at most
	* cap. 1 if s0 is at or below target or isn't a number.
	*
	* @param s0 From nanbu_s0_cuda, for the full time step.
	* @param target Largest s0 a sub-step is meant to have
	*        (imp_coll_subcycle_target).
	* @param cap Largest number of sub-steps (imp_coll_subcycle_cap).
	* @return Number of sub-steps, from 1 to cap.
	*/
	__device__ __forceinline__
	int nanbu_num_substeps_cuda(const double s0, const double target,
		const int cap)
	{
		// Also catches NaN, for which the comparison is false
		if (!(s0 > target)) return 1;

		// Compare as doubles first: s0 / target can be far too large for
		// an int in very collisional plasma
		const double n = ceil(s0 / target);
		if (n >= cap) return cap;
		const int n_int = static_cast<int>(n);
		return n_int < 1 ? 1 : n_int;
	}


	/**
	* Calculates the A term in the Nanbu collision model (Eq. 13), which sets
	* the shape of the distribution the deflection angle is sampled from.
	*
	* For s < 0.01 (weakly collisional) A = 1 / s, and for s > 5 (strongly
	* collisional) A = 3 exp(-s). In between, A is linearly interpolated
	* from the precomputed table in nanbu_s_a.cuh, which was calculated
	* using python/calc_nanbu_A.py. All in GpuReal, the table included.
	*
	* @param s The s term from nanbu_calc_s_cuda.
	* @return The A term.
	*/
	__device__
	GpuReal nanbu_calc_A_cuda(const GpuReal s)
	{
		// Not very collisional approximation
		if (s < GpuReal(0.01)) return GpuReal(1.0) / s;

		// Very collisional approximation
		if (s > GpuReal(5.0)) return GpuReal(3.0) * FlanMath::exp(-s);

		// In between, from the table in nanbu_s_a.cuh (calculated with
		// python/calc_nanbu_A.py), with the uniform spacing interpolation
		// like the CPU code, since it's much faster
		return Utilities::linear_interpolate_uniform_cuda(Nanbu::s, Nanbu::A,
			s);
	}  // nanbu_calc_A


	/**
	* Kernel that interpolates the plasma at each live, charged slot once
	* per step for both species' collisions, and works out how many
	* sub-steps each collision takes (see prepare_collisions_gpu).
	*
	* ne, Te and Ti are interpolated at the particle location (along the
	* field line in a zone with a zShift table) and held at or above
	* min_ne, min_te and min_ti; the flow likewise. With imp_thermal_force
	* on, each species' parallel heat flux is interpolated where the
	* background has it, and B where either is nonzero, for the skew in
	* nanbu_coll_kernel. The values are those nanbu_coll_kernel used to
	* interpolate itself, once for each species.
	*
	* Dead and neutral slots get 0 sub-steps and nothing else is written.
	*
	* @param slots_d Particle slots on the device. The coll_* arrays are
	*        written.
	* @param bkg_d Background plasma on the device.
	* @param dt Time step (s).
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param opts_d Simulation options on the device, used for min_ne,
	*        min_te, min_ti, imp_coll_subcycle_target,
	*        imp_coll_subcycle_cap and imp_thermal_force.
	*/
	__global__
	void collision_prep_kernel(Slots::SlotsDevice slots_d,
		const Background::BackgroundDevice bkg_d, const double dt,
		const double elec_mass_amu, const double ion_mass_amu,
		const Options::OptionsDevice* opts_d)
	{
		const int i {Slots::slot_of_thread(slots_d)};
		if (i < 0) return;

		// Dead or neutral: no collisions
		const int q {slots_d.q[i]};
		if (slots_d.state[i] > 0 || q == 0)
		{
			slots_d.coll_nsub_i[i] = 0;
			slots_d.coll_nsub_e[i] = 0;
			return;
		}

		const int zone {slots_d.zone[i]};
		const double t {slots_d.t[i]};
		const double x {slots_d.x[i]};
		const double y {slots_d.y[i]};
		const double z {slots_d.z[i]};

		// Interpolation stencil at this location for the 4D arrays
		Interpolate::InterpolationStencil stencil_4d
			{Interpolate::build_stencil_4d(bkg_d, zone, slots_d.tidx[i],
			slots_d.xidx[i], slots_d.yidx[i], slots_d.zidx[i], t, x, y, z)};

		// ne, Te and Ti at the particle (along the field line in a zone
		// with a zShift table, as Background::interp_ne on the CPU), not
		// below the minimums: they can go below zero near the edge of grids
		const double ne {fmax(Interpolate::interp_plasma(bkg_d, bkg_d.ne,
			stencil_4d, zone, t, x, y, z), opts_d->min_ne)};
		const double Te {fmax(Interpolate::interp_plasma(bkg_d, bkg_d.te,
			stencil_4d, zone, t, x, y, z), opts_d->min_te)};
		const double Ti {fmax(opts_d->min_ti, Interpolate::interp_plasma(
			bkg_d, bkg_d.ti, stencil_4d, zone, t, x, y, z))};

		double u[3];
		Interpolate::interp_plasma_vec3(bkg_d, bkg_d.uX, bkg_d.uY, bkg_d.uZ,
			stencil_4d, zone, t, x, y, z, u);

		// Parallel heat fluxes for the thermal force (along the field line
		// like ne, as on the CPU), and B to measure them along where
		// either is nonzero
		double q_par_e {};
		double q_par_i {};
		if (opts_d->imp_thermal_force == 1)
		{
			if (bkg_d.q_par_e != nullptr)
			{
				q_par_e = Interpolate::interp_plasma(bkg_d, bkg_d.q_par_e,
					stencil_4d, zone, t, x, y, z);
			}
			if (bkg_d.q_par_i != nullptr)
			{
				q_par_i = Interpolate::interp_plasma(bkg_d, bkg_d.q_par_i,
					stencil_4d, zone, t, x, y, z);
			}
		}
		double bX {};
		double bY {};
		double bZ {};
		if (q_par_e != 0.0 || q_par_i != 0.0)
		{
			if (bkg_d.tor_angle != nullptr)
			{
				double B[3];
				Interpolate::interp_vec3_rotated(bkg_d, bkg_d.bX, bkg_d.bY,
					bkg_d.bZ, stencil_4d, zone, t, x, y, z, B);
				bX = B[0];
				bY = B[1];
				bZ = B[2];
			}
			else
			{
				bX = Interpolate::interpolate_field_4d(bkg_d.bX, stencil_4d,
					t, x, y, z);
				bY = Interpolate::interpolate_field_4d(bkg_d.bY, stencil_4d,
					t, x, y, z);
				bZ = Interpolate::interpolate_field_4d(bkg_d.bZ, stencil_4d,
					t, x, y, z);
			}
		}

		slots_d.coll_ne[i] = static_cast<GpuReal>(ne);
		slots_d.coll_te[i] = static_cast<GpuReal>(Te);
		slots_d.coll_ti[i] = static_cast<GpuReal>(Ti);
		slots_d.coll_uX[i] = static_cast<GpuReal>(u[0]);
		slots_d.coll_uY[i] = static_cast<GpuReal>(u[1]);
		slots_d.coll_uZ[i] = static_cast<GpuReal>(u[2]);
		slots_d.coll_bX[i] = static_cast<GpuReal>(bX);
		slots_d.coll_bY[i] = static_cast<GpuReal>(bY);
		slots_d.coll_bZ[i] = static_cast<GpuReal>(bZ);
		slots_d.coll_q_par_e[i] = static_cast<GpuReal>(q_par_e);
		slots_d.coll_q_par_i[i] = static_cast<GpuReal>(q_par_i);

		// Sub-steps for each species (see the notes on sub-cycling in
		// collisions.h and nanbu_coll_kernel)
		const double elec_kg {elec_mass_amu * Constants::amu_to_kg};
		const double ion_kg {ion_mass_amu * Constants::amu_to_kg};
		slots_d.coll_nsub_i[i] = nanbu_num_substeps_cuda(nanbu_s0_cuda(
			nanbu_s_coeff_cuda(q, Ti, Te, ne, slots_d.mass, ion_kg), dt, Ti,
			ion_kg), opts_d->imp_coll_subcycle_target,
			opts_d->imp_coll_subcycle_cap);
		slots_d.coll_nsub_e[i] = nanbu_num_substeps_cuda(nanbu_s0_cuda(
			nanbu_s_coeff_cuda(q, Te, Te, ne, slots_d.mass, elec_kg), dt, Te,
			elec_kg), opts_d->imp_coll_subcycle_target,
			opts_d->imp_coll_subcycle_cap);
	}  // collision_prep_kernel


	/**
	* Kernel that updates the Cartesian velocity of each particle due to
	* Coulomb collisions with one background species using the Nanbu model.
	*
	* One thread handles one slot, and dead and neutral particles are
	* skipped. ne, Te (and Ti for ions), the flow and the number of
	* sub-steps are those collision_prep_kernel stored for the slot this
	* step (in the coll_* arrays), so it must have run since the particles
	* last moved. Then s, A and 1 - cos chi are calculated and the velocity
	* is changed with nanbu_velocity_change (collisions_hd.h). Since this
	* happens after the Boris update, the updated velocity is v at n+1/2. A
	* message is printed if 1 - cos chi is NaN.
	*
	* Where the time step is too collisional for the model, the collision
	* is split into sub-steps, each with a newly sampled background
	* particle, set by imp_coll_subcycle_target and imp_coll_subcycle_cap
	* (see the notes on sub-cycling in collisions.h).
	*
	* With imp_thermal_force on and heat fluxes in the background, the
	* colliding background particle is skewed by that species' parallel
	* heat flux (coll_q_par_e or coll_q_par_i), which gives the
	* electron or ion thermal force, as nanbu_coll does on the CPU. The
	* sampler's counts are added to skew_d with atomicAdd, only where
	* nonzero, since most particles in most steps have none.
	*
	* @param slots_d Particle slots on the device. The velocities are
	*        updated in place.
	* @param bkg_d Background plasma on the device.
	* @param elec If true, collide with electrons (Te). Otherwise collide
	*        with ions (Ti).
	* @param dt Time step (s).
	* @param stats_d Impurity statistics on the device. Currently unused,
	*        since recording s is commented out.
	* @param rngs_d Random number generators on the device, one per slot.
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param opts_d Simulation options on the device, used for min_ne,
	*        min_te, min_ti, imp_coll_subcycle_target,
	*        imp_coll_subcycle_cap and imp_thermal_force.
	* @param shape Shape of this species' skew (skew_shape).
	* @param skew_d This species' counters for the skewed sampler
	*        (num_skew_counts values, in the order of SkewCounts), or
	*        nullptr to not count.
	*/
	__global__
	void nanbu_coll_kernel(Slots::SlotsDevice slots_d, 
		const Background::BackgroundDevice bkg_d, bool elec, const double dt, 
		ImpurityStats::StatisticsDevice stats_d, pcg32* rngs_d, 
		const double elec_mass_amu, const double ion_mass_amu, 
		const Options::OptionsDevice* opts_d, const SkewShape shape,
		unsigned long long* skew_d)
	{
		// Derivation and steps taken from:
		// Nanbu, K. Theory of cumulative small-angle collisions in plasmas. 
		// Phys. Rev. E 55, 4642–4652 (1997).

		// This thread's slot (the next live one, see slot_of_thread)
		const int i {Slots::slot_of_thread(slots_d)};
		if (i < 0) return;

		// If particle isn't alive then skip
		if (slots_d.state[i] > 0) return;

		// Neutral particles do not scatter, so skip. Without this you will
		// get an crash (or hang) anyways.
		int q {slots_d.q[i]};
		if (q == 0) return;

		// The plasma at the particle, from collision_prep_kernel. The
		// species colliding with the impurity: electrons (Te) if elec,
		// ions (Ti) if not.
		// The velocity as GpuReal pairs (gpu_real.h) through the
		// sub-steps: each change keeps double's precision (see Precision
		// on the GPU, code-structure.md) without an FP64 instruction per
		// sub-step
		RealPair v[3] {RealPair::from(slots_d.vX[i]),
			RealPair::from(slots_d.vY[i]), RealPair::from(slots_d.vZ[i])};
		const double ne {slots_d.coll_ne[i]};
		const double Te {slots_d.coll_te[i]};
		const double T {elec ? Te : slots_d.coll_ti[i]};
		const double mass_kg {(elec ? elec_mass_amu : ion_mass_amu)
			* Constants::amu_to_kg};

		// Everything in s but dt / g^3 (see nanbu_s_coeff_cuda), and the
		// background flow. Neither changes during the time step, so they
		// are worked out once, before the sub-steps. s_coeff is done in
		// double: its SI products (the reduced mass of an impurity and an
		// electron, about 1e-55 kg^2 before the division) are outside
		// float's range.
		const double s_coeff {nanbu_s_coeff_cuda(q, T, Te, ne, slots_d.mass,
			mass_kg)};
		const GpuReal uX {slots_d.coll_uX[i]};
		const GpuReal uY {slots_d.coll_uY[i]};
		const GpuReal uZ {slots_d.coll_uZ[i]};

		// Heat-flux skew of the species colliding with the impurity
		// (thermal force): eps from its parallel heat flux, with ni = ne,
		// and the unit vector along B it's measured along. Where q_par = 0
		// (or the thermal force is off), no skew.
		// Worked out once in double, then used in GpuReal.
		double eps_d {};
		double b_d[3] {};
		const double q_par {elec ? slots_d.coll_q_par_e[i]
			: slots_d.coll_q_par_i[i]};
		if (q_par != 0.0)
		{
			eps_d = skew_at(q_par, ne, T, mass_kg, slots_d.coll_bX[i],
				slots_d.coll_bY[i], slots_d.coll_bZ[i], b_d);
		}
		const GpuReal eps {static_cast<GpuReal>(eps_d)};
		const GpuReal b[3] {static_cast<GpuReal>(b_d[0]),
			static_cast<GpuReal>(b_d[1]), static_cast<GpuReal>(b_d[2])};
		SkewCounts skew_counts {};

		// The species' temperature and mass, and the mass ratio of the
		// velocity change, in GpuReal for the sub-steps
		const GpuReal T_r {static_cast<GpuReal>(T)};
		const GpuReal mass_r {static_cast<GpuReal>(mass_kg)};
		const GpuReal mu {static_cast<GpuReal>(mass_kg
			/ (slots_d.mass + mass_kg))};

		// Sub-cycling. Nanbu's model collides the impurity with ONE
		// background particle per call. The friction force comes mostly
		// from slow background particles (s ~ 1 / g^3), and when the time
		// step is long for them (s >> 1) that one collision is already
		// fully random: it can't count for more, though in reality the
		// impurity would have met many slow particles in that time. The
		// force then comes out too weak. So when the step is too
		// collisional, it is split into n_sub collisions of dt / n_sub,
		// each with a newly sampled background particle. With n_sub = 1
		// this is the plain model. See the notes in collisions.h. n_sub
		// was worked out by collision_prep_kernel.
		const int n_sub {elec ? slots_d.coll_nsub_e[i]
			: slots_d.coll_nsub_i[i]};
		const double dt_sub {dt / n_sub};

		// s = s_coeff * dt_sub / g^3, with s_coeff * dt_sub formed in
		// double (see nanbu_calc_s_cuda)
		const GpuReal s_coeff_dt {static_cast<GpuReal>(s_coeff * dt_sub)};

		// The slot's generator, copied in for the sub-steps and written
		// back after them, so its state can stay in registers: drawn from
		// through rngs_d[i], every draw read and wrote it through the
		// cache, which limited the kernel once its arithmetic was float
		pcg32 rng {rngs_d[i]};

		for (int i_sub {}; i_sub < n_sub; ++i_sub)
		{

		// The Nanbu model has three main variables in it:
		// s:    How collisional is this (sub-)step?
		// A(s): What is the shape of the scattering distribution? A(s) is
		//       the PDF.
		// chi:  What is the actual deflection angle this time? 1 - cos chi
		//       is sampled by inverting the CDF of the PDF that A(s) sets.

		// Sample a background particle and calculate s (Eq. 19) for it,
		// with the impurity velocity as it is after the previous sub-steps.
		const NanbuSResult s_res {nanbu_calc_s_cuda(s_coeff_dt, T_r, mass_r,
			uX, uY, uZ, v, eps, shape, b, rng, skew_counts)};
		const GpuReal s {s_res.s};
		const GpuReal gX {s_res.gX};
		const GpuReal gY {s_res.gY};
		const GpuReal gZ {s_res.gZ};

		// Add to running sum of s values in each cell so we can do an average
		// later. Only consider for ions since they are the dominant collision
		// but no reason this can't be expanded for electrons as well. 
		// Generally leave this commented out unless you are investigating the 
		// collision model.
		/*
		if (!elec)
		{
			const std::size_t idx {ImpurityStats::index(stats_d, zone,
				slots_d.tidx[i], slots_d.xidx[i], slots_d.yidx[i],
				slots_d.zidx[i])};
			double p_w_dt {slots_d.weight[i] * dt_sub};  // Change to float

			atomicAdd(&stats_d.s[idx], s * p_w_dt);
		}
		*/

		// Calcluate A (Eq. 13)
		const GpuReal A {nanbu_calc_A_cuda(s)};

		// Sample u = 1 - cos chi for the deflection angle chi (Eq. 17)
		const GpuReal u {nanbu_one_minus_cos(s, A,
			uniform<GpuReal>(rng))};
		if (isnan(u))
		{
			printf("Error! 1 - cos chi = nan\n");
			printf("  T   = %.17e\n", T);
			printf("  Te  = %.17e\n", Te);
			printf("  ne  = %.17e\n", ne);
			printf("  s   = %.17e\n", static_cast<double>(s));
			printf("  A   = %.17e\n", static_cast<double>(A));
		}

		// Velocity change (Eq. 20a), added to the double velocity. The
		// next sub-step collides from the changed velocity.
		GpuReal dv[3] {};
		nanbu_velocity_change(gX, gY, gZ, u, mu,
			uniform<GpuReal>(rng), dv);
		v[0].add(dv[0]);
		v[1].add(dv[1]);
		v[2].add(dv[2]);

		}  // sub-steps
		rngs_d[i] = rng;

		// Update impurity velocity, which is v_n+1/2 since this is happening
		// after the Boris update.
		slots_d.vX[i] = v[0].value();
		slots_d.vY[i] = v[1].value();
		slots_d.vZ[i] = v[2].value();

		// The skewed sampler's counts, in the order of SkewCounts
		if (skew_d != nullptr && skew_counts.samples != 0)
		{
			const long long c[num_skew_counts] {skew_counts.samples,
				skew_counts.draws, skew_counts.negative,
				skew_counts.eps_capped};
			for (int k {}; k < num_skew_counts; ++k)
			{
				if (c[k] != 0)
				{
					atomicAdd(&skew_d[k],
						static_cast<unsigned long long>(c[k]));
				}
			}
		}
	}  // nanbu_coll_kernel


	/**
	* Launches collision_prep_kernel, which interpolates the plasma at each
	* live, charged slot once for both species' collisions and works out
	* their sub-steps (the coll_* arrays of slots_d). It must run after
	* the particles last moved or changed charge, before the collision
	* kernels.
	*
	* Uses blocks of Slots::heavy_block_size threads, one thread per live
	* slot. The launch is asynchronous, except in DEBUG builds, where it
	* waits for the kernel to finish and prints any error.
	*
	* @param slots_d Particle slots on the device.
	* @param bkg_d Background plasma on the device.
	* @param dt Time step (s).
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param opts_d Simulation options on the device.
	*/
	void prepare_collisions_gpu(Slots::SlotsDevice& slots_d,
		const Background::BackgroundDevice& bkg_d, const double dt,
		const double elec_mass_amu, const double ion_mass_amu,
		const Options::OptionsDevice* opts_d)
	{
		const int blockSize {Slots::heavy_block_size};
		const int gridSize {Slots::num_blocks(slots_d, blockSize)};
		if (gridSize == 0) return;	// no live slots

		collision_prep_kernel<<<gridSize, blockSize>>>(slots_d, bkg_d, dt,
			elec_mass_amu, ion_mass_amu, opts_d);

#ifdef DEBUG
		cudaError_t err {cudaDeviceSynchronize()};
		if (err != cudaSuccess)
		{
			printf("collision_prep_kernel error: %s\n",
				cudaGetErrorString(err));
		}
#endif
	}  // prepare_collisions_gpu


	/**
	* Launches nanbu_coll_kernel for one background species, with the
	* values prepare_collisions_gpu stored.
	*
	* Uses blocks of Slots::heavy_block_size threads, one thread per live
	* slot. The launch is asynchronous, except in DEBUG builds, where it
	* waits for the kernel to finish and prints any error.
	*
	* @param slots_d Particle slots on the device.
	* @param bkg_d Background plasma on the device.
	* @param elec If true, collide with electrons. Otherwise collide with
	*        ions.
	* @param dt Time step (s).
	* @param imp_stats_d Impurity statistics on the device.
	* @param rngs_d Random number generators on the device, one per slot.
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param opts_d Simulation options on the device.
	* @param skew_d Counters for the skewed sampler, ions then electrons
	*        (2 num_skew_counts values), or nullptr to not count.
	*/
	static void collide_species_gpu(Slots::SlotsDevice& slots_d,
		const Background::BackgroundDevice& bkg_d, const bool elec,
		const double dt, ImpurityStats::StatisticsDevice& imp_stats_d,
		pcg32* rngs_d, const double elec_mass_amu, const double ion_mass_amu,
		const Options::OptionsDevice* opts_d, unsigned long long* skew_d)
	{
		// Block and grid size
		const int blockSize {Slots::heavy_block_size};
		const int gridSize {Slots::num_blocks(slots_d, blockSize)};
		if (gridSize == 0) return;	// no live slots

		// Shape of this species' skew, with the collisional (fluid
		// closure) push, as on the CPU
		const SkewShape shape {skew_shape(
			elec ? skew_push_elec : skew_push_ion)};
		unsigned long long* species_skew_d {skew_d == nullptr ? nullptr
			: skew_d + (elec ? num_skew_counts : 0)};

		nanbu_coll_kernel<<<gridSize, blockSize>>>(slots_d, bkg_d, elec, dt, 
			imp_stats_d, rngs_d, elec_mass_amu, ion_mass_amu, opts_d, shape,
			species_skew_d);

#ifdef DEBUG
		// Check for errors
		cudaError_t err {cudaDeviceSynchronize()};
		if (err != cudaSuccess)
			printf("nanbu_coll_kernel error: %s\n", cudaGetErrorString(err));
#endif

	}  // collide_species_gpu


	/**
	* Updates the velocity of every particle on the GPU due to collisions
	* with one background species: prepare_collisions_gpu, then that
	* species' collision kernel. For callers that collide with one
	* species at a time; a time step uses collisions_gpu, which prepares
	* once for both.
	*
	* @param slots_d Particle slots on the device.
	* @param bkg_d Background plasma on the device.
	* @param elec If true, collide with electrons. Otherwise collide with
	*        ions.
	* @param dt Time step (s).
	* @param imp_stats_d Impurity statistics on the device.
	* @param rngs_d Random number generators on the device, one per slot.
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param opts_d Simulation options on the device.
	* @param skew_d Counters for the skewed sampler, ions then electrons
	*        (2 num_skew_counts values, OpenADAS::IonizRecombWarningsDevice
	*        ::skew), or nullptr to not count.
	*/
	void collision_gpu(Slots::SlotsDevice& slots_d, 
		const Background::BackgroundDevice& bkg_d, const bool elec, 
		const double dt, ImpurityStats::StatisticsDevice& imp_stats_d,
		pcg32* rngs_d, const double elec_mass_amu, const double ion_mass_amu,
		const Options::OptionsDevice* opts_d, unsigned long long* skew_d)
	{
		prepare_collisions_gpu(slots_d, bkg_d, dt, elec_mass_amu,
			ion_mass_amu, opts_d);
		collide_species_gpu(slots_d, bkg_d, elec, dt, imp_stats_d, rngs_d,
			elec_mass_amu, ion_mass_amu, opts_d, skew_d);
	}  // collision_gpu


	/**
	* Updates the velocity of every particle on the GPU due to collisions
	* with the background ions and then the electrons, interpolating the
	* plasma once for both (prepare_collisions_gpu). Each slot draws from
	* its own generator in that order, as two calls of collision_gpu
	* would, so the results are the same.
	*
	* @param slots_d Particle slots on the device.
	* @param bkg_d Background plasma on the device.
	* @param dt Time step (s).
	* @param imp_stats_d Impurity statistics on the device.
	* @param rngs_d Random number generators on the device, one per slot.
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param opts_d Simulation options on the device.
	* @param skew_d Counters for the skewed sampler, ions then electrons,
	*        or nullptr to not count.
	*/
	void collisions_gpu(Slots::SlotsDevice& slots_d,
		const Background::BackgroundDevice& bkg_d, const double dt,
		ImpurityStats::StatisticsDevice& imp_stats_d, pcg32* rngs_d,
		const double elec_mass_amu, const double ion_mass_amu,
		const Options::OptionsDevice* opts_d, unsigned long long* skew_d)
	{
		prepare_collisions_gpu(slots_d, bkg_d, dt, elec_mass_amu,
			ion_mass_amu, opts_d);
		for (const bool elec : {false, true})
		{
			collide_species_gpu(slots_d, bkg_d, elec, dt, imp_stats_d,
				rngs_d, elec_mass_amu, ion_mass_amu, opts_d, skew_d);
		}
	}  // collisions_gpu


	/**
	* Copies the thermal force's sampler counts from a GPU (from
	* nanbu_coll_kernel).
	*
	* Blocks until the GPU's kernels have finished.
	*
	* @param skew_d Counters on the device, ions then electrons (2
	*        num_skew_counts values), or nullptr for none.
	* @param device_id ID of the GPU they're on.
	* @return Counts for ions [0] and electrons [1], to add to the host's
	*         with add_skew_counts.
	*/
	std::array<SkewCounts, 2> skew_counts_from_device(
		const unsigned long long* skew_d, const int device_id)
	{
		std::array<SkewCounts, 2> counts {};
		if (skew_d == nullptr) return counts;
		unsigned long long n[2 * num_skew_counts] {};
		Errors::check_cuda(cudaSetDevice(device_id),
			"Collisions::skew_counts_from_device");
		Errors::check_cuda(cudaMemcpy(n, skew_d, sizeof(n),
			cudaMemcpyDeviceToHost), "Collisions::skew_counts_from_device");
		for (int s {}; s < 2; ++s)
		{
			const unsigned long long* c {n + s * num_skew_counts};
			counts[s].samples = static_cast<long long>(c[0]);
			counts[s].draws = static_cast<long long>(c[1]);
			counts[s].negative = static_cast<long long>(c[2]);
			counts[s].eps_capped = static_cast<long long>(c[3]);
		}
		return counts;
	}

}  // namespace Collisions
