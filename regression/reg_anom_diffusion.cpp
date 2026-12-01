/**
* @file reg_anom_diffusion.cpp
*
* @brief Regression cases: anomalous cross-field diffusion on the slab
*
* W+ starts at rest at one point of the slab background, with collisions,
* ionization and recombination, and the sheath field off. Nothing then moves it but the
* anomalous diffusion (imp_anom_diff_rad, imp_anom_diff_binorm): at rest
* it has no gyration and no drifts, and the slab's electric field is 0.
* The faces it can reach absorb it. check_anom_diffusion.py compares the
* counts in each cell and time frame (Nz) with the diffusion equation
* solved with absorbing walls:
*
*   Straight slab, B along +X: the radial direction is y and the binormal
*   z. Each is a 1D diffusion between absorbing walls at +-25 mm, solved
*   as a sine series, and the two are independent.
*   Bent slab: the radial direction is the major radius R (x), and the
*   diffusion equation is (1/R) d/dR (R D dn/dR) = dn/dt, which a walk
*   along R only matches with the geometric drift D / R outward. The
*   checker solves it on a fine grid, with the drift's size fitted to the
*   counts.
*
* Usage: reg_anom_diffusion <variant>, where <variant> is one of
*
*   rad      Straight slab, D_r = 1 m^2/s, D_b = 0: spreads in y only.
*   binorm   Straight slab, D_r = 0, D_b = 1 m^2/s: spreads in z only.
*   both     Straight slab, D_r = 1, D_b = 0.5 m^2/s.
*   wall     rad with the y min face a wall (slab_wall = "ymin"), and the
*            start 10 mm from it, so the wall path of the bounds check
*            absorbs most of them.
*   bent     Bent slab (major radius 5 cm), D_r = 1 m^2/s.
*   <variant>_gpu  Any of the above on the GPU.
*
* Each runs 3.75e-4 s (the slab's time range, so D t / L^2 reaches 0.6 for
* L = 25 mm) with a 1e-7 s time step: an rms step of 0.45 mm, which the
* checker allows for. FLAN_SEED, if set, fixes the seed. The output is
* reg_anom_diffusion_<variant>.nc in the working directory.
*/
#include <cstdlib>
#include <iostream>
#include <string>

#include "flan.h"
#include "mpi.h"

/**
* Inputs shared by every variant: W+ at rest at one point of the straight
* slab, no collisions or atomic physics, every face absorbing.
*
* @param variant Name of the variant, used in the case name.
* @return The inputs.
*/
Inputs base_inputs(const std::string& variant)
{
	Inputs inpts;

	inpts["case_name"] = "reg_anom_diffusion_" + variant;
	inpts["use_gpu"] = "off";

	// Plasma: only B matters, the particles are at rest
	inpts["bkg_source"] = "slab";
	inpts["slab_bmag"] = 1.0;
	inpts["slab_flow"] = 0.0;
	inpts["slab_efield_y"] = 0.0;
	inpts["slab_major_radius"] = 0.0;
	inpts["slab_tmax"] = 3.75e-4;

	inpts["min_xbound_type"] = "absorbing";
	inpts["max_xbound_type"] = "absorbing";
	inpts["min_ybound_type"] = "absorbing";
	inpts["max_ybound_type"] = "absorbing";
	inpts["min_zbound_type"] = "absorbing";
	inpts["max_zbound_type"] = "absorbing";
	inpts["tbound_type"] = "absorbing";

	// W+ at rest at a point inside a cell (the cells are 6.25 mm wide)
	inpts["imp_num"] = 50000;
	inpts["imp_atom_num"] = 74;
	inpts["imp_mass_amu"] = 183.84;
	inpts["imp_init_charge"] = 1;
	inpts["imp_tstart_opt"] = "single_value";
	inpts["imp_tstart_val"] = 0.0;
	inpts["imp_xstart_opt"] = "single_value";
	inpts["imp_xstart_val"] = 0.028;
	inpts["imp_ystart_opt"] = "single_value";
	inpts["imp_ystart_val"] = 0.003;
	inpts["imp_zstart_opt"] = "single_value";
	inpts["imp_zstart_val"] = -0.004;
	inpts["imp_temp_start_opt"] = "single_value";
	inpts["imp_temp_start_val"] = 0.0;

	inpts["imp_iz_recomb"] = "off";
	inpts["imp_collisions"] = "off";
	inpts["imp_thermal_force"] = "off";
	// No sheath field in front of the wall (the wall variant), which
	// would pull W+ onto it
	inpts["sheath_model"] = "off";
	inpts["imp_time_step_opt"] = "constant";
	inpts["imp_time_step"] = 1e-7;

	inpts["imp_anom_diff_rad"] = 0.0;
	inpts["imp_anom_diff_binorm"] = 0.0;

	inpts["save_track"] = "off";
	inpts["print_interval"] = 10;

	return inpts;
}

int main(int argc, char* argv[])
{
	MPI_Init(&argc, &argv);

	const std::string name {argc > 1 ? argv[1] : ""};
	Inputs inpts {base_inputs(name)};

	// FLAN_SEED fixes the seed (otherwise from the clock)
	if (const char* seed {std::getenv("FLAN_SEED")}; seed != nullptr)
		inpts["seed"] = std::atoi(seed);

	// <variant>_gpu: the same case on the GPU
	std::string variant {name};
	if (variant.ends_with("_gpu"))
	{
		variant.resize(variant.size() - 4);
		inpts["use_gpu"] = "cuda";
	}

	if (variant == "rad")
	{
		inpts["imp_anom_diff_rad"] = 1.0;
	}
	else if (variant == "binorm")
	{
		inpts["imp_anom_diff_binorm"] = 1.0;
	}
	else if (variant == "both")
	{
		inpts["imp_anom_diff_rad"] = 1.0;
		inpts["imp_anom_diff_binorm"] = 0.5;
	}
	else if (variant == "wall")
	{
		inpts["imp_anom_diff_rad"] = 1.0;
		inpts["slab_wall"] = "ymin";
		inpts["imp_ystart_val"] = -0.015;
	}
	else if (variant == "bent")
	{
		// x is R (2.5 to 7.5 cm), y is Z, z is the toroidal angle (0 to
		// pi/2): start at R = 5.3 cm, Z = 3 mm, phi = 0.8
		inpts["slab_major_radius"] = 0.05;
		inpts["imp_anom_diff_rad"] = 1.0;
		inpts["imp_xstart_val"] = 0.053;
		inpts["imp_ystart_val"] = 0.003;
		inpts["imp_zstart_val"] = 0.8;
	}
	else
	{
		std::cerr << "Usage: reg_anom_diffusion <variant>, with <variant> "
			"one of rad, binorm, both, wall, bent, or any of these followed "
			"by _gpu\n";
		MPI_Finalize();
		return 1;
	}

	flan(inpts);

	MPI_Finalize();
	return 0;
}
