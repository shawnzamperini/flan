/**
* @file reg_wall_regions.cpp
*
* @brief Regression cases: sputtering only the parts of the slab wall made
*        of tungsten (sput_wall_regions)
*
* Tungsten atoms are sputtered off a wall at y min of the slab background
* by the D+ flow onto it, as in reg_self_sputter, but only parts of the
* wall are tungsten. The case writes the wall regions file
* reg_wall_regions.txt in the working directory. In the slab's (X, Y),
* the wall is the line Y = -0.025 m from X = 0 to 0.05 m, in 8 cells of
* 6.25 mm, and Z runs from -0.025 to 0.025 m:
*
*   arch    An arch, coverage 1: the box 0.004 < X < 0.030, -0.030 < Y
*           < -0.015 with the notch 0.013 < X < 0.021, Y < -0.020 cut out
*           of its bottom. It's concave, and the wall goes in and out of
*           it: 0.004 < X < 0.013 and 0.021 < X < 0.030 are in it.
*   patch   The box 0.026 < X < 0.040, -0.030 < Y < -0.020, coverage 0.4.
*           It's after the arch, so it wins where they overlap.
*   band    The box 0.043 < X < 0.060, -0.030 < Y < -0.020, coverage 1,
*           only for -0.010 < Z < 0.010.
*
* Everywhere else the coverage is 0 (the default outside). Every edge
* the wall crosses is inside a cell, not on a cell edge, so those
* elements are partly covered. Each element's sputtered rate is its rate
* for a tungsten wall times its coverage, and with self-sputtering, each
* landing sputters the yield times the coverage of the element it lands
* on. check_wall_regions.py checks these from the output, exactly, after
* working out the coverage from the regions on its own.
*
* Usage: reg_wall_regions <variant>, where <variant> is one of
*
*   cov        The sputtered source alone (sput_self off).
*   cov_self   With self-sputtering, at the constant yield 0.5 of
*              self_y05.h5 (make_self_tables.py, in the working
*              directory).
*   <variant>_gpu  Either of these on the GPU.
*
* The plasma is reg_self_sputter's: B = 2 T, n_e = 3e18 m^-3, Te = Ti = 20
* eV, B at 0.01 degrees to the wall, no electric field, sheath, collisions
* or thermal force, ionizing no further than W+. The D on W table is read
* from data/sputtering/ in Flan's directory (FLAN_DATA_DIR, set by
* CMakeLists.txt), and the OpenADAS rates from the directory in the
* environment variable OPENADAS_ROOT. The output is
* reg_wall_regions_<variant>.nc in the working directory.
*/
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

#include "flan.h"
#include "flan_types.h"
#include "mpi.h"

#ifndef FLAN_DATA_DIR
#define FLAN_DATA_DIR "../data"
#endif

/// The wall regions file the case writes
constexpr const char* regions_file {"reg_wall_regions.txt"};

/**
* Writes the wall regions (see the top of this file) to regions_file.
* Only rank 0 writes it; the others wait for it.
*/
void write_regions()
{
	int rank {};
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	if (rank == 0)
	{
		std::ofstream out {regions_file};
		out << "# Wall regions for reg_wall_regions, in the slab's X, Y (m)\n"
			"outside 0\n"
			"\n"
			"region arch\n"
			"coverage 1\n"
			"0.004 -0.030\n"
			"0.013 -0.030\n"
			"0.013 -0.020\n"
			"0.021 -0.020\n"
			"0.021 -0.030\n"
			"0.030 -0.030\n"
			"0.030 -0.015\n"
			"0.004 -0.015\n"
			"end\n"
			"\n"
			"region patch\n"
			"coverage 0.4\n"
			"0.026 -0.030\n"
			"0.040 -0.030\n"
			"0.040 -0.020\n"
			"0.026 -0.020\n"
			"end\n"
			"\n"
			"region band\n"
			"coverage 1\n"
			"phi -0.010 0.010    # Z (m) on the slab\n"
			"0.043 -0.030\n"
			"0.060 -0.030\n"
			"0.060 -0.020\n"
			"0.043 -0.020\n"
			"end\n";
	}
	MPI_Barrier(MPI_COMM_WORLD);
}

/**
* Inputs shared by every variant: reg_self_sputter's slab, wall and
* plasma, 10000 sputtered W atoms followed without collisions, ionizing
* no further than W+, with the wall regions.
*
* @param variant Name of the variant, used in the case name.
* @return The inputs.
*/
Inputs base_inputs(const std::string& variant)
{
	Inputs inpts;

	inpts["case_name"] = "reg_wall_regions_" + variant;
	inpts["use_gpu"] = "off";

	// Plasma
	inpts["bkg_source"] = "slab";
	inpts["gkyl_ion_mass_amu"] = 2.014;
	inpts["gkyl_elec_mass_amu"] = 0.000548;
	inpts["slab_ne"] = 3e18;
	inpts["slab_te"] = 20.0;
	inpts["slab_ti"] = 20.0;
	inpts["slab_flow"] = 2e4;
	inpts["slab_heat_flux_i"] = 0.0;
	inpts["slab_heat_flux_e"] = 0.0;
	inpts["slab_bmag"] = 2.0;
	inpts["slab_efield_y"] = 0.0;
	inpts["slab_efield_y_rate"] = 0.0;
	inpts["slab_bgrad_y"] = 0.0;
	inpts["slab_major_radius"] = 0.0;

	// The wall, with B nearly parallel to it, and the parts of it that
	// are tungsten
	inpts["slab_wall"] = "ymin";
	inpts["slab_b_angle"] = 0.01;
	inpts["sput_wall_regions"] = std::string(regions_file);

	// Periodic along the wall, absorbing at the far side
	inpts["min_xbound_type"] = "periodic";
	inpts["max_xbound_type"] = "periodic";
	inpts["min_ybound_type"] = "absorbing";
	inpts["max_ybound_type"] = "absorbing";
	inpts["min_zbound_type"] = "periodic";
	inpts["max_zbound_type"] = "periodic";
	inpts["tbound_type"] = "periodic";

	// Sputtered tungsten, the D+ impacts from the formula
	inpts["imp_num"] = 10000;
	inpts["imp_atom_num"] = 74;
	inpts["imp_mass_amu"] = 183.84;
	inpts["imp_source_opt"] = "sputter";
	inpts["sput_table_file"] = std::string(FLAN_DATA_DIR)
		+ "/sputtering/D_on_W.h5";
	inpts["sput_angle_val"] = 60.0;
	inpts["sput_impact_opt"] = "formula";
	inpts["sput_self"] = "off";

	// Atomic physics, ionizing no further than W+
	inpts["imp_iz_recomb"] = "on";
	inpts["imp_iz_max_charge"] = 1;
	const char* adas {std::getenv("OPENADAS_ROOT")};
	inpts["openadas_root"] = std::string(adas != nullptr ? adas : "undefined");
	inpts["openadas_year"] = 50;

	inpts["imp_time_step_opt"] = "constant";
	inpts["imp_time_step"] = 5e-9;
	inpts["imp_collisions"] = "off";
	inpts["imp_thermal_force"] = "off";
	inpts["sheath_model"] = "off";

	// How long each atom is followed and the background's length: 7 mean
	// ionization times of W0 plus 2 gyrations of W+, as in
	// reg_self_sputter
	constexpr double S0 {3.1e-13};
	constexpr double m {183.84 * 1.661e-27};
	constexpr double e {1.602e-19};
	const double t_max {7.0 / (3e18 * S0) + 2.0 * 2.0 * 3.141592653589793
		* m / (e * 2.0)};
	inpts["imp_max_time"] = t_max;
	inpts["slab_tmax"] = t_max;

	inpts["save_track"] = "off";
	inpts["print_interval"] = 10;

	return inpts;
}

int main(int argc, char* argv[])
{
	MPI_Init(&argc, &argv);

	if (std::getenv("OPENADAS_ROOT") == nullptr)
	{
		std::cerr << "Set OPENADAS_ROOT to the directory holding the "
			"OpenADAS files (scd50/, acd50/).\n";
		MPI_Finalize();
		return 1;
	}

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

	if (variant == "cov_self")
	{
		const std::string table {"self_y05.h5"};
		if (!std::filesystem::exists(table))
		{
			std::cerr << table << " isn't in the working directory. Make it "
				"with make_self_tables.py first.\n";
			MPI_Finalize();
			return 1;
		}
		inpts["sput_self"] = "on";
		inpts["sput_self_table_file"] = table;
		inpts["sput_self_min_weight"] = 0.1;
		inpts["sput_self_max_gen"] = 1000;
	}
	else if (variant != "cov")
	{
		std::cerr << "Usage: reg_wall_regions <variant>, with <variant> one "
			"of cov, cov_self, or either followed by _gpu\n";
		MPI_Finalize();
		return 1;
	}

	write_regions();
	flan(inpts);

	MPI_Finalize();
	return 0;
}
