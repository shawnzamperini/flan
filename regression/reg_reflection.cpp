/**
* @file reg_reflection.cpp
*
* @brief Regression cases: reflection of tungsten off the slab wall
*
* The prompt redeposition case of reg_self_sputter (tungsten sputtered off
* a wall at y min of the slab background by the D+ flow onto it), with
* sput_reflect = "on": each W atom or ion landing on the wall is reflected
* with the coefficient R_N, and with sput_self on also sputters Y atoms.
* A landing of weight w carries on with weight w (R_N + Y), as a
* reflected atom with probability R_N / (R_N + Y) (Sputtering::rebirth).
* The weight carried on as atoms reflected k times (V_k, with V_0 = S
* the D+ source) and the weight landing from them (M_k) are tallied, as
* the generations are for self-sputtering.
*
* With a constant R0 and no self-sputtering the chain is the same as
* reg_self_sputter's: V_{k+1} = R0 M_k, and the reflected rate is
*
*     T_r = sum_{k >= 1} V_k = S f_0 R0 / (1 - f_r R0),
*
* with f_0 and f_r the return fractions of the sputtered atoms and of the
* reflected ones. check_reflection.py checks these from the output, the
* split between reflected and sputtered atoms, and the reflected atoms'
* start against the table.
*
* Usage: reg_reflection <variant>, where <variant> is one of
*
*   r05      R0 = 0.5 (refl_r05_y03.h5) with self-sputtering off: every
*            reflected atom has half the impact energy, at cos 0.8 from the
*            normal. The weight halves with each reflection, so from the
*            fourth on it's below sput_self_min_weight (0.1 of the
*            source's) and Russian roulette is played.
*   r05_y03  The same table with self-sputtering on (Y0 = 0.3): 5/8 of
*            the particles that carry on are reflected.
*   w_te<Te> RustBCA's W on W table (data/sputtering/W_on_W.h5) with
*            self-sputtering, at Te = Ti = <Te> eV with full ionization
*            and the sheath field on ("brooks") at B 2 degrees to the wall,
*            as reg_self_sputter's w_te<Te>. Printed by the checker, not
*            checked.
*   w_te<Te>_noref  The same without reflection, for the checker to
*            print the change reflection makes.
*   <variant>_gpu  Any of the above on the GPU, checked (or printed) the
*            same way.
*
* The constant runs are reg_self_sputter's y05 and y125: B = 2 T, n_e =
* 3e18 m^-3, Te = Ti = 20 eV, B at 0.01 degrees to the wall, no electric
* field, sheath, collisions or thermal force, ionizing no further than W+.
*
* The table refl_r05_y03.h5 is made by make_reflection_tables.py in the
* working directory. The D on W and W on W tables are read from
* data/sputtering/ in Flan's directory (FLAN_DATA_DIR, set by
* CMakeLists.txt), and the OpenADAS rates from the directory in the
* environment variable OPENADAS_ROOT. FLAN_SEED, if set, fixes the seed.
* The output is reg_reflection_<variant>.nc in the working directory.
*/
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>

#include "flan.h"
#include "flan_types.h"
#include "mpi.h"

#ifndef FLAN_DATA_DIR
#define FLAN_DATA_DIR "../data"
#endif

/**
* Inputs shared by every variant: a straight slab with a sputtered wall at
* y min, B = 2 T along +X turned 0.01 degrees toward the wall, D plasma
* flowing along B into the wall at 20 eV, and 20000 sputtered W atoms
* followed without collisions, ionizing no further than W+, with
* reflection on and self-sputtering off.
*
* @param variant Name of the variant, used in the case name.
* @return The inputs.
*/
Inputs base_inputs(const std::string& variant)
{
	Inputs inpts;

	inpts["case_name"] = "reg_reflection_" + variant;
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

	// The wall, with B nearly parallel to it
	inpts["slab_wall"] = "ymin";
	inpts["slab_b_angle"] = 0.01;

	// Periodic along the wall, absorbing at the far side
	inpts["min_xbound_type"] = "periodic";
	inpts["max_xbound_type"] = "periodic";
	inpts["min_ybound_type"] = "absorbing";
	inpts["max_ybound_type"] = "absorbing";
	inpts["min_zbound_type"] = "periodic";
	inpts["max_zbound_type"] = "periodic";
	inpts["tbound_type"] = "periodic";

	// Sputtered tungsten
	inpts["imp_num"] = 20000;
	inpts["imp_atom_num"] = 74;
	inpts["imp_mass_amu"] = 183.84;
	inpts["imp_source_opt"] = "sputter";
	inpts["sput_table_file"] = std::string(FLAN_DATA_DIR)
		+ "/sputtering/D_on_W.h5";
	// The D+ impacts from the formula at sput_angle_val, not the sheath
	// model (the default), which some variants have off: this case
	// checks what the atoms do after they're sputtered
	inpts["sput_angle_val"] = 60.0;
	inpts["sput_impact_opt"] = "formula";

	// Reflection, and self-sputtering in some variants
	inpts["sput_self"] = "off";
	inpts["sput_self_min_weight"] = 0.1;
	inpts["sput_self_max_gen"] = 1000;
	inpts["sput_reflect"] = "on";
	inpts["sput_reflect_max"] = 1000;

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

	inpts["save_track"] = "off";
	inpts["print_interval"] = 10;

	return inpts;
}

/**
* Sets how long each atom is followed (from its own sputtering) and the
* background's length: 7 mean ionization times of W0 plus 2 gyrations of
* W+, using a rough S0 of 3.1e-13 m^3/s at 20 eV, as in reg_prompt_redep.
*
* @param inpts Inputs to change.
* @param ne Electron density (m^-3).
* @param B Field strength (T).
*/
void set_times(Inputs& inpts, const double ne, const double B)
{
	constexpr double S0 {3.1e-13};
	constexpr double m {183.84 * 1.661e-27};
	constexpr double e {1.602e-19};
	const double t_iz {1.0 / (ne * S0)};
	const double t_gyro {2.0 * 3.141592653589793 * m / (e * B)};
	const double t_max {7.0 * t_iz + 2.0 * t_gyro};
	inpts["slab_ne"] = ne;
	inpts["slab_bmag"] = B;
	inpts["imp_max_time"] = t_max;
	inpts["slab_tmax"] = t_max;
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

	// Constant R0 and Y0, from make_reflection_tables.py
	if (variant == "r05" || variant == "r05_y03")
	{
		const std::string table {"refl_r05_y03.h5"};
		if (!std::filesystem::exists(table))
		{
			std::cerr << table << " isn't in the working directory. Make it "
				"with make_reflection_tables.py first.\n";
			MPI_Finalize();
			return 1;
		}
		set_times(inpts, 3e18, 2.0);
		inpts["sput_self_table_file"] = table;
		if (variant == "r05_y03") inpts["sput_self"] = "on";
	}

	// RustBCA's W on W with self-sputtering, at Te = Ti = <Te> eV with full
	// ionization and the sheath field on, B at 2 degrees to the wall, with
	// reflection or (_noref) without
	else if (variant.starts_with("w_te"))
	{
		std::string te_str {variant.substr(4)};
		if (te_str.ends_with("_noref"))
		{
			te_str.resize(te_str.size() - 6);
			inpts["sput_reflect"] = "off";
		}
		const double te {std::stod(te_str)};
		set_times(inpts, 3e18, 2.0);
		inpts["sput_self"] = "on";
		inpts["slab_te"] = te;
		inpts["slab_ti"] = te;
		inpts["slab_flow"] = std::sqrt(2.0 * te * 1.602e-19
			/ (2.014 * 1.661e-27));
		inpts["slab_b_angle"] = 2.0;
		inpts["imp_iz_max_charge"] = -1;
		inpts["sheath_model"] = "brooks";
		inpts["sput_self_table_file"] = std::string(FLAN_DATA_DIR)
			+ "/sputtering/W_on_W.h5";
	}
	else
	{
		std::cerr << "Usage: reg_reflection <variant>, with <variant> one "
			"of r05, r05_y03, w_te<Te>, w_te<Te>_noref, or any of these "
			"followed by _gpu\n";
		MPI_Finalize();
		return 1;
	}

	flan(inpts);

	MPI_Finalize();
	return 0;
}
