/**
* @file reg_proj_sputter.cpp
*
* @brief Regression cases: the sputtered source with impurity ions
*        sputtering the wall besides the background D+ (sput_proj_*)
*
* D+ flows onto a wall at y min of the slab background with 2% C and 1% O
* (densities over ne) flowing in with it. Each projectile's ions hit the
* wall with the formula's energy for their charge, q (drop + Te / 2), plus
* a thermal energy from Gamma(2, Ti), at sput_angle_val, and sputter W
* with their own RustBCA table (data/sputtering/*_on_W.h5). The W atoms
* are followed for 20 steps only, without atomic physics or collisions,
* so they fly straight off the wall the way they were started.
*
* After the run, the same source is made again from the same options and
* N_BIRTHS sputtered atoms are started from it as the main loop starts
* them (Sputtering::Source::sample_birth), and written to
* reg_proj_sputter_<variant>_births.txt: which projectile and charge
* sputtered each, the ion's impact energy and angle, and the atom's
* energy.
*
* check_proj_sputter.py checks, from the output and the births:
*
*  - Each projectile's rate is the ion flux times its density over ne
*    times the sum over its charge states of f_q Y_eff(q), with the
*    yields averaged over Gamma(2, Ti) by the checker's own integration of
*    the tables, and the rates add up to the source.
*  - With coronal charge states, the fractions against the checker's own
*    coronal equilibrium from the ADF11 files.
*  - The births: their share by projectile and, within a projectile, by
*    charge; the ion's thermal energy (E - E_sheath(q)) / Ti, which goes
*    as Y(E) x e^-x; and the atom's energy, Thompson's distribution cut
*    off at that projectile's Lambda times the ion's energy.
*  - The atoms the run followed (on the CPU, or the GPU with _gpu): their
*    mean speed off the wall, which with a cosine distribution is 2/3 of
*    their mean speed, against the births'. It depends on which
*    projectile sputtered them through its Lambda.
*
* Usage: reg_proj_sputter <variant>. A variant is the charge states and
* then optionally the temperature, separated by "_":
*
*   fixed    C4+ and O6+
*   coronal  C and O in coronal equilibrium at the wall's ne and Te, from
*            OpenADAS (year 89, in the directory OPENADAS_ROOT)
*   te<Te>   Te = Ti in eV (default 20)
*   gpu      the run on the GPU (the births written are still the CPU's
*            sample_birth, the distribution the GPU's atoms are checked
*            against)
*
* e.g. fixed, fixed_te10, coronal_te50, fixed_gpu. The output is
* reg_proj_sputter_<variant>.nc and reg_proj_sputter_<variant>_births.txt
* in the working directory.
*/
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "flan.h"
#include "flan_types.h"
#include "load_options.h"
#include "mpi.h"
#include "options.h"
#include "pcg32.h"
#include "read_bkg.h"
#include "sheath.h"
#include "sputtering.h"

#ifndef FLAN_DATA_DIR
#define FLAN_DATA_DIR "../data"
#endif

/// Sputtered atoms started from the source for the checks of the births
constexpr int N_BIRTHS {400000};

/**
* Inputs shared by every variant: a straight slab with a sputtered wall at
* y min, D plasma flowing along B into it at the sound speed, and 20000 W
* atoms followed for 20 steps without atomic physics or collisions.
*
* @param variant Name of the variant, used in the case name.
* @param te Te = Ti (eV).
* @return The inputs.
*/
Inputs base_inputs(const std::string& variant, const double te)
{
	Inputs inpts;
	const std::string data {FLAN_DATA_DIR};

	inpts["case_name"] = "reg_proj_sputter_" + variant;
	inpts["use_gpu"] = "off";
	inpts["seed"] = 11;

	// Plasma
	inpts["bkg_source"] = "slab";
	inpts["gkyl_ion_mass_amu"] = 2.014;
	inpts["gkyl_elec_mass_amu"] = 0.000548;
	inpts["slab_ne"] = 1e19;
	inpts["slab_te"] = te;
	inpts["slab_ti"] = te;
	inpts["slab_heat_flux_i"] = 0.0;
	inpts["slab_heat_flux_e"] = 0.0;
	inpts["slab_bmag"] = 2.0;
	inpts["slab_efield_y"] = 0.0;
	inpts["slab_efield_y_rate"] = 0.0;
	inpts["slab_bgrad_y"] = 0.0;
	inpts["slab_major_radius"] = 0.0;
	inpts["slab_wall"] = "ymin";
	inpts["slab_b_angle"] = 5.0;	// To the wall
	inpts["slab_flow"] = std::sqrt(2.0 * te * 1.602176634e-19
		/ (2.014 * 1.66053906660e-27));

	inpts["min_xbound_type"] = "periodic";
	inpts["max_xbound_type"] = "periodic";
	inpts["min_ybound_type"] = "absorbing";
	inpts["max_ybound_type"] = "absorbing";
	inpts["min_zbound_type"] = "periodic";
	inpts["max_zbound_type"] = "periodic";
	inpts["tbound_type"] = "periodic";

	// Sputtered tungsten, enough for their mean speed off the wall to 1%.
	// The formula's impacts, at sput_angle_val.
	inpts["imp_num"] = 20000;
	inpts["imp_atom_num"] = 74;
	inpts["imp_mass_amu"] = 183.84;
	inpts["imp_source_opt"] = "sputter";
	inpts["sput_table_file"] = data + "/sputtering/D_on_W.h5";
	inpts["sput_angle_val"] = 60.0;
	inpts["sput_impact_opt"] = "formula";
	inpts["sheath_model"] = "off";

	// The impurity ions: 2% C and 1% O
	inpts["sput_proj_atom_nums"] = "6, 8";
	inpts["sput_proj_concs"] = "0.02, 0.01";
	inpts["sput_proj_tables"] = data + "/sputtering/C_on_W.h5, " + data
		+ "/sputtering/O_on_W.h5";

	inpts["imp_iz_recomb"] = "off";
	inpts["imp_time_step_opt"] = "constant";
	inpts["imp_time_step"] = 5e-9;
	inpts["imp_max_time"] = 1e-7;
	inpts["slab_tmax"] = 1e-7;
	inpts["imp_collisions"] = "off";
	inpts["imp_thermal_force"] = "off";

	inpts["save_track"] = "off";
	inpts["print_interval"] = 10;

	return inpts;
}

/**
* Makes the run's sputtered source again from its inputs, as flan does,
* and starts N_BIRTHS atoms from it, writing one line per atom: the
* projectile (0 for D+, 1 for C, 2 for O), its charge, the ion's impact
* energy (eV) and angle (degrees), and the atom's energy (eV).
*
* @param inpts The run's inputs.
* @param path File to write.
*/
void write_births(const Inputs& inpts, const std::string& path)
{
	const Options::Options opts {Options::load_options(inpts)};
	const auto bkg {Background::read_bkg(opts)};
	const Sputtering::Surface surface(bkg, opts.sput_max_wall_dist());
	const Sputtering::YieldTable table(opts.sput_table_file());
	const Sputtering::Source source(surface, bkg, table, opts,
		Sheath::Model::off, Sputtering::load_projectiles(opts));

	pcg32 rng(12345, 7);
	std::ofstream f(path);
	f << "# projectile charge e_impact_eV a_impact_deg e_atom_eV\n";
	char line[128];
	for (int k {}; k < N_BIRTHS; ++k)
	{
		const Sputtering::Birth b {source.sample_birth(rng)};
		std::snprintf(line, sizeof line, "%d %d %.10g %.10g %.10g\n",
			b.projectile, b.charge, b.e_impact, b.a_impact, b.e_atom);
		f << line;
	}
	std::cout << "Wrote " << N_BIRTHS << " births to " << path << "\n";
}

int main(int argc, char* argv[])
{
	MPI_Init(&argc, &argv);

	const std::string variant {argc > 1 ? argv[1] : ""};
	std::string charges {};
	double te {20.0};
	bool gpu {};
	bool ok {true};
	{
		std::istringstream ss {variant};
		std::string part {};
		std::getline(ss, charges, '_');
		while (std::getline(ss, part, '_'))
		{
			if (part.starts_with("te")) te = std::stod(part.substr(2));
			else if (part == "gpu") gpu = true;
			else ok = false;
		}
	}
	if (!ok || (charges != "fixed" && charges != "coronal"))
	{
		std::cerr << "Usage: reg_proj_sputter <variant>, with <variant> "
			"fixed or coronal, optionally followed by _te<Te> and _gpu\n";
		MPI_Finalize();
		return 1;
	}

	Inputs inpts {base_inputs(variant, te)};
	if (gpu) inpts["use_gpu"] = "cuda";
	if (charges == "fixed")
	{
		inpts["sput_proj_charges"] = "4, 6";
	}
	else
	{
		const char* adas {std::getenv("OPENADAS_ROOT")};
		if (adas == nullptr)
		{
			std::cerr << "Set OPENADAS_ROOT to the directory holding the "
				"OpenADAS files (scd89/, acd89/).\n";
			MPI_Finalize();
			return 1;
		}
		inpts["openadas_root"] = std::string {adas};
		inpts["sput_proj_charges"] = "coronal, coronal";
		inpts["sput_proj_openadas_years"] = "89, 89";
	}

	flan(inpts);

	int rank {};
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	if (rank == 0)
	{
		write_births(inpts, "reg_proj_sputter_" + variant
			+ "_births.txt");
	}

	MPI_Finalize();
	return 0;
}
