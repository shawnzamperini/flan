/**
* @file  flan.cpp
*
* @brief Entry point and top level control of Flan library.
*
* An input file builds an Inputs map and calls flan with it, between
* MPI_Init and MPI_Finalize (see regression/blank_input_file.cpp).
*/
#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <optional>
#include <string>
#include <vector>

#include "background.h"
#include "boundary.h"
#include "collisions.h"
#include "config.h"
#include "git_commit.h"
#include "errors.h"
#include "flan.h"
#include "flan_types.h"
#include "impurity_stats.h"
#include "impurity_transport.h"
#include "load_options.h"
#include "mpi.h"
#include "options.h"
#include "output.h"
#include "read_bkg.h"
#include "read_gkyl.h"
#include "save_results.h"
#include "sheath.h"
#include "sputtering.h"
#include "wall_regions.h"
#include "timer.h"
#include "vectors.h"

#ifdef USE_CUDA
#include <cuda_runtime.h>
#endif

namespace
{
	/**
	* Prints the banner: the version, the MPI ranks and OpenMP threads,
	* and the date and time the run started. Printed at every verbosity,
	* since it says what made the output.
	*
	* @param nprocs Number of MPI ranks.
	*/
	void print_banner(int nprocs)
	{
		if (!Output::shown(Output::Level::quiet)) return;

		int omp_threads {};
		#pragma omp parallel
		{
			#pragma omp master
			omp_threads = omp_get_num_threads();
		}

		char date[32] {};
		const std::time_t now {std::time(nullptr)};
		std::strftime(date, sizeof(date), "%Y-%m-%d %H:%M:%S",
			std::localtime(&now));

		// Two columns: what ran on the left, the tagline and date on the
		// right, padded to the full width
		const auto row = [](const std::string& left,
			const std::string& right)
		{
			const int gap {std::max(2, Output::width - 2
				- static_cast<int>(left.size() + right.size()))};
			return "  " + left + std::string(static_cast<std::size_t>(gap),
				' ') + right + "\n";
		};
		const std::string rule(static_cast<std::size_t>(Output::width),
			'=');
		Output::raw(Output::Level::quiet, rule + "\n"
			+ row("Flan " + std::string(Version::version),
				"the code, not the dog")
			+ row(Output::count(nprocs) + " MPI rank" + (nprocs == 1 ? ""
				: "s") + ", " + Output::count(omp_threads) + " OpenMP thread"
				+ (omp_threads == 1 ? "" : "s") + " per rank", date)
			+ rule);
	}

	/**
	* Describes the background the options ask for, for the Input
	* section: where it comes from and which frames.
	*
	* @param opts Simulation options.
	* @return e.g., "SOLEDGE3X, plasma files 49 to 50".
	*/
	std::string describe_background(const Options::Options& opts)
	{
		const std::string& src {opts.bkg_source()};
		if (src == "slab")
		{
			using Output::exact;
			using Output::together;
			return "slab, " + together("ne = " + exact(opts.slab_ne(),
				"m^-3")) + ", " + together("Te = " + exact(opts.slab_te(),
				"eV")) + ", " + together("Ti = " + exact(opts.slab_ti(),
				"eV")) + ", " + together("B = " + exact(opts.slab_bmag(),
				"T"));
		}
		if (src == "gkeyll")
		{
			return "Gkeyll, " + opts.gkyl_casename() + " frames "
				+ std::to_string(opts.gkyl_frame_start()) + " to "
				+ std::to_string(opts.gkyl_frame_end());
		}
		if (src == "soledge3x")
		{
			return "SOLEDGE3X, plasma files "
				+ std::to_string(opts.s3x_frame_start()) + " to "
				+ std::to_string(opts.s3x_frame_end());
		}
		if (src == "hermes")
		{
			std::string d {opts.hermes_format() == "bout"
				? "BOUT++ Hermes-3, outputs " : "JAX-Hermes3, snapshots "};
			d += std::to_string(opts.hermes_snap_start()) + " to "
				+ std::to_string(opts.hermes_snap_end());
			if (opts.hermes_snap_stride() > 1)
				d += " every " + std::to_string(opts.hermes_snap_stride());
			return d;
		}
		return src;
	}

	/**
	* Prints the Input section: the options that decide what the run
	* does, as Flan understood them, so a mistake shows before the run is
	* spent. Options left at values that turn something off are only
	* listed where the "off" matters (e.g., collisions).
	*
	* @param opts Simulation options, after crosscheck_options.
	* @param nprocs Number of MPI ranks, which share the particles.
	*/
	void print_input(const Options::Options& opts, int nprocs)
	{
		using Output::exact;
		using Output::field;
		using Output::together;
		using Level = Output::Level;
		if (!Output::shown(Level::normal)) return;

		field("Case", opts.case_name());
		field("Background", describe_background(opts));
		const std::string& src {opts.bkg_source()};
		if (src == "gkeyll")
			field("Directory", together(opts.gkyl_dir()), Level::verbose);
		if (src == "soledge3x")
			field("Directory", together(opts.s3x_dir()), Level::verbose);
		if (src == "hermes")
		{
			field("Grid", together(opts.hermes_grid_file()),
				Level::verbose);
			field("Directory", together(opts.hermes_snap_dir()),
				Level::verbose);
		}

		// The impurity and where it starts
		const bool sputter {opts.imp_source_opt() == "sputter"};
		const std::string sym {Output::element(opts.imp_atom_num())};
		std::string imp {sym + ", Z = " + std::to_string(
			opts.imp_atom_num()) + ", " + exact(opts.imp_mass_amu(), "u")};
		if (!sputter)
		{
			imp += opts.imp_init_charge() == 0 ? ", starting neutral"
				: ", starting as " + sym + std::to_string(
				opts.imp_init_charge()) + "+";
		}
		field("Impurity", imp);
		std::string parts {Output::count(opts.imp_num())};
		if (nprocs > 1)
		{
			parts += ", " + Output::count(opts.imp_num() / nprocs)
				+ " per rank";
		}
		field("Particles", parts);
		if (sputter) field("Source", "sputtered off the wall");
		else
		{
			// imp_source_scale_fact is a number of atoms for a pulse and
			// a rate otherwise; at its default of 1 the results are per
			// atom (or atom/s) of source
			const bool pulse {opts.imp_tstart_opt() == "single_value"};
			const double scale {opts.imp_source_scale_fact()};
			std::string source {"imp_*start options, "};
			if (scale == 1.0)
				source += pulse ? "results per atom" : "results per atom/s";
			else if (pulse) source += "a pulse of " + exact(scale, "atoms");
			else source += exact(scale, "atoms/s");
			field("Source", source);
		}

		// Time step
		std::string step {opts.imp_time_step_opt() == "variable"
			? "variable, " + exact(opts.imp_time_step(), "s") + " down to "
			+ exact(opts.imp_time_step_min(), "s")
			: exact(opts.imp_time_step(), "s")};
		if (opts.imp_max_time() < 1e9)
		{
			step += ", at most " + exact(opts.imp_max_time(), "s")
				+ " per particle";
		}
		field("Time step", step);

		// Physics
		if (opts.imp_collisions() == "nanbu")
		{
			std::string coll {"Nanbu, "};
			coll += opts.imp_thermal_force() == "on"
				? "with the thermal force" : "no thermal force";
			if (opts.imp_coll_subcycle_cap() > 1)
			{
				coll += ", sub-steps to " + together("s <= "
					+ exact(opts.imp_coll_subcycle_target())) + " (at most "
					+ std::to_string(opts.imp_coll_subcycle_cap()) + ")";
			}
			field("Collisions", coll);
		}
		else field("Collisions", "off");

		if (opts.imp_iz_recomb() == "on")
		{
			std::string iz {"on, OpenADAS year " + std::to_string(
				opts.openadas_year())};
			if (opts.imp_iz_max_charge() >= 0)
			{
				iz += ", up to " + sym + std::to_string(
					opts.imp_iz_max_charge()) + "+";
			}
			field("Ionization", iz);
		}
		else field("Ionization", "off (fixed charge)");

		if (opts.imp_anom_diff_rad() > 0.0 || opts.imp_anom_diff_binorm() > 0.0)
		{
			std::string diff {};
			if (opts.imp_anom_diff_rad() > 0.0)
				diff = "radial " + exact(opts.imp_anom_diff_rad(), "m^2/s");
			if (opts.imp_anom_diff_binorm() > 0.0)
			{
				diff += std::string(diff.empty() ? "" : ", ") + "binormal "
					+ exact(opts.imp_anom_diff_binorm(), "m^2/s");
			}
			field("Diffusion", diff);
		}

		// The wall: only backgrounds with walls use these
		const bool walls {src == "soledge3x" || src == "hermes"
			|| (src == "slab" && opts.slab_wall() != "none")};
		if (walls)
		{
			field("Sheath", opts.sheath_model());
			std::string wall {};
			if (opts.sput_self() == "on") wall = "self-sputtering";
			if (opts.sput_reflect() == "on")
				wall += std::string(wall.empty() ? "" : ", ") + "reflection";
			if (!wall.empty()) field("At the wall", wall);
		}

		// Where it runs
		std::string device {"CPU"};
		if (opts.use_gpu() == "cuda")
		{
			int ngpus {};
#ifdef USE_CUDA
			if (cudaGetDeviceCount(&ngpus) != cudaSuccess) ngpus = 0;
#endif
			device = "GPU, " + Output::count(ngpus) + " per rank";
		}
		field("Device", device);
		field("Seed", opts.seed() < 0 ? "from the clock"
			: std::to_string(opts.seed()));
		field("Verbosity", opts.verbosity(), Level::verbose);
	}
}

/**
* Runs a Flan simulation with the given input options.
*
* The steps are:
*
* 1. Print the banner, load the options from inpts, filling in defaults
*    for any not given (Options::load_input), check them against each
*    other (Options::crosscheck_options) and print them (the Input
*    section of the output).
* 2. Read the background plasma on rank 0 (Background::read_bkg) and
*    broadcast it to every rank.
* 3. With imp_source_opt = "sputter", find the wall surfaces and the
*    rate the background sputters atoms off them (Sputtering::Source),
*    on every rank. The particles then start from it, each standing for
*    its total rate / imp_num atoms/s, and where they land back on the
*    wall is tallied (Sputtering::Deposition).
* 4. Follow the impurities on every rank
*    (ImpurityTransport::follow_impurities).
* 5. Combine the statistics from every rank onto rank 0
*    (Impurity::reduce_stats), and calculate the density, velocities,
*    charge and Nanbu s from them.
* 6. Save the results on rank 0 (SaveResults::save_results) and print the
*    timing summary.
*
* MPI must already be initialized when flan is called, and the caller
* finalizes it afterwards. Every rank must call flan.
*
* @param inpts Input options from the input file. Options not in inpts keep
*        their default values.
*/
void flan(const Inputs& inpts)
{
	// MPI rank and number of processes
	int rank {};
	int nprocs {};
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
	Output::set_rank(rank);

	// Create Timer object and begin total simulation timer
	Timer::Timer timer {};
	timer.start(Timer::Section::Total);

	// For printing output, flush buffer after every output operation
	std::cout << std::unitbuf;

	print_banner(nprocs);

	// Load the options and set the verbosity from them. The checks of the
	// options against each other may change some, so they run before the
	// options are printed, but their warnings are held back to come after
	// them.
	Options::Options opts {};
	Options::load_input(opts, inpts);
	Output::set_level(static_cast<Output::Level>(opts.verbosity_int()));
	Output::section("Input");
	Output::hold();
	Options::crosscheck_options(opts);
	const std::string checks {Output::take_held()};
	print_input(opts, nprocs);
	if (!checks.empty()) Output::raw(Output::Level::quiet, checks);

	// Without the thermal force, Nanbu collides impurities with
	// Maxwellians, which have no heat flux and so give no thermal force.
	// (With it on but no heat fluxes, check_thermal_force says so.)
	if (opts.imp_collisions_int() == 1 && opts.imp_thermal_force_int() != 1)
	{
		Output::warn("imp_thermal_force is \"off\", so the Nanbu "
			"collisions use Maxwellian backgrounds and leave out the "
			"thermal force. Set it to \"on\" to include the thermal "
			"force.");
	}

	// Load plasma background on rank 0. The other ranks get it from the
	// broadcast below.
	Output::section("Background");
	timer.start(Timer::Section::Read);
	Background::Background bkg {};
	if (rank == 0) bkg = Background::read_bkg(opts);
	timer.stop(Timer::Section::Read);

	// Interpolate additional frames between each Gkeyll frame to artificially
	// increase the time resolution of the simulation.
	// To-do: Implement this later once I have an easier way to test it.

	// Broadcast the background to all the processes.
	bkg.broadcast(MPI_COMM_WORLD);

	// The thermal force needs the heat fluxes and the CPU
	Collisions::check_thermal_force(bkg, opts);

	// The wall: one set of surface elements for the sputtered source and
	// the sheath field, and the sheath field on them. The sheath is on by
	// default, so a background without walls just goes without. Every
	// rank builds its own from the broadcast background. On the GPU each
	// device gets a copy of the sheath (Sheath::to_device).
	const bool sputter {opts.imp_source_opt_int() == 1};
	if (sputter && opts.sput_table_file() == "undefined")
	{
		Errors::fatal_error("imp_source_opt = \"sputter\" needs a "
			"sputtering yield table, set with sput_table_file.");
	}
	if (!sputter && !opts.sput_projectiles().empty())
	{
		Errors::fatal_error("sput_proj_atom_nums lists impurity ions that "
			"sputter the wall, but there's no sputtered source "
			"(imp_source_opt = \"sputter\").");
	}
	const bool wall_regions {opts.sput_wall_regions() != "none"};
	if (!sputter && wall_regions)
	{
		Errors::fatal_error("sput_wall_regions lists the parts of the wall "
			"made of the impurity, but there's no sputtered source "
			"(imp_source_opt = \"sputter\").");
	}
	const auto sheath_model {static_cast<Sheath::Model>(
		opts.sheath_model_int())};
	const bool sheath_on {opts.sheath_model_int() > 0 && (sputter
		|| Sputtering::has_surfaces(bkg))};
	std::optional<Sputtering::Surface> surface {};
	std::optional<Sheath::Sheath> sheath {};
	if (sputter || sheath_on)
	{
		Output::section("Wall");
		surface.emplace(bkg, opts.sput_max_wall_dist());

		// Only parts of the wall made of the impurity: each element's
		// coverage, which the source and self-sputtering scale by
		if (wall_regions)
		{
			surface->set_regions(WallRegions::Regions(
				opts.sput_wall_regions()));
		}
		surface->print_summary();
	}
	if (sheath_on)
	{
		sheath.emplace(*surface, bkg, sheath_model, opts.sheath_fd(),
			opts.sheath_drop());
		sheath->print_summary();
	}

	// The sputtered source. Every rank calculates its own, since every
	// rank starts particles from it. Each particle then stands for
	// source_rate / imp_num atoms/s (its weight), in place of
	// imp_source_scale_fact / imp_num.
	std::optional<Sputtering::Source> source {};
	std::optional<Sputtering::Deposition> deposition {};
	if (sputter)
	{
		Output::section("Sputtered source");
		const Sputtering::YieldTable table(opts.sput_table_file());

		// The ions' impact energies and angles from D+ test ions pushed
		// through the sheath field, which must then be on, or from the
		// formula at sput_angle_val
		Sheath::Model impact_model {Sheath::Model::off};
		if (opts.sput_impact_opt_int() == 1)
		{
			if (opts.sheath_model_int() == 0)
			{
				Errors::fatal_error("sput_impact_opt = \"sheath\" (the "
					"default) pushes the ions through the sheath field, but "
					"sheath_model is \"off\". Turn the sheath on, or set "
					"sput_impact_opt = \"formula\".");
			}
			impact_model = sheath_model;
		}
		// Impurity ions sputtering the wall besides the background ions
		const std::vector<Sputtering::Projectile> impurities {
			Sputtering::load_projectiles(opts)};
		source.emplace(*surface, bkg, table, opts, impact_model, impurities);
		source->print_summary();
		if (!(source->source_rate() > 0.0))
		{
			Errors::fatal_error("Nothing is sputtered off the wall (the "
				"source is 0 everywhere), so there are no particles to "
				"follow.");
		}
		// Where the sputtered atoms land back on the wall
		deposition.emplace(source->surface(), opts.imp_atom_num(),
			bkg.get_phi_sign());
		if (opts.imp_source_scale_fact() != 1.0)
		{
			Output::warn("imp_source_scale_fact isn't used with a "
				"sputtered source: the particles stand for the sputtered "
				"rate instead.");
		}
	}
	// The source and sheath keep copies of what they need
	surface.reset();

	// Self-sputtering and reflection: impurities landing on the wall
	// sputter more atoms and are reflected, and carry on as one of those.
	// With the sheath field on, they've been accelerated through it
	// already; without, the drop is added to their impact energy. Both
	// use the impurity-on-wall table, so reflection alone (Y = 0) is the
	// same object.
	std::optional<Sputtering::SelfSource> self {};
	const bool self_on {opts.sput_self_int() == 1};
	const bool reflect_on {opts.sput_reflect_int() == 1};
	if (self_on || reflect_on)
	{
		const std::string which {self_on ? "sput_self" : "sput_reflect"};
		if (!source)
		{
			Errors::fatal_error(which + " = \"on\" needs the sputtered "
				"source (imp_source_opt = \"sputter\").");
		}
		if (opts.sput_self_table_file() == "undefined")
		{
			Errors::fatal_error(which + " = \"on\" needs the impurity on "
				"the wall's table, set with sput_self_table_file.");
		}
		const Sputtering::YieldTable self_table(opts.sput_self_table_file());
		self.emplace(*source, self_table, opts, sheath.has_value());
		deposition->set_self(&*self);

		// Under the Sputtered source heading, since it adds to the source
		const std::string table_name {Output::file_name(
			opts.sput_self_table_file())};
		if (self_on)
		{
			Output::field("Self-sputter", "yields from " + table_name + ", "
				+ Output::exact(self_table.energy_min()) + " to "
				+ Output::exact(self_table.energy_max(), "eV"));
		}
		if (reflect_on)
		{
			Output::field("Reflection", "from " + table_name + ", up to "
				+ Output::count(self_table.n_reflected()) + " atoms per "
				"point");
		}
		Output::field("Table", Output::together(opts.sput_self_table_file()),
			Output::Level::verbose);
		std::string stop {"generation " + Output::count(
			opts.sput_self_max_gen())};
		if (reflect_on)
		{
			stop += " or " + Output::count(opts.sput_reflect_max())
				+ " reflections";
		}
		Output::field("Roulette", "below " + Output::num(self->min_weight(),
			"atoms/s") + "; the run stops at " + stop);
	}

	// Begin main particle following loop.
	timer.start(Timer::Section::Imp);
	Boundary::Fates fates {};
	Collisions::reset_skew_counts();
	Impurity::Statistics imp_stats {ImpurityTransport::follow_impurities(bkg, opts, 
		timer, source ? &*source : nullptr,
		deposition ? &*deposition : nullptr, &fates,
		sheath ? &*sheath : nullptr)};
	timer.stop(Timer::Section::Imp);

	// Sum what was counted over the ranks (collective), then print it all
	// on rank 0 in one Results section
	std::optional<std::array<Collisions::SkewCounts, 2>> skew_counts {};
	if (opts.imp_thermal_force_int() == 1)
		skew_counts = Collisions::reduce_skew_counts();
	if (deposition) deposition->reduce(0);
	if (self) self->reduce(0);

	// Reduce imp_stats from each rank, defined in impurity_stats.cpp. Only
	// rank 0 returns a meaningful result here.
	Impurity::Statistics global_stats {Impurity::reduce_stats(imp_stats)};

	if (rank == 0)
	{
		Output::section("Results");
		Boundary::print_fates(fates);
		if (deposition) deposition->print_summary(source->source_rate());
		if (self) self->print_summary(source->source_rate());
		if (skew_counts) Collisions::print_skew_counts(*skew_counts);

		// The derived quantities and the file. The file name is printed
		// even at quiet, as the one thing a quiet run is for.
		timer.start(Timer::Section::Save);
		Output::section("Saving");
		Output::detail("Derived quantities: density, velocity, charge, "
			"Nanbu s");
		global_stats.calc_density(bkg, opts);
		global_stats.calc_vels();
		global_stats.calc_charge();
		global_stats.calc_s();

		const std::string file {SaveResults::save_results(bkg, global_stats,
			opts, source ? &*source : nullptr,
			deposition ? &*deposition : nullptr, &fates,
			skew_counts ? &*skew_counts : nullptr)};
		std::error_code ec {};
		const auto size {std::filesystem::file_size(file, ec)};
		Output::message(Output::Level::quiet, ec ? file : file + " ("
			+ Output::bytes(static_cast<double>(size)) + ")");
		timer.stop(Timer::Section::Save);
	}

	// The end of the run, on rank 0: the time of each section (verbose),
	// the warnings again so they are found at the end of a long log, and
	// the total time
	timer.stop(Timer::Section::Total);
	if (rank == 0)
	{
		timer.print_summary();
		Output::print_warning_list();
		Output::raw(Output::Level::quiet, "\nFinished in "
			+ Output::duration(timer.seconds(Timer::Section::Total)) + ".");
	}

}  // flan
