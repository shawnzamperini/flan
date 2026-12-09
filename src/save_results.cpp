/**
* @file save_results.cpp
* @brief Routines for saving results of Flan simulation
*
* Right now only outputting everything into a single netCDF file is supported.
* Important to know that NcFile inherits from NcGroup, so we can pass an
* NcFile object into a function that calls for an NcGroup.
*
* The file is named <case_name>.nc and has four groups: input (the options
* used), geometry (grids, metric coefficients and basis vectors),
* background (the plasma) and output (the impurity results). The 4D arrays
* have dimensions (time, x, y, z), and the grid edge arrays use the
* "grid x", "grid y" and "grid z" dimensions, one longer than x, y and z.
* Every variable has a description attribute, and numeric ones a units
* attribute. Units of "(?)" depend on the computational coordinates used.
*
* A background with more than one zone (e.g., SOLEDGE3X) is saved
* differently, since each zone has its own grid. The input group and the
* times (geometry/time) are the same. A zones group holds the number of
* cells in each zone and what is across each zone face. Then each zone has
* its own group, zone1, zone2, ... (numbered from 1), with its own x, y, z
* and grid dimensions and geometry, background and output subgroups. These
* hold the same variables as for a single zone, interior cells only (no
* ghost cells), plus the wall mask chi and the poloidal cell corners
* R_corners and Z_corners for plotting.
*/
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include "background.h"
#include "config.h"
#include "git_commit.h"
#include "errors.h"
#include "flan_types.h"
#include "netcdf"
#include "options.h"
#include "output.h"
#include "save_results.h"
#include "sheath.h"
#include "sputtering.h"
#include "wall_regions.h"
#include "vectors.h"
#include "zones.h"

namespace SaveResults
{
	/// The arrays left out of the file because they are empty, listed at
	/// debug at the end of save_netcdf
	std::vector<std::string>& skipped_empty()
	{
		static std::vector<std::string> names {};
		return names;
	}

	/**
	* Saves the results of a simulation.
	*
	* Entry point for saving. Right now this just calls save_netcdf, but it
	* leaves room for other output formats.
	*
	* @param bkg Background plasma, saved along with the grids and geometry.
	* @param imp_stats Impurity statistics to save.
	* @param opts Simulation options, saved in the input group.
	* @param source Sputtered source, saved in the sputtering group if
	*        given (imp_source_opt = "sputter").
	* @param deposition Where the sputtered atoms landed back on the wall,
	*        saved in the sputtering group if given along with source.
	* @param fates What happened to the particles, saved as attributes of
	*        the sputtering group if given along with source.
	* @param skew_counts How the thermal force's skewed sampling went for
	*        ions [0] and electrons [1], saved as attributes of a
	*        thermal_force group if given (imp_thermal_force = "on").
	* @return The file written.
	*/
	std::string save_results(const Background::Background& bkg, 
		Impurity::Statistics& imp_stats, const Options::Options& opts,
		const Sputtering::Source* source,
		const Sputtering::Deposition* deposition,
		const Boundary::Fates* fates,
		const std::array<Collisions::SkewCounts, 2>* skew_counts)
	{
		// Right now this is just a redirect to the netcdf option. I built 
		// it this way to allow other save options in the future if desired.
		return save_netcdf(bkg, imp_stats, opts, source, deposition, fates,
			skew_counts);
	
	}

	/**
	* Creates a netCDF variable with the netCDF type matching T.
	*
	* double, float and int are supported. Strings must be saved with
	* save_string instead. Any other type is a programming error and stops
	* the run with Errors::fatal_error.
	*
	* @tparam T C++ type of the values that will be stored.
	* @param nc_group Group (or file) to add the variable to.
	* @param var_name Name of the variable.
	* @param dim Dimension of the variable.
	* @return The new, empty variable.
	*/
	template <typename T>
	netCDF::NcVar create_var(const netCDF::NcGroup& nc_group,
		const std::string& var_name, const netCDF::NcDim& dim)
	{
			// Create variable with netCDF type based on which template is 
			// being used.
			netCDF::NcVar var {};
			if constexpr (std::is_same_v<T, double>)
			{
				var = nc_group.addVar(var_name, netCDF::ncDouble, dim);
			}
			else if constexpr (std::is_same_v<T, float>)
			{
				var = nc_group.addVar(var_name, netCDF::ncFloat, dim);
			}
			else if constexpr (std::is_same_v<T, int>)
			{
				var = nc_group.addVar(var_name, netCDF::ncInt, dim);
			}
			else if constexpr (std::is_same_v<T, std::vector<std::string>>)
			{
				Errors::fatal_error("If you want to save a string you must "
					"call save_string. var_name = " + var_name);
			}
			else
			{
				Errors::fatal_error("Variable type for NetCDF file not "
					"recognized. var_name = " + var_name);
			}

			return var;
	}

	/**
	* Saves a single number as a variable in nc_group.
	*
	* @tparam T Type of the value: double, float or int.
	* @param nc_group Group (or file) to save into.
	* @param value Value to save.
	* @param var_name Name of the variable.
	* @param dim Length 1 dimension for scalars ("scalar").
	* @param description Description attribute.
	* @param units Units attribute, e.g., "(s)". Empty for unitless values.
	*/
	template <typename T>
	void save_scalar(const netCDF::NcGroup& nc_group, const T value, 
		const std::string& var_name, const netCDF::NcDim& dim, 
		const std::string& description, const std::string& units)
	{
			// Create netCDF variable holding the templated type
			netCDF::NcVar var {create_var<T>(nc_group, var_name, dim)};

			// Put value into it (a pointer is expected here as part of the
			// netCDF API). 
			var.putVar(&value);

			// Add description
			var.putAtt("description", description);

			// Add units
			var.putAtt("units", units);
	}

	/**
	* Saves a string as a variable in nc_group.
	*
	* @param nc_group Group (or file) to save into.
	* @param value String to save.
	* @param var_name Name of the variable.
	* @param dim Length 1 dimension for strings ("num_string").
	* @param description Description attribute.
	*/
	void save_string(const netCDF::NcGroup& nc_group, const std::string value, 
		const std::string& var_name, const netCDF::NcDim& dim, 
		const std::string& description)
	{
			// Create netCDF string variable
			netCDF::NcVar var {nc_group.addVar(var_name, netCDF::ncString, dim)};
			
			// NetCDF expects the string to be passed as an array of C-style
			// strings since the API is just a wrapper for the C API.. They just
			// can't make anything simple can they.
			std::vector<const char*> c_strs {value.c_str()};

			// Put string vector into it
			var.putVar(c_strs.data());

			// Add description
			var.putAtt("description", description);
	}

	/**
	* Saves a 1D vector as a variable in nc_group.
	*
	* An empty vector is skipped with a warning, since netCDF can't store a
	* zero-length variable. dim must have the same length as vec.
	*
	* @tparam T Type of the values: double, float or int.
	* @param nc_group Group (or file) to save into.
	* @param vec Values to save.
	* @param var_name Name of the variable.
	* @param dim Dimension of the variable, the same length as vec.
	* @param description Description attribute.
	* @param units Units attribute.
	*/
	template <typename T>
	void save_vector_1d(const netCDF::NcGroup& nc_group, std::vector<T> vec, 
		const std::string& var_name, const netCDF::NcDim& dim, 
		const std::string& description, const std::string& units)
	{
		// Vector cannot be zero-length.
		if (vec.size() == 0)
		{
			// Expected for a background without this array; listed at
			// debug once the file is written
			skipped_empty().push_back(var_name);
		}
		else
		{
			// Create variable with netCDF type based on which template is being 
			// used.
			netCDF::NcVar var {};
			if constexpr (std::is_same_v<T, double>)
			{
				var = nc_group.addVar(var_name, netCDF::ncDouble, dim);
			}
			else if constexpr (std::is_same_v<T, float>)
			{
				var = nc_group.addVar(var_name, netCDF::ncFloat, dim);
			}
			else if constexpr (std::is_same_v<T, int>)
			{
				var = nc_group.addVar(var_name, netCDF::ncInt, dim);
			}

			// Put vector data into it.
			var.putVar(vec.data());

			// Add description
			var.putAtt("description", description);

			// Add units
			var.putAtt("units", units);
		}
	}

	/**
	* Saves a Vector3D, or a single-zone ZonedVector without ghost cells, as
	* a variable in nc_group.
	*
	* The flattened data is written as is, since netCDF uses the same
	* row-major order. An empty vector is skipped with a warning. The
	* dimensions must match the shape of vec.
	*
	* @tparam V Type of the vector. Its values must be double, float or
	*         int.
	* @param nc_group Group (or file) to save into.
	* @param vec Values to save.
	* @param var_name Name of the variable.
	* @param dim1 First dimension of the variable.
	* @param dim2 Second dimension of the variable.
	* @param dim3 Third dimension of the variable.
	* @param description Description attribute.
	* @param units Units attribute.
	*/
	template <typename V>
	void save_vector_3d(const netCDF::NcGroup& nc_group, const V& vec,
		const std::string& var_name, const netCDF::NcDim& dim1,
		const netCDF::NcDim& dim2, const netCDF::NcDim& dim3, 
		const std::string& description, const std::string& units)
	{
		// Type of the values
		using T = std::remove_cvref_t<decltype(vec.get_data()[0])>;

		if (vec.get_data().size() == 0)
		{
			// Expected for a background without this array; listed at
			// debug once the file is written
			skipped_empty().push_back(var_name);
		}
		else
		{
			// Save as appropriate type. This isn't actually necessary since
			// netCDF will upcast a float to double, but no point in doing 
			// that if it'll just take up extra space.
			netCDF::NcVar var {};
			if constexpr (std::is_same_v<T, double>)
			{
				var = nc_group.addVar(var_name, netCDF::ncDouble, 
					{dim1, dim2, dim3});
			}
			else if constexpr (std::is_same_v<T, float>)
			{
				var = nc_group.addVar(var_name, netCDF::ncFloat, 
					{dim1, dim2, dim3});
			}
			else if constexpr (std::is_same_v<T, int>)
			{
				var = nc_group.addVar(var_name, netCDF::ncInt, 
					{dim1, dim2, dim3});
			}

			// We actually save it as a flattened array no matter the
			// dimension, which is how we represent the data internally 
			// already. So just throw that data in there.
			var.putVar(vec.get_data().data());

			// Add description
			var.putAtt("description", description);

			// Add units
			var.putAtt("units", units);
		}
	}

	/**
	* Saves a Vector4D, or a single-zone ZonedVector without ghost cells, as
	* a variable in nc_group.
	*
	* The flattened data is written as is, since netCDF uses the same
	* row-major order. An empty vector is skipped with a warning. The
	* dimensions must match the shape of vec.
	*
	* @tparam V Type of the vector. Its values must be double, float or
	*         int.
	* @param nc_group Group (or file) to save into.
	* @param vec Values to save.
	* @param var_name Name of the variable.
	* @param dim1 First dimension of the variable (usually time).
	* @param dim2 Second dimension of the variable.
	* @param dim3 Third dimension of the variable.
	* @param dim4 Fourth dimension of the variable.
	* @param description Description attribute.
	* @param units Units attribute.
	*/
	template <typename V>
	void save_vector_4d(const netCDF::NcGroup& nc_group, const V& vec,
		const std::string& var_name, const netCDF::NcDim& dim1,
		const netCDF::NcDim& dim2, const netCDF::NcDim& dim3, 
		const netCDF::NcDim& dim4, const std::string& description, 
		const std::string& units)
	{
		// Type of the values
		using T = std::remove_cvref_t<decltype(vec.get_data()[0])>;

		if (vec.get_data().size() == 0)
		{
			// Expected for a background without this array; listed at
			// debug once the file is written
			skipped_empty().push_back(var_name);
		}
		else
		{
			// Save as appropriate type. This isn't actually necessary since
			// netCDF will upcast a float to double, but no point in doing 
			// that if it'll just take up extra space.
			netCDF::NcVar var {};
			if constexpr (std::is_same_v<T, double>)
			{
				var = nc_group.addVar(var_name, netCDF::ncDouble, 
					{dim1, dim2, dim3, dim4});
			}
			else if constexpr (std::is_same_v<T, float>)
			{
				var = nc_group.addVar(var_name, netCDF::ncFloat, 
					{dim1, dim2, dim3, dim4});
			}
			else if constexpr (std::is_same_v<T, int>)
			{
				var = nc_group.addVar(var_name, netCDF::ncInt, 
					{dim1, dim2, dim3, dim4});
			}

			// We actually save it as a flattened array no matter the
			// dimension, which is how we represent the data internally 
			// already. So just throw that data in there.
			var.putVar(vec.get_data().data());

			// Add description
			var.putAtt("description", description);

			// Add units
			var.putAtt("units", units);
		}
	}

	/**
	* Saves every input option into the "input" group.
	*
	* Each option is saved under its option name, with a description and,
	* for numbers, units. The groups follow the Input Options page of the
	* docs. An option added to load_input should be added here too.
	*
	* @param nc_file File to save into. The "scalar" and "num_string"
	*        dimensions must already exist.
	* @param opts Simulation options.
	*/
	void save_input_options(const netCDF::NcFile& nc_file, 
		const Options::Options& opts)
	{
		// Create group to organize things into and access dimensions
		netCDF::NcGroup input_group {nc_file.addGroup("input")};
		netCDF::NcDim dim_scalar {nc_file.getDim("scalar")};
		netCDF::NcDim dim_str {nc_file.getDim("num_string")};

		// Simulation
		save_string(input_group, opts.case_name(), "case_name", dim_str, 
			"case name");
		save_string(input_group, opts.use_gpu(), "use_gpu", dim_str, 
			"GPU acceleration option");
		save_scalar(input_group, opts.seed(), "seed", dim_scalar, 
			"base seed for the random number generators (negative = from "
			"the clock)", "");
		save_scalar(input_group, opts.slot_cap(), "slot_cap", dim_scalar, 
			"maximum number of particle slots", "");
		save_scalar(input_group, opts.print_interval(), "print_interval", 
			dim_scalar, "number of progress updates printed", "");
		save_string(input_group, opts.verbosity(), "verbosity", dim_str,
			"how much is printed while running");

		// Background plasma
		save_string(input_group, opts.bkg_source(), "bkg_source", dim_str, 
			"source of background plasma");
		save_scalar(input_group, opts.min_ne(), "min_ne", dim_scalar, 
			"lower limit on the electron density", "(m-3)");
		save_scalar(input_group, opts.min_te(), "min_te", dim_scalar, 
			"lower limit on the electron temperature", "(eV)");
		save_scalar(input_group, opts.min_ti(), "min_ti", dim_scalar, 
			"lower limit on the ion temperature", "(eV)");
		save_scalar(input_group, opts.slab_ne(), "slab_ne", dim_scalar,
			"slab background: electron (and ion) density", "(m-3)");
		save_scalar(input_group, opts.slab_te(), "slab_te", dim_scalar,
			"slab background: electron temperature", "(eV)");
		save_scalar(input_group, opts.slab_ti(), "slab_ti", dim_scalar,
			"slab background: ion temperature", "(eV)");
		save_scalar(input_group, opts.slab_flow(), "slab_flow", dim_scalar,
			"slab background: plasma flow along B (+X)", "(m/s)");
		save_scalar(input_group, opts.slab_heat_flux_i(), "slab_heat_flux_i", dim_scalar,
			"slab background: ion parallel heat flux / (n Ti v_th,i)", "");
		save_scalar(input_group, opts.slab_heat_flux_e(), "slab_heat_flux_e", dim_scalar,
			"slab background: electron parallel heat flux / (n Te v_th,e)", "");
		save_scalar(input_group, opts.slab_bmag(), "slab_bmag", dim_scalar,
			"slab background: magnetic field strength (along +X)", "(T)");
		save_scalar(input_group, opts.slab_tmax(), "slab_tmax", dim_scalar,
			"slab background: end of the time range", "(s)");
		save_scalar(input_group, opts.slab_efield_y(), "slab_efield_y", dim_scalar,
			"slab background: electric field in +Y at t = 0", "(V/m)");
		save_scalar(input_group, opts.slab_efield_y_rate(), "slab_efield_y_rate", dim_scalar,
			"slab background: rate of change of the electric field in +Y", "(V/m/s)");
		save_scalar(input_group, opts.slab_bgrad_y(), "slab_bgrad_y", dim_scalar,
			"slab background: relative gradient of the field strength in +Y", "(1/m)");
		save_scalar(input_group, opts.slab_major_radius(), "slab_major_radius", dim_scalar,
			"slab background: major radius the box is bent to (0 = straight)", "(m)");
		save_string(input_group, opts.slab_wall(), "slab_wall", dim_str,
			"slab background: which face is a wall");
		save_scalar(input_group, opts.slab_b_angle(), "slab_b_angle", dim_scalar,
			"slab background: angle of the field from +X toward -Y", "(deg)");

		save_string(input_group, opts.save_track(), "save_track", dim_str, 
			"save particle t,x,y,z track option");

		// Options related to reading in Gkeyll files
		save_string(input_group, opts.gkyl_dir(), "gkyl_dir", dim_str, 
			"directory containing Gkeyll data");
		save_string(input_group, opts.gkyl_casename(), "gkyl_casename", dim_str, 
			"name of Gkeyll case");
		save_scalar(input_group, opts.gkyl_frame_start(), "gkyl_frame_start", 
			dim_scalar, "first Gkeyll frame to load", "");
		save_scalar(input_group, opts.gkyl_frame_end(), "gkyl_frame_end", 
			dim_scalar, "last Gkeyll frame to load", "");
		save_string(input_group, opts.gkyl_elec_name(), "gkyl_elec_name", 
			dim_str, "name of electron species in Gkeyll");
		save_string(input_group, opts.gkyl_ion_name(), "gkyl_ion_name", 
			dim_str, "name of main ion species in Gkeyll");
		save_scalar(input_group, opts.gkyl_elec_mass_amu(), 
			"gkyl_elec_mass_amu", dim_scalar, 
			"electron mass used in Gkeyll", "(amu)");
		save_scalar(input_group, opts.gkyl_ion_mass_amu(), 
			"gkyl_ion_mass_amu", dim_scalar, 
			"main ion mass used in Gkeyll", "(amu)");
		save_string(input_group, opts.gkyl_file_type(), "gkyl_file_type", 
			dim_str, "file format of the Gkeyll output");
		save_string(input_group, opts.gkyl_moment_type(), "gkyl_moment_type", 
			dim_str, "type of moment files in the Gkeyll output");
		save_string(input_group, opts.gkyl_heat_flux(), "gkyl_heat_flux",
			dim_str, "source of the Gkeyll parallel heat fluxes");
		save_scalar(input_group, opts.gkyl_kappa_coef_e(), "gkyl_kappa_coef_e",
			dim_scalar, "Gkeyll electron parallel conduction coefficient", "");
		save_scalar(input_group, opts.gkyl_kappa_coef_i(), "gkyl_kappa_coef_i",
			dim_scalar, "Gkeyll ion parallel conduction coefficient", "");
		save_scalar(input_group, opts.gkyl_kappa_limit_e(), "gkyl_kappa_limit_e",
			dim_scalar, "Gkeyll electron conduction flux limiter (<= 0 none)", "");
		save_scalar(input_group, opts.gkyl_kappa_limit_i(), "gkyl_kappa_limit_i",
			dim_scalar, "Gkeyll ion conduction flux limiter (<= 0 none)", "");
		save_scalar(input_group, opts.gkyl_nu_frac(), "gkyl_nu_frac",
			dim_scalar, "Gkeyll collision frequency factor for the conduction", "");
		save_string(input_group, opts.calc_grad_elec(), "calc_grad_elec", 
			dim_str, "calculate the electric field gradient option");

		// Options related to reading in SOLEDGE3X files
		save_string(input_group, opts.s3x_dir(), "s3x_dir", dim_str,
			"directory containing SOLEDGE3X data");
		save_string(input_group, opts.s3x_mesh_file(), "s3x_mesh_file", dim_str,
			"name of SOLEDGE3X mesh file");
		save_scalar(input_group, opts.s3x_frame_start(), "s3x_frame_start", dim_scalar,
			"first SOLEDGE3X plasma frame to load", "");
		save_scalar(input_group, opts.s3x_frame_end(), "s3x_frame_end", dim_scalar,
			"last SOLEDGE3X plasma frame to load", "");
		save_string(input_group, opts.s3x_ref_file(), "s3x_ref_file", dim_str,
			"name of SOLEDGE3X reference (normalization) file");
		save_string(input_group, opts.s3x_plasma_file(), "s3x_plasma_file",
			dim_str, "single SOLEDGE3X plasma file for a steady background, "
			"or none");
		save_string(input_group, opts.s3x_chi_absorb(), "s3x_chi_absorb", dim_str,
			"absorb particles inside the SOLEDGE3X wall option");
		save_string(input_group, opts.s3x_heat_flux(), "s3x_heat_flux", dim_str,
			"source of the SOLEDGE3X parallel heat fluxes");
		save_scalar(input_group, opts.s3x_kappa_coef_e(), "s3x_kappa_coef_e", dim_scalar,
			"SOLEDGE3X electron parallel conduction coefficient", "");
		save_scalar(input_group, opts.s3x_kappa_coef_i(), "s3x_kappa_coef_i", dim_scalar,
			"SOLEDGE3X ion parallel conduction coefficient", "");
		save_scalar(input_group, opts.s3x_kappa_limit_e(), "s3x_kappa_limit_e", dim_scalar,
			"SOLEDGE3X electron conduction flux limiter (negative: the run's)", "");
		save_scalar(input_group, opts.s3x_kappa_limit_i(), "s3x_kappa_limit_i", dim_scalar,
			"SOLEDGE3X ion conduction flux limiter (negative: the run's)", "");

		// Options related to reading in HERMES runs
		save_string(input_group, opts.hermes_format(), "hermes_format", dim_str,
			"HERMES output format");
		save_string(input_group, opts.hermes_grid_file(), "hermes_grid_file", dim_str,
			"HERMES hypnotoad grid file");
		save_string(input_group, opts.hermes_snap_dir(), "hermes_snap_dir", dim_str,
			"directory containing HERMES snapshots");
		save_string(input_group, opts.hermes_ion_species(), "hermes_ion_species", dim_str,
			"HERMES main ion species name");
		save_scalar(input_group, opts.hermes_snap_start(), "hermes_snap_start", dim_scalar,
			"first HERMES snapshot to load", "");
		save_scalar(input_group, opts.hermes_snap_end(), "hermes_snap_end", dim_scalar,
			"last HERMES snapshot to load", "");
		save_scalar(input_group, opts.hermes_snap_stride(), "hermes_snap_stride", dim_scalar,
			"HERMES snapshot stride", "");
		save_scalar(input_group, opts.hermes_nnorm(), "hermes_nnorm", dim_scalar,
			"HERMES density normalization", "(m-3)");
		save_scalar(input_group, opts.hermes_tnorm(), "hermes_tnorm", dim_scalar,
			"HERMES temperature normalization", "(eV)");
		save_scalar(input_group, opts.hermes_bnorm(), "hermes_bnorm", dim_scalar,
			"HERMES magnetic field normalization", "(T)");
		save_scalar(input_group, opts.hermes_ion_mass_amu(), "hermes_ion_mass_amu", dim_scalar,
			"HERMES main ion mass number", "(amu)");
		save_scalar(input_group, opts.hermes_zperiod(), "hermes_zperiod", dim_scalar,
			"HERMES toroidal periodicity", "");
		save_string(input_group, opts.hermes_heat_flux(), "hermes_heat_flux", dim_str,
			"source of the HERMES parallel heat fluxes");
		save_string(input_group, opts.hermes_field_aligned(), "hermes_field_aligned", dim_str,
			"HERMES field-aligned interpolation option");
		save_string(input_group, opts.hermes_inductive_epar(), "hermes_inductive_epar", dim_str,
			"inductive parallel electric field from a BOUT++ Hermes-3 run");
		save_scalar(input_group, opts.hermes_kappa_coef_e(), "hermes_kappa_coef_e", dim_scalar,
			"HERMES electron parallel conduction coefficient", "");
		save_scalar(input_group, opts.hermes_kappa_coef_i(), "hermes_kappa_coef_i", dim_scalar,
			"HERMES ion parallel conduction coefficient", "");
		save_scalar(input_group, opts.hermes_kappa_limit_alpha(), "hermes_kappa_limit_alpha", dim_scalar,
			"HERMES conduction flux limiter", "");

		// Sputtering
		save_string(input_group, opts.imp_source_opt(), "imp_source_opt",
			dim_str, "where impurities come from option");
		save_string(input_group, opts.sput_table_file(), "sput_table_file",
			dim_str, "sputtering yield table file");
		save_string(input_group, opts.sput_flux_opt(), "sput_flux_opt",
			dim_str, "flow carrying ions onto the wall option");
		save_string(input_group, opts.sput_bohm_floor(), "sput_bohm_floor",
			dim_str, "parallel flow onto the wall at least the sound speed "
			"option");
		save_string(input_group, opts.sheath_model(), "sheath_model",
			dim_str, "sheath field in front of the walls");
		save_scalar(input_group, opts.sheath_fd(), "sheath_fd", dim_scalar,
			"share of the sheath drop in the Debye sheath, -1 for the one "
			"from the field angle", "");
		save_scalar(input_group, opts.sheath_drop(), "sheath_drop",
			dim_scalar, "sheath drop over Te, -1 for the floating drop", "");
		save_string(input_group, opts.sput_impact_opt(), "sput_impact_opt",
			dim_str, "where the ions' impact energies and angles come from");
		save_string(input_group, opts.sput_self(), "sput_self", dim_str,
			"self-sputtering option");
		save_string(input_group, opts.sput_self_table_file(),
			"sput_self_table_file", dim_str, "self-sputtering yield table "
			"file");
		save_scalar(input_group, opts.sput_self_min_weight(),
			"sput_self_min_weight", dim_scalar, "weight below which "
			"self-sputtered particles play Russian roulette, over the "
			"source particles' weight", "");
		save_scalar(input_group, opts.sput_self_max_gen(),
			"sput_self_max_gen", dim_scalar, "most self-sputtering "
			"generations before the run stops as an avalanche", "");
		save_string(input_group, opts.sput_reflect(), "sput_reflect",
			dim_str, "reflection option");
		save_scalar(input_group, opts.sput_reflect_max(),
			"sput_reflect_max", dim_scalar, "most reflections of one "
			"particle before the run stops", "");
		save_scalar(input_group, opts.sput_angle_val(), "sput_angle_val",
			dim_scalar, "angle of incidence of ions on the wall from the "
			"normal", "(degrees)");
		save_scalar(input_group, opts.sput_max_wall_dist(),
			"sput_max_wall_dist", dim_scalar, "distance from the wall outline "
			"a wall face can be before falling back to its own normal",
			"(cell widths)");
		save_string(input_group, opts.sput_wall_regions(),
			"sput_wall_regions", dim_str, "file of the regions of the wall "
			"made of the impurity, or none for all of it");
		save_string(input_group, opts.sput_proj_atom_nums(),
			"sput_proj_atom_nums", dim_str, "atomic numbers of the impurity "
			"ions sputtering the wall besides the background ions");
		save_string(input_group, opts.sput_proj_concs(), "sput_proj_concs",
			dim_str, "their ion densities over ne");
		save_string(input_group, opts.sput_proj_tables(), "sput_proj_tables",
			dim_str, "their sputtering yield tables");
		save_string(input_group, opts.sput_proj_charges(),
			"sput_proj_charges", dim_str, "their charge states at the wall, "
			"coronal or fixed");
		save_string(input_group, opts.sput_proj_openadas_years(),
			"sput_proj_openadas_years", dim_str, "their OpenADAS years");

		// Geometry and boundaries
		save_string(input_group, opts.tbound_type(), "tbound_type", 
			dim_str, "time boundary condition");
		save_string(input_group, opts.min_xbound_type(), "min_xbound_type", 
			dim_str, "minimum x boundary condition");
		save_string(input_group, opts.max_xbound_type(), "max_xbound_type", 
			dim_str, "maximum x boundary condition");
		save_string(input_group, opts.min_ybound_type(), "min_ybound_type", 
			dim_str, "minimum y boundary condition");
		save_string(input_group, opts.max_ybound_type(), "max_ybound_type", 
			dim_str, "maximum y boundary condition");
		save_string(input_group, opts.min_zbound_type(), "min_zbound_type", 
			dim_str, "minimum z boundary condition");
		save_string(input_group, opts.max_zbound_type(), "max_zbound_type", 
			dim_str, "maximum z boundary condition");
		save_scalar(input_group, opts.imp_xbound_buffer(), "imp_xbound_buffer", 
			dim_scalar, "buffer for x boundary conditions", "(?)");
		save_scalar(input_group, opts.imp_ybound_buffer(), "imp_ybound_buffer", 
			dim_scalar, "buffer for y boundary conditions", "(?)");
		save_scalar(input_group, opts.imp_zbound_buffer(), "imp_zbound_buffer", 
			dim_scalar, "buffer for z boundary conditions", "(?)");
		save_scalar(input_group, opts.lcfs_x(), "lcfs_x", 
			dim_scalar, "x value where the LCFS is located", "(?)");
		save_scalar(input_group, opts.lcfs_y(), "lcfs_y", 
			dim_scalar, "y value where the LCFS is located", "(?)");
		save_scalar(input_group, opts.lcfs_z(), "lcfs_z", 
			dim_scalar, "z value where the LCFS is located", "(?)");
		save_scalar(input_group, opts.sep_x_bc_xp_z1(), "sep_x_bc_xp_z1", 
			dim_scalar, 
			"first z value for the separatrix x boundary near the X-point",
			"(?)");
		save_scalar(input_group, opts.sep_x_bc_xp_z2(), "sep_x_bc_xp_z2", 
			dim_scalar, 
			"second z value for the separatrix x boundary near the X-point",
			"(?)");

		// Impurity characteristics
		save_scalar(input_group, opts.imp_atom_num(), "imp_atom_num", 
			dim_scalar, "impurity atomic number", "");
		save_scalar(input_group, opts.imp_iz_max_charge(), "imp_iz_max_charge",
			dim_scalar, "highest charge the impurity ionizes to (below 0: no "
			"limit)", "");
		save_scalar(input_group, opts.imp_mass_amu(), "imp_mass_amu", 
			dim_scalar, "impurity mass", "(amu)");
		save_scalar(input_group, opts.imp_init_charge(), "imp_init_charge", 
			dim_scalar, "impurity initial charge", "");

		// Impurity transport options
		save_scalar(input_group, opts.imp_num(), "imp_num", 
			dim_scalar, "number of primary impurities followed", "");
		save_string(input_group, opts.imp_tstart_opt(), "imp_tstart_opt", 
			dim_str, "impurity starting time option");
		save_scalar(input_group, opts.imp_tstart_val(), "imp_tstart_val", 
			dim_scalar, 
			"impurity starting time (imp_tstart_opt = single_value)", "(s)");
		save_scalar(input_group, opts.imp_trange_min(), "imp_trange_min", 
			dim_scalar, 
			"impurity starting time minimum (imp_tstart_opt = range)", "(s)");
		save_scalar(input_group, opts.imp_trange_max(), "imp_trange_max", 
			dim_scalar, 
			"impurity starting time maximum (imp_tstart_opt = range)", "(s)");
		save_string(input_group, opts.imp_xstart_opt(), "imp_xstart_opt", 
			dim_str, "impurity starting x option");
		save_scalar(input_group, opts.imp_xstart_val(), "imp_xstart_val", 
			dim_scalar, 
			"impurity starting x (imp_xstart_opt = single_value)", "(?)");
		save_scalar(input_group, opts.imp_xrange_min(), "imp_xrange_min", 
			dim_scalar, 
			"impurity starting x minimum (imp_xstart_opt = range)", "(?)");
		save_scalar(input_group, opts.imp_xrange_max(), "imp_xrange_max", 
			dim_scalar, 
			"impurity starting x maximum (imp_xstart_opt = range)", "(?)");
		save_string(input_group, opts.imp_ystart_opt(), "imp_ystart_opt", 
			dim_str, "impurity starting y option");
		save_scalar(input_group, opts.imp_ystart_val(), "imp_ystart_val", 
			dim_scalar, 
			"impurity starting y (imp_ystart_opt = single_value)", "(?)");
		save_scalar(input_group, opts.imp_yrange_min(), "imp_yrange_min", 
			dim_scalar, 
			"impurity starting y minimum (imp_ystart_opt = range)", "(?)");
		save_scalar(input_group, opts.imp_yrange_max(), "imp_yrange_max", 
			dim_scalar, 
			"impurity starting y maximum (imp_ystart_opt = range)", "(?)");
		save_string(input_group, opts.imp_zstart_opt(), "imp_zstart_opt", 
			dim_str, "impurity starting z option");
		save_scalar(input_group, opts.imp_zstart_val(), "imp_zstart_val", 
			dim_scalar, 
			"impurity starting z (imp_zstart_opt = single_value)", "(?)");
		save_scalar(input_group, opts.imp_zone_start_val(),
			"imp_zone_start_val", dim_scalar,
			"zone impurities start in (numbered from 1)", "");
		save_scalar(input_group, opts.imp_zrange_min(), "imp_zrange_min", 
			dim_scalar, 
			"impurity starting z minimum (imp_zstart_opt = range)", "(?)");
		save_scalar(input_group, opts.imp_zrange_max(), "imp_zrange_max", 
			dim_scalar, 
			"impurity starting z maximum (imp_zstart_opt = range)", "(?)");
		save_string(input_group, opts.imp_temp_start_opt(), 
			"imp_temp_start_opt", dim_str, 
			"impurity starting temperature option");
		save_scalar(input_group, opts.imp_temp_start_val(), 
			"imp_temp_start_val", dim_scalar, 
			"impurity starting temperature (imp_temp_start_opt = "
			"single_value)", "(eV)");
		save_scalar(input_group, opts.imp_vX_start_val(), "imp_vX_start_val", dim_scalar,
			"impurity starting velocity in X, added to the thermal one", "(m/s)");
		save_scalar(input_group, opts.imp_vY_start_val(), "imp_vY_start_val", dim_scalar,
			"impurity starting velocity in Y, added to the thermal one", "(m/s)");
		save_scalar(input_group, opts.imp_vZ_start_val(), "imp_vZ_start_val", dim_scalar,
			"impurity starting velocity in Z, added to the thermal one", "(m/s)");
		save_string(input_group, opts.imp_collisions(), "imp_collisions", 
			dim_str, "impurity collisions with background plasma option");
		save_string(input_group, opts.imp_thermal_force(),
			"imp_thermal_force", dim_str, "thermal force in the collisions "
			"(heat-flux skewed background) option");
		save_scalar(input_group, opts.imp_coll_subcycle_target(),
			"imp_coll_subcycle_target", dim_scalar, "largest s0 (Nanbu s "
			"at the background thermal speed) of a collision sub-step", "");
		save_scalar(input_group, opts.imp_coll_subcycle_cap(),
			"imp_coll_subcycle_cap", dim_scalar, "largest number of "
			"sub-steps per collision (1 = no sub-cycling)", "");
		save_scalar(input_group, opts.imp_anom_diff_rad(),
			"imp_anom_diff_rad", dim_scalar, "anomalous diffusion "
			"coefficient across the flux surfaces", "(m2/s)");
		save_scalar(input_group, opts.imp_anom_diff_binorm(),
			"imp_anom_diff_binorm", dim_scalar, "anomalous diffusion "
			"coefficient within the flux surface, across B", "(m2/s)");
		save_string(input_group, opts.imp_time_step_opt(), "imp_time_step_opt", 
			dim_str, "impurity time step option");
		save_scalar(input_group, opts.imp_time_step(), "imp_time_step", 
			dim_scalar, "impurity time step", "(s)");
		save_scalar(input_group, opts.imp_time_step_min(), "imp_time_step_min", 
			dim_scalar, "minimum allowed impurity time step", "(s)");
		save_scalar(input_group, opts.imp_max_time(), "imp_max_time", 
			dim_scalar, "maximum time a particle is followed", "(s)");
		save_scalar(input_group, opts.imp_source_scale_fact(), 
			"imp_source_scale_fact", dim_scalar, 
			"scaling factor to convert density to m-3", "(particles/s)");
		save_string(input_group, opts.imp_iz_recomb(), "imp_iz_recomb", 
			dim_str, "impurity ionization/recombination option");

		// Variance reduction options
		save_string(input_group, opts.var_red_split(), "var_red_split", 
			dim_str, "variance reduction particle splitting option");
		save_string(input_group, opts.var_red_import(), "var_red_import", 
			dim_str, "importance criteria for variance reduction");
		save_scalar(input_group, opts.var_red_freq(), "var_red_freq", 
			dim_scalar, "variance reduction criteria update frequency", "");
		save_scalar(input_group, opts.var_red_min_weight(), 
			"var_red_min_weight", dim_scalar, 
			"minimum allowed particle weight for variance reduction", "");
		save_scalar(input_group, opts.var_red_med_mod(), 
			"var_red_med_mod", dim_scalar, 
			"multiplier for median importance (var_red_import = median)", "");
		save_string(input_group, opts.var_red_rusrol(), "var_red_rusrol", 
			dim_str, "Russian roulette variance reduction option");
		save_scalar(input_group, opts.var_red_rusrol_prob(), 
			"var_red_rusrol_prob", dim_scalar, 
			"kill probability for Russian roulette variance reduction", "");

		// OpenADAS options
		save_string(input_group, opts.openadas_root(), "openadas_root", 
			dim_str, "directory containing OpenADAS data");
		save_scalar(input_group, opts.openadas_year(), "openadas_year", 
			dim_scalar, "year for OpenADAS files", "");

	}

	/**
	* Saves the grids and geometry into the "geometry" group.
	*
	* This is the background times, the computational cell centers and
	* edges, the physical (X, Y, Z) cell centers and edges, the Jacobian,
	* the metric coefficients, the tangent and reciprocal basis vectors, and
	* the dual basis components of the magnetic field.
	*
	* @param nc_file File to save into. The time, x, y, z and grid
	*        dimensions must already exist.
	* @param bkg Background plasma holding the geometry.
	*/
	void save_geometry(const netCDF::NcFile& nc_file, 
		const Background::Background& bkg)
	{
		// Create group to organize things into and access dimensions
		netCDF::NcGroup geo_group {nc_file.addGroup("geometry")};
		netCDF::NcDim dim1 {nc_file.getDim("time")};
		netCDF::NcDim dim2 {nc_file.getDim("x")};
		netCDF::NcDim dim3 {nc_file.getDim("y")};
		netCDF::NcDim dim4 {nc_file.getDim("z")};
		netCDF::NcDim grid_dim2 {nc_file.getDim("grid x")};
		netCDF::NcDim grid_dim3 {nc_file.getDim("grid y")};
		netCDF::NcDim grid_dim4 {nc_file.getDim("grid z")};

		// Time
		save_vector_1d(geo_group, bkg.get_times(), "time", dim1, 
			"time for each frame", "(s)");

		// Cell centers in computational space - x, y, z
		// We don't actually know what the units will be, since it depends
		// on the computational coordinates used.
		save_vector_1d(geo_group, bkg.get_x(0), "x", dim2, "x cell centers", 
			"(?)");
		save_vector_1d(geo_group, bkg.get_y(0), "y", dim3, "y cell centers", 
			"(?)");
		save_vector_1d(geo_group, bkg.get_z(0), "z", dim4, "z cell centers", 
			"(?)");

		// Grid edges - x, y, z
		// We don't actually know what the units will be, since it depends
		// on the computational coordinates used.
		save_vector_1d(geo_group, bkg.get_grid_x(0), "grid_x", grid_dim2, 
			"x grid edges", "(?)");
		save_vector_1d(geo_group, bkg.get_grid_y(0), "grid_y", grid_dim3, 
			"y grid edges", "(?)");
		save_vector_1d(geo_group, bkg.get_grid_z(0), "grid_z", grid_dim4, 
			"z grid edges", "(?)");

		// Cell centers in physical space - X, Y, Z
		// Note dims are dim2, dim3 and dim4
		save_vector_3d(geo_group, bkg.get_X(), "X", dim2, dim3, dim4, 
			"X cell centers", "(m)");
		save_vector_3d(geo_group, bkg.get_Y(), "Y", dim2, dim3, dim4, 
			"Y cell centers", "(m)");
		save_vector_3d(geo_group, bkg.get_Z(), "Z", dim2, dim3, dim4, 
			"Z cell centers", "(m)");

		// Grid edges in physical space - X, Y, Z
		// Note dims are the grid dims, one longer than dim2, dim3 and dim4
		save_vector_3d(geo_group, bkg.get_grid_X(), "grid_X", grid_dim2, 
			grid_dim3, grid_dim4, "X grid edges", "(m)");
		save_vector_3d(geo_group, bkg.get_grid_Y(), "grid_Y", grid_dim2, 
			grid_dim3, grid_dim4, "Y grid edges", "(m)");
		save_vector_3d(geo_group, bkg.get_grid_Z(), "grid_Z", grid_dim2, 
			grid_dim3, grid_dim4, "Z grid edges", "(m)");

		// Jacobian
		save_vector_3d(geo_group, bkg.get_J(), "J", dim2, 
			dim3, dim4, "Jacobian", "()");

		// Toroidal angle, continuous over the grid (Gkeyll only)
		save_vector_3d(geo_group, bkg.get_tor_angle(), "tor_angle", dim2,
			dim3, dim4, "toroidal angle of each point, continuous over the "
			"grid", "(rad)");

		// Metric coefficients
		save_vector_3d(geo_group, bkg.get_gij_00(), "gij_00", dim2, 
			dim3, dim4, "metric coefficient (00)", "(?)");
		save_vector_3d(geo_group, bkg.get_gij_01(), "gij_01", dim2, 
			dim3, dim4, "metric coefficient (01)", "(?)");
		save_vector_3d(geo_group, bkg.get_gij_02(), "gij_02", dim2, 
			dim3, dim4, "metric coefficient (02)", "(?)");
		save_vector_3d(geo_group, bkg.get_gij_11(), "gij_11", dim2, 
			dim3, dim4, "metric coefficient (11)", "(?)");
		save_vector_3d(geo_group, bkg.get_gij_12(), "gij_12", dim2, 
			dim3, dim4, "metric coefficient (12)", "(?)");
		save_vector_3d(geo_group, bkg.get_gij_22(), "gij_22", dim2, 
			dim3, dim4, "metric coefficient (22)", "(?)");

		// Tangent basis vector components
		save_vector_3d(geo_group, bkg.get_dXdx(), "dXdx", dim2, 
			dim3, dim4, "tangent basis vector (dX/dx)", "(?)");
		save_vector_3d(geo_group, bkg.get_dYdx(), "dYdx", dim2, 
			dim3, dim4, "tangent basis vector (dY/dx)", "(?)");
		save_vector_3d(geo_group, bkg.get_dZdx(), "dZdx", dim2, 
			dim3, dim4, "tangent basis vector (dZ/dx)", "(?)");
		save_vector_3d(geo_group, bkg.get_dXdy(), "dXdy", dim2, 
			dim3, dim4, "tangent basis vector (dX/dy)", "(?)");
		save_vector_3d(geo_group, bkg.get_dYdy(), "dYdy", dim2, 
			dim3, dim4, "tangent basis vector (dY/dy)", "(?)");
		save_vector_3d(geo_group, bkg.get_dZdy(), "dZdy", dim2, 
			dim3, dim4, "tangent basis vector (dZ/dy)", "(?)");
		save_vector_3d(geo_group, bkg.get_dXdz(), "dXdz", dim2, 
			dim3, dim4, "tangent basis vector (dX/dz)", "(?)");
		save_vector_3d(geo_group, bkg.get_dYdz(), "dYdz", dim2, 
			dim3, dim4, "tangent basis vector (dY/dz)", "(?)");
		save_vector_3d(geo_group, bkg.get_dZdz(), "dZdz", dim2, 
			dim3, dim4, "tangent basis vector (dZ/dz)", "(?)");

		// Reciprocal basis vector components
		save_vector_3d(geo_group, bkg.get_dxdX(), "dxdX", dim2, 
			dim3, dim4, "reciprocal basis vector (dx/dX)", "(?)");
		save_vector_3d(geo_group, bkg.get_dxdY(), "dxdY", dim2, 
			dim3, dim4, "reciprocal basis vector (dx/dY)", "(?)");
		save_vector_3d(geo_group, bkg.get_dxdZ(), "dxdZ", dim2, 
			dim3, dim4, "reciprocal basis vector (dx/dZ)", "(?)");
		save_vector_3d(geo_group, bkg.get_dydX(), "dydX", dim2, 
			dim3, dim4, "reciprocal basis vector (dy/dX)", "(?)");
		save_vector_3d(geo_group, bkg.get_dydY(), "dydY", dim2, 
			dim3, dim4, "reciprocal basis vector (dy/dY)", "(?)");
		save_vector_3d(geo_group, bkg.get_dydZ(), "dydZ", dim2, 
			dim3, dim4, "reciprocal basis vector (dy/dZ)", "(?)");
		save_vector_3d(geo_group, bkg.get_dzdX(), "dzdX", dim2, 
			dim3, dim4, "reciprocal basis vector (dz/dX)", "(?)");
		save_vector_3d(geo_group, bkg.get_dzdY(), "dzdY", dim2, 
			dim3, dim4, "reciprocal basis vector (dz/dY)", "(?)");
		save_vector_3d(geo_group, bkg.get_dzdZ(), "dzdZ", dim2, 
			dim3, dim4, "reciprocal basis vector (dz/dZ)", "(?)");

		// Duals of the magnetic field
		save_vector_3d(geo_group, bkg.get_b_x(), "b_x", dim2, 
			dim3, dim4, "dual basis magnetic vector (x)", "(?)");
		save_vector_3d(geo_group, bkg.get_b_y(), "b_y", dim2, 
			dim3, dim4, "dual basis magnetic vector (y)", "(?)");
		save_vector_3d(geo_group, bkg.get_b_z(), "b_z", dim2, 
			dim3, dim4, "dual basis magnetic vector (z)", "(?)");
	}

	/**
	* Saves the background plasma into the "background" group.
	*
	* This is the density, temperatures, parallel heat fluxes (if any),
	* plasma potential, electric field, ion flow, magnetic field and its
	* gradient, all with dimensions (time, x, y, z). The electric field gradient is only saved if it was
	* calculated (calc_grad_elec).
	*
	* @param nc_file File to save into. The time, x, y and z dimensions
	*        must already exist.
	* @param opts Simulation options, used for calc_grad_elec.
	* @param bkg Background plasma to save.
	*/
	void save_background(const netCDF::NcFile& nc_file, 
		const Options::Options& opts, const Background::Background& bkg)
	{
		// Create group to organize things into and access dimensions
		netCDF::NcGroup bkg_group {nc_file.addGroup("background")};
		netCDF::NcDim dim1 {nc_file.getDim("time")};
		netCDF::NcDim dim2 {nc_file.getDim("x")};
		netCDF::NcDim dim3 {nc_file.getDim("y")};
		netCDF::NcDim dim4 {nc_file.getDim("z")};

		// Electron density
		save_vector_4d(bkg_group, bkg.get_ne(), "ne", 
			dim1, dim2, dim3, dim4, "electron density", "(m-3)");

		// Electron temperature
		save_vector_4d(bkg_group, bkg.get_te(), "Te", 
			dim1, dim2, dim3, dim4, "electron temperature", "(eV)");

		// Ion temperature
		save_vector_4d(bkg_group, bkg.get_ti(), "Ti",
			dim1, dim2, dim3, dim4, "ion temperature", "(eV)");

		// Parallel conductive heat fluxes, for the thermal force (skipped
		// when the background has none)
		save_vector_4d(bkg_group, bkg.get_q_par_i(), "q_par_i", dim1, dim2,
			dim3, dim4, "ion parallel conductive heat flux, positive along "
			"B", "(W/m2)");
		save_vector_4d(bkg_group, bkg.get_q_par_e(), "q_par_e", dim1, dim2,
			dim3, dim4, "electron parallel conductive heat flux, positive "
			"along B", "(W/m2)");

		// Plasma potential
		save_vector_4d(bkg_group, bkg.get_vp(), "Vp", 
			dim1, dim2, dim3, dim4, "plasma potential", "(V)");

		// Electric field
		save_vector_4d(bkg_group, bkg.get_eX(), "E_X", 
			dim1, dim2, dim3, dim4, "electric field (X)", "(V/m)");
		save_vector_4d(bkg_group, bkg.get_eY(), "E_Y", 
			dim1, dim2, dim3, dim4, "electric field (Y)", "(V/m)");
		save_vector_4d(bkg_group, bkg.get_eZ(), "E_Z", 
			dim1, dim2, dim3, dim4, "electric field (Z)", "(V/m)");
		save_vector_4d(bkg_group, bkg.get_epar(), "E_par",
			dim1, dim2, dim3, dim4, "parallel electric field b . E, kept "
			"on its own (Gkeyll only)", "(V/m)");

		// Background (ion) flow
		save_vector_4d(bkg_group, bkg.get_uX(), "Ui_X", 
			dim1, dim2, dim3, dim4, "background flow (X)", "(m/s)");
		save_vector_4d(bkg_group, bkg.get_uY(), "Ui_Y", 
			dim1, dim2, dim3, dim4, "background flow (Y)", "(m/s)");
		save_vector_4d(bkg_group, bkg.get_uZ(), "Ui_Z", 
			dim1, dim2, dim3, dim4, "background flow (Z)", "(m/s)");

		// Magnetic field
		save_vector_4d(bkg_group, bkg.get_bX(), "B_X", 
			dim1, dim2, dim3, dim4, "magnetic field (X)", "(T)");
		save_vector_4d(bkg_group, bkg.get_bY(), "B_Y", 
			dim1, dim2, dim3, dim4, "magnetic field (Y)", "(T)");
		save_vector_4d(bkg_group, bkg.get_bZ(), "B_Z", 
			dim1, dim2, dim3, dim4, "magnetic field (Z)", "(T)");
		save_vector_4d(bkg_group, bkg.get_bR(), "B_R", 
			dim1, dim2, dim3, dim4, "magnetic field (R)", "(T)");

		// Magnetic field gradient
		save_vector_4d(bkg_group, bkg.get_gradbX(), "dBdX", 
			dim1, dim2, dim3, dim4, "magnetic field gradient (X)", "(T/m)");
		save_vector_4d(bkg_group, bkg.get_gradbY(), "dBdY", 
			dim1, dim2, dim3, dim4, "magnetic field gradient (Y)", "(T/m)");
		save_vector_4d(bkg_group, bkg.get_gradbZ(), "dBdZ", 
			dim1, dim2, dim3, dim4, "magnetic field gradient (Z)", "(T/m)");

		// Electric field gradient
		if (opts.calc_grad_elec_int() == 1)
		{
			save_vector_4d(bkg_group, bkg.get_gradeX(), "dEdX", dim1, dim2, 
				dim3, dim4, "electric field gradient (X)", "(V/m2)");
			save_vector_4d(bkg_group, bkg.get_gradeY(), "dEdY", dim1, dim2, 
				dim3, dim4, "electric field gradient (Y)", "(V/m2)");
			save_vector_4d(bkg_group, bkg.get_gradeZ(), "dEdZ", dim1, dim2, 
				dim3, dim4, "electric field gradient (Z)", "(V/m2)");
		}

	}

	/**
	* Saves the impurity results into the "output" group.
	*
	* This is the impurity counts and density, the average Cartesian and
	* computational velocities, the average charge and the average Nanbu
	* collisionality s, all with dimensions (time, x, y, z). The particle
	* track is saved too if save_track is on.
	*
	* @param nc_file File to save into. The time, x, y, z and track
	*        dimensions must already exist.
	* @param opts Simulation options, used for save_track.
	* @param bkg Background plasma. Currently unused.
	* @param imp_stats Impurity statistics to save.
	*/
	void save_output(const netCDF::NcFile& nc_file, 
		const Options::Options& opts, const Background::Background& bkg,
		Impurity::Statistics& imp_stats)
	{
		// Create group to organize things into and access dimensions
		netCDF::NcGroup out_group {nc_file.addGroup("output")};
		netCDF::NcDim dim1 {nc_file.getDim("time")};
		netCDF::NcDim dim2 {nc_file.getDim("x")};
		netCDF::NcDim dim3 {nc_file.getDim("y")};
		netCDF::NcDim dim4 {nc_file.getDim("z")};

		// Impurity counts
		save_vector_4d(out_group, imp_stats.get_counts(), "Nz", 
			dim1, dim2, dim3, dim4, "impurity counts", "");

		// Impurity density
		save_vector_4d(out_group, imp_stats.get_density(), "nz", 
			dim1, dim2, dim3, dim4, "impurity density", "(m-3)");

		// Impurity average X velocity in physical space
		save_vector_4d(out_group, imp_stats.get_vX(), "v_X", 
			dim1, dim2, dim3, dim4, "average impurity X velocity", "(m/s)");

		// Impurity average Y velocity in physical space
		save_vector_4d(out_group, imp_stats.get_vY(), "v_Y", 
			dim1, dim2, dim3, dim4, "average impurity Y velocity", "(m/s)");

		// Impurity average Z velocity in physical space
		save_vector_4d(out_group, imp_stats.get_vZ(), "v_Z", 
			dim1, dim2, dim3, dim4, "average impurity Z velocity", "(m/s)");

		// Impurity average x velocity in computational space
		save_vector_4d(out_group, imp_stats.get_vx(), "v_x", 
			dim1, dim2, dim3, dim4, "average impurity x velocity", "(?/s)");
			
		// Impurity average y velocity in computational space
		save_vector_4d(out_group, imp_stats.get_vy(), "v_y", 
			dim1, dim2, dim3, dim4, "average impurity y velocity", "(?/s)");

		// Impurity average z velocity in computational space
		save_vector_4d(out_group, imp_stats.get_vz(), "v_z", 
			dim1, dim2, dim3, dim4, "average impurity z velocity", "(?/s)");

		// Impurity charge
		save_vector_4d(out_group, imp_stats.get_charge(), "qz", 
			dim1, dim2, dim3, dim4, "average impurity charge", "()");

		// Nanbu impurity-ion collisionality strength factor
		save_vector_4d(out_group, imp_stats.get_s(), "nanbu_s", 
			dim1, dim2, dim3, dim4, "average Nanbu imp-ion collisionality strength", 
			"()");

		// Impurity track
		if (opts.save_track_int() == 1)
		{
			netCDF::NcDim track_dim {nc_file.getDim("track")};
			save_vector_1d(out_group, imp_stats.get_track_t(), "track_t", 
				track_dim, "t particle track", "(?)");
			save_vector_1d(out_group, imp_stats.get_track_x(), "track_x", 
				track_dim, "x particle track", "(?)");
			save_vector_1d(out_group, imp_stats.get_track_y(), "track_y", 
				track_dim, "y particle track", "(?)");
			save_vector_1d(out_group, imp_stats.get_track_z(), "track_z", 
				track_dim, "z particle track", "(?)");
			save_vector_1d(out_group, imp_stats.get_track_vx(), "track_vx", 
				track_dim, "x particle track velocity", "(?)");
			save_vector_1d(out_group, imp_stats.get_track_vy(), "track_vy", 
				track_dim, "y particle track velocity", "(?)");
			save_vector_1d(out_group, imp_stats.get_track_vz(), "track_vz", 
				track_dim, "z particle track velocity", "(?)");
		}
	}

	/**
	* Returns the netCDF type matching T: double, float or int.
	*
	* @tparam T C++ type of the values.
	* @return netCDF type.
	*/
	template <typename T>
	netCDF::NcType nc_type()
	{
		if constexpr (std::is_same_v<T, double>) return netCDF::ncDouble;
		else if constexpr (std::is_same_v<T, float>) return netCDF::ncFloat;
		else
		{
			static_assert(std::is_same_v<T, int>, "nc_type only handles "
				"double, float and int.");
			return netCDF::ncInt;
		}
	}

	/**
	* Saves one zone of a ZonedVector as a variable in nc_group.
	*
	* Only the zone's interior cells are saved, without ghost cells, as
	* (dim1, nx, ny, nz) flattened in C order. dims must match that shape,
	* without dim1 if it's 1 (e.g., geometry). An empty vector (data the
	* background doesn't have) is skipped without a warning.
	*
	* @tparam T Type of the values: double, float or int.
	* @param nc_group Group to save into.
	* @param vec Values to save.
	* @param zone Zone to save.
	* @param var_name Name of the variable.
	* @param dims Dimensions of the variable.
	* @param description Description attribute.
	* @param units Units attribute.
	*/
	template <typename T>
	void save_zone_var(const netCDF::NcGroup& nc_group,
		const Vectors::ZonedVector<T>& vec, const int zone,
		const std::string& var_name, const std::vector<netCDF::NcDim>& dims,
		const std::string& description, const std::string& units)
	{
		if (vec.get_data().empty()) return;

		std::vector<T> data {};
		data.reserve(static_cast<std::size_t>(vec.get_dim1())
			* vec.get_nx(zone) * vec.get_ny(zone) * vec.get_nz(zone));
		for (int t {}; t < vec.get_dim1(); ++t)
		for (int i {}; i < vec.get_nx(zone); ++i)
		for (int j {}; j < vec.get_ny(zone); ++j)
		for (int k {}; k < vec.get_nz(zone); ++k)
		{
			data.push_back(vec(zone, t, i, j, k));
		}

		netCDF::NcVar var {nc_group.addVar(var_name, nc_type<T>(), dims)};
		var.putVar(data.data());
		var.putAtt("description", description);
		var.putAtt("units", units);
	}

	/// A background or statistics array to save, with its name, description
	/// and units in the file
	struct ZoneVar
	{
		const Vectors::ZonedVector<double>* vec;
		std::string name;
		std::string description;
		std::string units;
	};

	/**
	* Saves the zones of a background with more than one zone.
	*
	* A zones group holds nx, ny and nz (the number of cells in each zone)
	* and faces, what is across each face of each zone (rows xmin, xmax,
	* ymin, ymax, zmin, zmax): a zone number from 1, matching the zone
	* groups (the zone itself means periodic), -1 for an absorbing face, -2
	* for a core face or -4 for a wall face.
	*
	* Then each zone gets a group zone1, zone2, ... with its own x, y, z and
	* grid x, grid y and grid z dimensions, and geometry, background and
	* output subgroups with the same variables as a single-zone file, for
	* the zone's interior cells. The geometry also has the wall mask chi, if
	* the background has one, and the cell corners in the first toroidal
	* plane as R_corners and Z_corners (m), for plotting. Data the background
	* doesn't have (e.g., the metric coefficients of a SOLEDGE3X background)
	* is left out.
	*
	* @param nc_file File to save into. The time dimension must already
	*        exist.
	* @param opts Simulation options, used for calc_grad_elec.
	* @param bkg Background plasma to save.
	* @param imp_stats Impurity statistics to save.
	*/
	void save_zones(const netCDF::NcFile& nc_file,
		const Options::Options& opts, const Background::Background& bkg,
		Impurity::Statistics& imp_stats)
	{
		const Zones::Zones& zones {bkg.get_zones()};
		const int nzones {zones.get_nzones()};
		const netCDF::NcDim dim_time {nc_file.getDim("time")};

		// Zone table
		netCDF::NcGroup zones_group {nc_file.addGroup("zones")};
		const netCDF::NcDim dim_zone {zones_group.addDim("zone", nzones)};
		const netCDF::NcDim dim_face {zones_group.addDim("face",
			Zones::num_faces)};
		save_vector_1d(zones_group, zones.get_nx_all(), "nx", dim_zone,
			"number of x cells in each zone", "");
		save_vector_1d(zones_group, zones.get_ny_all(), "ny", dim_zone,
			"number of y cells in each zone", "");
		save_vector_1d(zones_group, zones.get_nz_all(), "nz", dim_zone,
			"number of z cells in each zone", "");
		std::vector<int> faces {};
		for (int f {}; f < Zones::num_faces; ++f)
		for (int zone {}; zone < nzones; ++zone)
		{
			const int code {zones.get_face(zone,
				static_cast<Zones::Face>(f))};
			faces.push_back(code >= 0 ? code + 1 : code);
		}
		netCDF::NcVar faces_var {zones_group.addVar("faces", netCDF::ncInt,
			{dim_face, dim_zone})};
		faces_var.putVar(faces.data());
		faces_var.putAtt("description", "what is across each face (rows "
			"xmin, xmax, ymin, ymax, zmin, zmax) of each zone: a zone number "
			"from 1 (the zone itself is periodic), -1 absorbing, -2 core, -4 "
			"wall or -5 lcfs (periodic inside lcfs_x, absorbing outside)");

		// Geometry arrays at the cell centers
		const std::vector<ZoneVar> geometry {
			{&bkg.get_X(), "X", "X cell centers", "(m)"},
			{&bkg.get_Y(), "Y", "Y cell centers", "(m)"},
			{&bkg.get_Z(), "Z", "Z cell centers", "(m)"},
			{&bkg.get_J(), "J", "Jacobian", "()"},
			{&bkg.get_tor_angle(), "tor_angle", "toroidal angle of each "
				"point, continuous over the grid (Gkeyll only)", "(rad)"},
			{&bkg.get_gij_00(), "gij_00", "metric coefficient (00)", "(?)"},
			{&bkg.get_gij_01(), "gij_01", "metric coefficient (01)", "(?)"},
			{&bkg.get_gij_02(), "gij_02", "metric coefficient (02)", "(?)"},
			{&bkg.get_gij_11(), "gij_11", "metric coefficient (11)", "(?)"},
			{&bkg.get_gij_12(), "gij_12", "metric coefficient (12)", "(?)"},
			{&bkg.get_gij_22(), "gij_22", "metric coefficient (22)", "(?)"},
			{&bkg.get_dXdx(), "dXdx", "tangent basis vector (dX/dx)", "(?)"},
			{&bkg.get_dYdx(), "dYdx", "tangent basis vector (dY/dx)", "(?)"},
			{&bkg.get_dZdx(), "dZdx", "tangent basis vector (dZ/dx)", "(?)"},
			{&bkg.get_dXdy(), "dXdy", "tangent basis vector (dX/dy)", "(?)"},
			{&bkg.get_dYdy(), "dYdy", "tangent basis vector (dY/dy)", "(?)"},
			{&bkg.get_dZdy(), "dZdy", "tangent basis vector (dZ/dy)", "(?)"},
			{&bkg.get_dXdz(), "dXdz", "tangent basis vector (dX/dz)", "(?)"},
			{&bkg.get_dYdz(), "dYdz", "tangent basis vector (dY/dz)", "(?)"},
			{&bkg.get_dZdz(), "dZdz", "tangent basis vector (dZ/dz)", "(?)"},
			{&bkg.get_dxdX(), "dxdX", "reciprocal basis vector (dx/dX)",
				"(?)"},
			{&bkg.get_dxdY(), "dxdY", "reciprocal basis vector (dx/dY)",
				"(?)"},
			{&bkg.get_dxdZ(), "dxdZ", "reciprocal basis vector (dx/dZ)",
				"(?)"},
			{&bkg.get_dydX(), "dydX", "reciprocal basis vector (dy/dX)",
				"(?)"},
			{&bkg.get_dydY(), "dydY", "reciprocal basis vector (dy/dY)",
				"(?)"},
			{&bkg.get_dydZ(), "dydZ", "reciprocal basis vector (dy/dZ)",
				"(?)"},
			{&bkg.get_dzdX(), "dzdX", "reciprocal basis vector (dz/dX)",
				"(?)"},
			{&bkg.get_dzdY(), "dzdY", "reciprocal basis vector (dz/dY)",
				"(?)"},
			{&bkg.get_dzdZ(), "dzdZ", "reciprocal basis vector (dz/dZ)",
				"(?)"},
			{&bkg.get_b_x(), "b_x", "dual basis magnetic vector (x)", "(?)"},
			{&bkg.get_b_y(), "b_y", "dual basis magnetic vector (y)", "(?)"},
			{&bkg.get_b_z(), "b_z", "dual basis magnetic vector (z)", "(?)"},
			{&bkg.get_chi(), "chi", "wall mask (1 inside the wall)", "()"}};

		std::vector<ZoneVar> background {
			{&bkg.get_ne(), "ne", "electron density", "(m-3)"},
			{&bkg.get_te(), "Te", "electron temperature", "(eV)"},
			{&bkg.get_ti(), "Ti", "ion temperature", "(eV)"},
			{&bkg.get_q_par_i(), "q_par_i", "ion parallel conductive heat "
				"flux, positive along B (empty if the background has none)",
				"(W/m2)"},
			{&bkg.get_q_par_e(), "q_par_e", "electron parallel conductive "
				"heat flux, positive along B (empty if the background has "
				"none)", "(W/m2)"},
			{&bkg.get_vp(), "Vp", "plasma potential", "(V)"},
			{&bkg.get_eX(), "E_X", "electric field (X)", "(V/m)"},
			{&bkg.get_eY(), "E_Y", "electric field (Y)", "(V/m)"},
			{&bkg.get_eZ(), "E_Z", "electric field (Z)", "(V/m)"},
			{&bkg.get_epar(), "E_par", "parallel electric field b . E, "
				"kept on its own (Gkeyll only)", "(V/m)"},
			{&bkg.get_uX(), "Ui_X", "background flow (X)", "(m/s)"},
			{&bkg.get_uY(), "Ui_Y", "background flow (Y)", "(m/s)"},
			{&bkg.get_uZ(), "Ui_Z", "background flow (Z)", "(m/s)"},
			{&bkg.get_bX(), "B_X", "magnetic field (X)", "(T)"},
			{&bkg.get_bY(), "B_Y", "magnetic field (Y)", "(T)"},
			{&bkg.get_bZ(), "B_Z", "magnetic field (Z)", "(T)"},
			{&bkg.get_bR(), "B_R", "magnetic field (R)", "(T)"},
			{&bkg.get_gradbX(), "dBdX", "magnetic field gradient (X)",
				"(T/m)"},
			{&bkg.get_gradbY(), "dBdY", "magnetic field gradient (Y)",
				"(T/m)"},
			{&bkg.get_gradbZ(), "dBdZ", "magnetic field gradient (Z)",
				"(T/m)"}};
		if (opts.calc_grad_elec_int() == 1)
		{
			background.push_back({&bkg.get_gradeX(), "dEdX",
				"electric field gradient (X)", "(V/m2)"});
			background.push_back({&bkg.get_gradeY(), "dEdY",
				"electric field gradient (Y)", "(V/m2)"});
			background.push_back({&bkg.get_gradeZ(), "dEdZ",
				"electric field gradient (Z)", "(V/m2)"});
		}

		const std::vector<ZoneVar> output {
			{&imp_stats.get_density(), "nz", "impurity density", "(m-3)"},
			{&imp_stats.get_vX(), "v_X", "average impurity X velocity",
				"(m/s)"},
			{&imp_stats.get_vY(), "v_Y", "average impurity Y velocity",
				"(m/s)"},
			{&imp_stats.get_vZ(), "v_Z", "average impurity Z velocity",
				"(m/s)"},
			{&imp_stats.get_vx(), "v_x", "average impurity x velocity",
				"(?/s)"},
			{&imp_stats.get_vy(), "v_y", "average impurity y velocity",
				"(?/s)"},
			{&imp_stats.get_vz(), "v_z", "average impurity z velocity",
				"(?/s)"},
			{&imp_stats.get_charge(), "qz", "average impurity charge", "()"},
			{&imp_stats.get_s(), "nanbu_s",
				"average Nanbu imp-ion collisionality strength", "()"}};

		for (int zone {}; zone < nzones; ++zone)
		{
			netCDF::NcGroup zone_group {nc_file.addGroup("zone"
				+ std::to_string(zone + 1))};
			const netCDF::NcDim dx {zone_group.addDim("x",
				zones.get_nx(zone))};
			const netCDF::NcDim dy {zone_group.addDim("y",
				zones.get_ny(zone))};
			const netCDF::NcDim dz {zone_group.addDim("z",
				zones.get_nz(zone))};
			const netCDF::NcDim gdx {zone_group.addDim("grid x",
				zones.get_nx(zone) + 1)};
			const netCDF::NcDim gdy {zone_group.addDim("grid y",
				zones.get_ny(zone) + 1)};
			const netCDF::NcDim gdz {zone_group.addDim("grid z",
				zones.get_nz(zone) + 1)};

			// Geometry
			netCDF::NcGroup geo {zone_group.addGroup("geometry")};
			save_vector_1d(geo, zones.get_x(zone), "x", dx,
				"x cell centers", "(?)");
			save_vector_1d(geo, zones.get_y(zone), "y", dy,
				"y cell centers", "(?)");
			save_vector_1d(geo, zones.get_z(zone), "z", dz,
				"z cell centers", "(?)");
			save_vector_1d(geo, zones.get_grid_x(zone), "grid_x", gdx,
				"x grid edges", "(?)");
			save_vector_1d(geo, zones.get_grid_y(zone), "grid_y", gdy,
				"y grid edges", "(?)");
			save_vector_1d(geo, zones.get_grid_z(zone), "grid_z", gdz,
				"z grid edges", "(?)");
			for (const auto& v : geometry)
			{
				save_zone_var(geo, *v.vec, zone, v.name, {dx, dy, dz},
					v.description, v.units);
			}
			save_zone_var(geo, bkg.get_grid_X(), zone, "grid_X",
				{gdx, gdy, gdz}, "X grid edges", "(m)");
			save_zone_var(geo, bkg.get_grid_Y(), zone, "grid_Y",
				{gdx, gdy, gdz}, "Y grid edges", "(m)");
			save_zone_var(geo, bkg.get_grid_Z(), zone, "grid_Z",
				{gdx, gdy, gdz}, "Z grid edges", "(m)");

			// Poloidal cell corners in the first toroidal plane
			const auto& grid_X {bkg.get_grid_X()};
			if (!grid_X.get_data().empty())
			{
				std::vector<double> R {}, Z {};
				for (int i {}; i <= zones.get_nx(zone); ++i)
				for (int j {}; j <= zones.get_ny(zone); ++j)
				{
					R.push_back(std::hypot(grid_X(zone, i, j, 0),
						bkg.get_grid_Y()(zone, i, j, 0)));
					Z.push_back(bkg.get_grid_Z()(zone, i, j, 0));
				}
				netCDF::NcVar R_var {geo.addVar("R_corners",
					netCDF::ncDouble, {gdx, gdy})};
				R_var.putVar(R.data());
				R_var.putAtt("description", "R of the cell corners");
				R_var.putAtt("units", "(m)");
				netCDF::NcVar Z_var {geo.addVar("Z_corners",
					netCDF::ncDouble, {gdx, gdy})};
				Z_var.putVar(Z.data());
				Z_var.putAtt("description", "Z of the cell corners");
				Z_var.putAtt("units", "(m)");
			}

			// Background
			netCDF::NcGroup bkg_group {zone_group.addGroup("background")};
			for (const auto& v : background)
			{
				save_zone_var(bkg_group, *v.vec, zone, v.name,
					{dim_time, dx, dy, dz}, v.description, v.units);
			}

			// Output
			netCDF::NcGroup out_group {zone_group.addGroup("output")};
			save_zone_var(out_group, imp_stats.get_counts(), zone, "Nz",
				{dim_time, dx, dy, dz}, "impurity counts", "");
			for (const auto& v : output)
			{
				save_zone_var(out_group, *v.vec, zone, v.name,
					{dim_time, dx, dy, dz}, v.description, v.units);
			}
		}
	}

	/**
	* Saves the wall regions (sput_wall_regions) in a group of their own,
	* wall_regions, under the sputtering group, so the regions can be
	* drawn without the file they came from. The polygons' vertices are
	* all in one pair of arrays (R, Z), region r's being num_vertices[r]
	* of them from first_vertex[r] on (from 0).
	*
	* @param parent The sputtering group.
	* @param regions The wall regions.
	*/
	void save_wall_regions(const netCDF::NcGroup& parent,
		const WallRegions::Regions& regions)
	{
		netCDF::NcGroup group {parent.addGroup("wall_regions")};
		const auto& list {regions.regions()};
		group.putAtt("sput_wall_regions", regions.path());
		group.putAtt("outside", netCDF::ncDouble, regions.outside());
		group.putAtt("outside_description", "coverage outside every "
			"region");

		std::vector<const char*> names {};
		std::vector<double> coverage {}, phi_lo {}, phi_hi {}, R {}, Z {};
		std::vector<int> has_phi {}, first {}, num {};
		for (const WallRegions::Region& r : list)
		{
			names.push_back(r.name.c_str());
			coverage.push_back(r.coverage);
			has_phi.push_back(r.has_phi ? 1 : 0);
			phi_lo.push_back(r.phi_lo);
			phi_hi.push_back(r.phi_hi);
			first.push_back(static_cast<int>(R.size()));
			num.push_back(static_cast<int>(r.R.size()));
			R.insert(R.end(), r.R.begin(), r.R.end());
			Z.insert(Z.end(), r.Z.begin(), r.Z.end());
		}
		const netCDF::NcDim dim_region {group.addDim("region", list.size())};
		const netCDF::NcDim dim_vertex {group.addDim("vertex", R.size())};
		netCDF::NcVar name_var {group.addVar("name", netCDF::ncString,
			dim_region)};
		name_var.putVar(names.data());
		name_var.putAtt("description", "name of the region");
		save_vector_1d(group, coverage, "coverage", dim_region, "share of "
			"the wall in the region made of the impurity", "");
		save_vector_1d(group, has_phi, "has_phi", dim_region, "1 if the "
			"region has a toroidal range, else it covers every angle", "");
		save_vector_1d(group, phi_lo, "phi_lo", dim_region, "start of the "
			"toroidal range, as given: degrees, or Z in m on a Cartesian "
			"zone (with has_phi)", "");
		save_vector_1d(group, phi_hi, "phi_hi", dim_region, "end of the "
			"toroidal range (with has_phi)", "");
		save_vector_1d(group, first, "first_vertex", dim_region, "index of "
			"the region's first vertex in R and Z (from 0)", "");
		save_vector_1d(group, num, "num_vertices", dim_region, "number of "
			"vertices of the region's polygon, the first not repeated at "
			"the end", "");
		save_vector_1d(group, R, "R", dim_vertex, "R of the polygons' "
			"vertices (X on a Cartesian zone)", "(m)");
		save_vector_1d(group, Z, "Z", dim_vertex, "Z of the polygons' "
			"vertices (Y on a Cartesian zone)", "(m)");
	}

	/**
	* Saves the sputtered source in a sputtering group.
	*
	* The group has an element dimension, one per surface element (see
	* Sputtering::Surface), and uses the file's time dimension. Per element:
	* where it is (zone, numbered from 1, the plasma cell's i, j and k, and
	* which face of it is on the wall, 0 to 5 for xmin, xmax, ymin, ymax,
	* zmin, zmax), its face's corners and middle in (R, Z), its range of
	* phi, its normal into the plasma, its area and its face's area, how far
	* it is from the wall outline, and whether it fell back to its face's
	* own normal. Per time frame and element: the ion flux onto the wall and
	* its parallel and E x B parts, the mean impact energy, the effective
	* yield and the sputtered rate. Per time frame: the total rate. Per
	* element, the sputtered rate averaged over the run (source_mean).
	*
	* Per projectile (the background ions first, then the sput_proj_*
	* impurities): what it is, its sputtered rate averaged over the run and
	* the mean charge of its ions weighted by what they sputter, its
	* charge fractions over the wall, and per time frame and element its
	* effective yield (per ion of its own), mean charge and sputtered rate.
	* With the sheath model, its ions' impact energy and angle histograms.
	*
	* With a deposition, also where the atoms landed back on the wall: the
	* rate onto each element (redeposited) and the net erosion
	* (source_mean - redeposited), and the time since birth and charge of
	* the redeposited atoms, as histograms of atoms/s.
	*
	* @param nc_file File to save into. The time dimension must already
	*        exist.
	* @param source The sputtered source.
	* @param opts Simulation options, for the table file and settings saved
	*        as attributes.
	* @param deposition Where the atoms landed, or nullptr.
	* @param fates What happened to the particles (counts of particles,
	*        not weighted), saved as fates_* attributes, or nullptr.
	*/
	void save_sputtering(const netCDF::NcFile& nc_file,
		const Sputtering::Source& source, const Options::Options& opts,
		const Sputtering::Deposition* deposition,
		const Boundary::Fates* fates)
	{
		netCDF::NcGroup group {nc_file.addGroup("sputtering")};
		const netCDF::NcDim dim_time {nc_file.getDim("time")};
		const std::size_t n {source.size()};
		const netCDF::NcDim dim_elem {group.addDim("element", n)};
		const auto& elements {source.surface().elements()};

		group.putAtt("sput_table_file", opts.sput_table_file());
		group.putAtt("sput_flux_opt", opts.sput_flux_opt());
		group.putAtt("sput_bohm_floor", opts.sput_bohm_floor());
		group.putAtt("sput_angle_val", netCDF::ncDouble,
			opts.sput_angle_val());
		group.putAtt("source_rate", netCDF::ncDouble, source.source_rate());
		group.putAtt("source_rate_description", "total rate atoms are "
			"sputtered off the wall, averaged over the frames' time windows "
			"(atoms/s). Each particle stands for source_rate / imp_num.");

		// What happened to the particles, as counts of particles
		if (fates != nullptr)
		{
			const std::vector<std::pair<std::string, long long>> counts {
				{"fates_crossings", fates->crossings},
				{"fates_absorbed", fates->absorbed},
				{"fates_wall_face", fates->wall},
				{"fates_chi", fates->chi},
				{"fates_core", fates->core},
				{"fates_time_end", fates->time_end},
				{"fates_runaway", fates->runaway},
				{"fates_max_time", fates->max_time},
				{"fates_self_sputtered", fates->self_sputtered}};
			for (const auto& [name, count] : counts)
				group.putAtt(name, netCDF::ncInt64, count);
		}

		// Per element
		auto ints = [&](auto get)
		{
			std::vector<int> v(n);
			for (std::size_t e {}; e < n; ++e) v[e] = get(elements[e]);
			return v;
		};
		auto doubles = [&](auto get)
		{
			std::vector<double> v(n);
			for (std::size_t e {}; e < n; ++e) v[e] = get(elements[e]);
			return v;
		};
		using E = Sputtering::SurfaceElement;
		save_vector_1d(group, ints([](const E& e) {return e.zone + 1;}),
			"zone", dim_elem, "zone of the plasma cell (from 1)", "");
		save_vector_1d(group, ints([](const E& e) {return e.i;}), "i",
			dim_elem, "x index of the plasma cell", "");
		save_vector_1d(group, ints([](const E& e) {return e.j;}), "j",
			dim_elem, "y index of the plasma cell", "");
		save_vector_1d(group, ints([](const E& e) {return e.k;}), "k",
			dim_elem, "z index of the plasma cell", "");
		save_vector_1d(group, ints([](const E& e)
			{return static_cast<int>(e.face);}), "face", dim_elem,
			"face of the plasma cell on the wall (0 to 5: xmin, xmax, ymin, "
			"ymax, zmin, zmax)", "");
		save_vector_1d(group, doubles([](const E& e) {return e.R0;}), "R0",
			dim_elem, "R of the face's first corner", "(m)");
		save_vector_1d(group, doubles([](const E& e) {return e.Z0;}), "Z0",
			dim_elem, "Z of the face's first corner", "(m)");
		save_vector_1d(group, doubles([](const E& e) {return e.R1;}), "R1",
			dim_elem, "R of the face's second corner", "(m)");
		save_vector_1d(group, doubles([](const E& e) {return e.Z1;}), "Z1",
			dim_elem, "Z of the face's second corner", "(m)");
		save_vector_1d(group, doubles([](const E& e) {return e.R_mid;}),
			"R_mid", dim_elem, "R of the middle of the face", "(m)");
		save_vector_1d(group, doubles([](const E& e) {return e.Z_mid;}),
			"Z_mid", dim_elem, "Z of the middle of the face", "(m)");
		save_vector_1d(group, doubles([](const E& e) {return e.phi_min;}),
			"phi_min", dim_elem, "toroidal angle at one side", "(rad)");
		save_vector_1d(group, doubles([](const E& e) {return e.phi_max;}),
			"phi_max", dim_elem, "toroidal angle at the other side", "(rad)");
		save_vector_1d(group, doubles([](const E& e) {return e.n_R;}), "n_R",
			dim_elem, "R part of the unit normal into the plasma", "");
		save_vector_1d(group, doubles([](const E& e) {return e.n_Z;}), "n_Z",
			dim_elem, "Z part of the unit normal into the plasma", "");
		save_vector_1d(group, doubles([](const E& e) {return e.n_phi;}),
			"n_phi", dim_elem, "toroidal part of the unit normal into the "
			"plasma, at phi_mid (curvilinear zones only, else 0)", "");
		save_vector_1d(group, doubles([](const E& e) {return e.phi_mid;}),
			"phi_mid", dim_elem, "toroidal angle of the middle of the face "
			"(curvilinear zones only, else 0)", "(rad)");
		save_vector_1d(group, doubles([](const E& e) {return e.b_n;}),
			"b_n", dim_elem, "magnetic field direction along the normal "
			"into the plasma, b . n, at the middle (curvilinear zones only, "
			"else 0)", "");
		save_vector_1d(group, doubles([](const E& e) {return e.area;}),
			"area", dim_elem, "area of wall the element stands for", "(m2)");
		save_vector_1d(group, doubles([](const E& e) {return e.area_face;}),
			"area_face", dim_elem, "area of the cell face itself", "(m2)");
		save_vector_1d(group, doubles([](const E& e) {return e.wall_dist;}),
			"wall_dist", dim_elem, "distance from the middle of the face to "
			"the wall outline", "(m)");
		save_vector_1d(group, ints([](const E& e)
			{return static_cast<int>(e.fallback);}), "fallback", dim_elem,
			"1 if no wall outline segment was close, so the face's own "
			"normal and area are used", "");
		save_vector_1d(group, ints([](const E& e)
			{return static_cast<int>(e.cartesian);}), "cartesian", dim_elem,
			"1 on a Cartesian zone (slab), where R, Z, phi and n_R, n_Z "
			"above are X, Y, Z and the X, Y parts of the normal", "");
		save_vector_1d(group, ints([](const E& e)
			{return static_cast<int>(e.curvilinear);}), "curvilinear",
			dim_elem, "1 on a curvilinear zone (Gkeyll), where the face can "
			"be any of the six and R0, Z0, R1, Z1 are the corners along its "
			"first in-face axis", "");
		save_vector_1d(group, doubles([](const E& e) {return e.coverage;}),
			"coverage", dim_elem, "share of the element made of the "
			"impurity, from the wall regions (sput_wall_regions; 1 without "
			"them). Its sputtered rate and self-sputtering yield are scaled "
			"by it", "");
		if (const WallRegions::Regions* regions {source.surface().regions()})
			save_wall_regions(group, *regions);

		// Per time frame and element
		auto save_2d = [&](const std::vector<double>& v,
			const std::string& name, const std::string& description,
			const std::string& units)
		{
			netCDF::NcVar var {group.addVar(name, netCDF::ncDouble,
				{dim_time, dim_elem})};
			var.putVar(v.data());
			var.putAtt("description", description);
			var.putAtt("units", units);
		};
		save_2d(source.flux(), "flux", "ion flux onto the wall", "(m-2 s-1)");
		save_2d(source.flux_par(), "flux_par", "parallel part of the ion "
			"flux onto the wall (positive into the wall)", "(m-2 s-1)");
		save_2d(source.flux_exb(), "flux_exb", "E x B part of the ion flux "
			"onto the wall (positive into the wall)", "(m-2 s-1)");
		save_2d(source.energy(), "energy", "mean energy of the ions hitting "
			"the wall", "(eV)");
		save_2d(source.yield(), "yield", "sputtering yield averaged over the "
			"energies (and with sput_impact_opt = \"sheath\", angles) of "
			"the ions hitting the wall, for a wall made of the impurity "
			"(not scaled by coverage)", "(atoms/ion)");
		save_2d(source.impact_angle(), "ion_angle", "mean angle from the "
			"normal of the ions hitting the wall (sput_angle_val with "
			"sput_impact_opt = \"formula\")", "(degrees)");
		save_2d(source.rate(), "rate", "rate atoms are sputtered off the "
			"element: flux x yield x area x coverage", "(atoms/s)");

		// Per time frame
		save_vector_1d(group, source.total_rate(), "total_rate", dim_time,
			"rate atoms are sputtered off the whole wall", "(atoms/s)");

		// Averaged over the run
		save_vector_1d(group, source.mean_rate(), "source_mean", dim_elem,
			"rate atoms are sputtered off the element, averaged over the "
			"frames' time windows", "(atoms/s)");

		// Per projectile
		const auto& projs {source.projectiles()};
		const std::size_t n_proj {projs.size()};
		const netCDF::NcDim dim_proj {group.addDim("projectile", n_proj)};
		std::vector<int> atom_num(n_proj), charge_opt(n_proj);
		std::vector<double> conc(n_proj), mass(n_proj), lambda(n_proj),
			proj_rate(n_proj), sput_charge(n_proj);
		std::size_t max_q {};
		for (std::size_t p {}; p < n_proj; ++p)
		{
			atom_num[p] = projs[p].spec.atom_num;
			charge_opt[p] = projs[p].spec.charge;
			conc[p] = projs[p].spec.conc;
			mass[p] = projs[p].table.projectile_mass_amu();
			lambda[p] = projs[p].lambda;
			proj_rate[p] = source.projectile_source_rate(p);
			sput_charge[p] = source.projectile_sputtering_charge(p);
			max_q = std::max(max_q, source.projectile_fractions(p).size());
		}
		save_vector_1d(group, atom_num, "proj_atom_num", dim_proj,
			"atomic number of each projectile (the background ions first)",
			"");
		save_vector_1d(group, conc, "proj_conc", dim_proj, "its density "
			"over ne", "");
		save_vector_1d(group, charge_opt, "proj_charge_opt", dim_proj,
			"its fixed charge, or 0 for coronal charge states", "");
		save_vector_1d(group, mass, "proj_mass_amu", dim_proj, "its mass, "
			"from its yield table", "(amu)");
		save_vector_1d(group, lambda, "proj_lambda", dim_proj, "largest "
			"fraction of its energy it can give a wall atom", "");
		save_vector_1d(group, proj_rate, "proj_source_rate", dim_proj,
			"rate its ions sputter atoms off the wall, averaged over the "
			"frames' time windows (these add up to source_rate)",
			"(atoms/s)");
		save_vector_1d(group, sput_charge, "proj_sputtering_charge",
			dim_proj, "mean charge of its ions, weighted by the atoms they "
			"sputter", "");

		const netCDF::NcDim dim_cs {group.addDim("charge_state", max_q)};
		std::vector<double> fracs(n_proj * max_q, 0.0);
		for (std::size_t p {}; p < n_proj; ++p)
		{
			const auto& f {source.projectile_fractions(p)};
			std::copy(f.begin(), f.end(), fracs.begin() + p * max_q);
		}
		netCDF::NcVar var_fracs {group.addVar("proj_charge_fractions",
			netCDF::ncDouble, {dim_proj, dim_cs})};
		var_fracs.putVar(fracs.data());
		var_fracs.putAtt("description", "share of each projectile's ions "
			"in each charge state (0 to its atomic number) over the wall, "
			"weighted by their flux and averaged over the frames' time "
			"windows");
		var_fracs.putAtt("units", "");

		const std::size_t n_all {source.yield().size()};
		auto save_3d = [&](auto get, const std::string& name,
			const std::string& description, const std::string& units)
		{
			std::vector<double> v(n_proj * n_all);
			for (std::size_t p {}; p < n_proj; ++p)
			{
				const std::vector<double>& x {get(p)};
				std::copy(x.begin(), x.end(), v.begin() + p * n_all);
			}
			netCDF::NcVar var {group.addVar(name, netCDF::ncDouble,
				{dim_proj, dim_time, dim_elem})};
			var.putVar(v.data());
			var.putAtt("description", description);
			var.putAtt("units", units);
		};
		save_3d([&](std::size_t p) -> const std::vector<double>&
			{return source.projectile_yield(p);}, "proj_yield", "each "
			"projectile's effective yield per ion of its own, averaged "
			"over its charge states (yield is these weighted by proj_conc)",
			"(atoms/ion)");
		save_3d([&](std::size_t p) -> const std::vector<double>&
			{return source.projectile_charge(p);}, "proj_charge", "mean "
			"charge of each projectile's ions at the wall", "");
		std::vector<std::vector<double>> rates(n_proj);
		for (std::size_t p {}; p < n_proj; ++p)
			rates[p] = source.projectile_rate(p);
		save_3d([&](std::size_t p) -> const std::vector<double>&
			{return rates[p];}, "proj_rate", "rate each projectile's ions "
			"sputter atoms off the element (these add up to rate)",
			"(atoms/s)");

		// The ions' impact energies and angles, from the sheath model
		group.putAtt("sput_impact_opt", source.impacts() ? "sheath"
			: "formula");
		if (const Sheath::ImpactTable* imp {source.impacts()})
		{
			const netCDF::NcDim dim_iedge {group.addDim("ion_energy_edge",
				source.ion_energy_edges().size())};
			const netCDF::NcDim dim_ibin {group.addDim("ion_energy_bin",
				source.ion_energy().size())};
			const netCDF::NcDim dim_iabin {group.addDim("ion_angle_bin",
				source.ion_angle().size())};
			save_vector_1d(group, source.ion_energy_edges(),
				"ion_energy_edges", dim_iedge, "edges of the ion impact "
				"energy bins", "(eV)");
			save_vector_1d(group, source.ion_energy(), "ion_energy_hist",
				dim_ibin, "rate background ions hit the wall by impact "
				"energy, averaged "
				"over the frames' time windows", "(ions/s)");
			save_vector_1d(group, source.ion_angle(), "ion_angle_hist",
				dim_iabin, "rate ions hit the wall by angle from the normal, "
				"in 1 degree bins from 0 to 90", "(ions/s)");
			save_vector_1d(group, source.sputtering_ion_energy(),
				"sputtering_ion_energy_hist", dim_ibin, "rate the ions in "
				"each impact energy bin sputter atoms", "(atoms/s)");
			save_vector_1d(group, source.sputtering_ion_angle(),
				"sputtering_ion_angle_hist", dim_iabin, "rate the ions in "
				"each 1 degree bin of angle sputter atoms", "(atoms/s)");

			// Each projectile's, the background ions' first (the same as
			// the four above). Only charge states with impact table points
			// are in them.
			auto save_hist = [&](auto get, const netCDF::NcDim& dim_bin,
				const std::string& name, const std::string& description,
				const std::string& units)
			{
				const std::size_t nb {dim_bin.getSize()};
				std::vector<double> v(n_proj * nb, 0.0);
				for (std::size_t p {}; p < n_proj; ++p)
				{
					const std::vector<double>& h {get(p)};
					std::copy(h.begin(), h.end(), v.begin() + p * nb);
				}
				netCDF::NcVar var {group.addVar(name, netCDF::ncDouble,
					{dim_proj, dim_bin})};
				var.putVar(v.data());
				var.putAtt("description", description);
				var.putAtt("units", units);
			};
			std::ostringstream only_ss;
			only_ss << " (charge states with less than "
				<< Sputtering::min_sheath_frac << " of the projectile's "
				"ions, which use the formula, aren't in it)";
			const std::string only {only_ss.str()};
			save_hist([&](std::size_t p) -> const std::vector<double>&
				{return source.projectile_ion_energy(p);}, dim_ibin,
				"proj_ion_energy_hist", "ion_energy_hist for each "
				"projectile" + only, "(ions/s)");
			save_hist([&](std::size_t p) -> const std::vector<double>&
				{return source.projectile_ion_angle(p);}, dim_iabin,
				"proj_ion_angle_hist", "ion_angle_hist for each projectile"
				+ only, "(ions/s)");
			save_hist([&](std::size_t p) -> const std::vector<double>&
				{return source.projectile_sputtering_ion_energy(p);},
				dim_ibin, "proj_sputtering_ion_energy_hist",
				"sputtering_ion_energy_hist for each projectile" + only,
				"(atoms/s)");
			save_hist([&](std::size_t p) -> const std::vector<double>&
				{return source.projectile_sputtering_ion_angle(p);},
				dim_iabin, "proj_sputtering_ion_angle_hist",
				"sputtering_ion_angle_hist for each projectile" + only,
				"(atoms/s)");

			group.putAtt("ion_impact_points", netCDF::ncInt,
				static_cast<int>(imp->size()));
			group.putAtt("ion_impact_num_ions", netCDF::ncInt,
				imp->num_ions());
			group.putAtt("ion_impact_lost", netCDF::ncInt, imp->lost());
			group.putAtt("ion_impact_max_energy_error", netCDF::ncDouble,
				imp->max_energy_error());
		}

		// Where the atoms landed
		if (deposition == nullptr) return;
		const auto& redep {deposition->redeposited()};
		std::vector<double> net(n);
		for (std::size_t e {}; e < n; ++e)
			net[e] = source.mean_rate()[e] - redep[e];
		save_vector_1d(group, redep, "redeposited", dim_elem, "rate "
			"sputtered atoms land back on the element", "(atoms/s)");
		save_vector_1d(group, net, "net_erosion", dim_elem, "source_mean - "
			"redeposited, the rate atoms leave the element for good "
			"(negative where more land than leave)", "(atoms/s)");

		const netCDF::NcDim dim_edge {group.addDim("lifetime_edge",
			deposition->lifetime_edges().size())};
		const netCDF::NcDim dim_bin {group.addDim("lifetime_bin",
			deposition->lifetime().size())};
		const netCDF::NcDim dim_q {group.addDim("charge",
			deposition->charge().size())};
		save_vector_1d(group, deposition->lifetime_edges(), "lifetime_edges",
			dim_edge, "edges of the time since birth bins", "(s)");
		save_vector_1d(group, deposition->lifetime(), "redeposited_lifetime",
			dim_bin, "rate of redeposited atoms by how long after being "
			"sputtered they landed", "(atoms/s)");
		save_vector_1d(group, deposition->charge(), "redeposited_charge",
			dim_q, "rate of redeposited atoms by their charge when they "
			"landed (0 to Z)", "(atoms/s)");
		group.putAtt("redeposited_total", netCDF::ncDouble,
			deposition->total());
		group.putAtt("redeposited_wall_face", netCDF::ncDouble,
			deposition->wall_face());
		group.putAtt("redeposited_unassigned", netCDF::ncDouble,
			deposition->unassigned());

		// Prompt returns: within one singly charged gyroperiod of the atom
		// first ionizing
		save_vector_1d(group, deposition->prompt(), "prompt", dim_elem,
			"rate sputtered atoms land back on the element promptly, within "
			"one singly charged gyroperiod of first ionizing", "(atoms/s)");
		save_vector_1d(group, deposition->prompt_charge(), "prompt_charge",
			dim_q, "rate of promptly redeposited atoms by their charge when "
			"they landed (0 to Z)", "(atoms/s)");
		group.putAtt("prompt_total", netCDF::ncDouble,
			deposition->prompt_total());

		// What they hit the wall with
		const netCDF::NcDim dim_eedge {group.addDim("impact_energy_edge",
			deposition->energy_edges().size())};
		const netCDF::NcDim dim_ebin {group.addDim("impact_energy_bin",
			deposition->impact_energy().size())};
		const netCDF::NcDim dim_abin {group.addDim("impact_angle_bin",
			deposition->impact_angle().size())};
		save_vector_1d(group, deposition->energy_edges(),
			"impact_energy_edges", dim_eedge, "edges of the impact energy "
			"bins", "(eV)");
		save_vector_1d(group, deposition->impact_energy(), "impact_energy",
			dim_ebin, "rate of redeposited atoms by their kinetic energy "
			"when they hit the wall", "(atoms/s)");
		save_vector_1d(group, deposition->impact_angle(), "impact_angle",
			dim_abin, "rate of redeposited atoms landing on an element by "
			"their angle from its normal, in 1 degree bins from 0 to 90",
			"(atoms/s)");
		save_vector_1d(group, deposition->element_energy(),
			"redeposited_energy", dim_elem, "sum of rate * impact energy "
			"of the atoms landing on the element", "(eV atoms/s)");
		group.putAtt("mean_lifetime", netCDF::ncDouble,
			deposition->mean_lifetime());
		group.putAtt("mean_impact_energy", netCDF::ncDouble,
			deposition->mean_energy());
		group.putAtt("mean_impact_angle", netCDF::ncDouble,
			deposition->mean_angle());

		// Self-sputtering. Net erosion then counts the self-sputtered
		// atoms as leaving the element too.
		const Sputtering::SelfSource* self {deposition->self()};
		if (self == nullptr) return;
		const auto& self_rate {self->self_sputtered()};
		std::vector<double> net_self(n);
		for (std::size_t e {}; e < n; ++e)
			net_self[e] = net[e] + self_rate[e];
		save_vector_1d(group, self_rate, "self_sputtered", dim_elem, "rate "
			"atoms are sputtered off the element by impurities landing on "
			"it (sum of weight * self-sputtering yield)", "(atoms/s)");
		save_vector_1d(group, net_self, "net_erosion_self", dim_elem,
			"source_mean + self_sputtered - redeposited, the net erosion "
			"with self-sputtering", "(atoms/s)");
		std::vector<double> gen {self->generation_weight()};
		gen[0] = source.source_rate();
		const netCDF::NcDim dim_gen {group.addDim("generation", gen.size())};
		save_vector_1d(group, gen, "generation_weight", dim_gen, "rate "
			"carried into each self-sputtering generation (0 is the D+ "
			"source, g the atoms self-sputtered g times)", "(atoms/s)");
		save_vector_1d(group, self->generation_landed(), "generation_landed",
			dim_gen, "rate landing on wall elements from each "
			"self-sputtering generation", "(atoms/s)");
		group.putAtt("sput_self_table_file", self->table().path());
		group.putAtt("self_sputtered_total", netCDF::ncDouble,
			self->self_total());
		group.putAtt("self_landed", netCDF::ncDouble, self->landed());
		group.putAtt("self_mean_yield", netCDF::ncDouble,
			self->mean_yield());
		group.putAtt("self_mean_impact_energy", netCDF::ncDouble,
			self->mean_energy());
		group.putAtt("self_mean_impact_angle", netCDF::ncDouble,
			self->mean_angle());
		group.putAtt("self_roulette_lost", netCDF::ncDouble,
			self->roulette_lost());
		group.putAtt("self_min_weight", netCDF::ncDouble,
			self->min_weight());
		group.putAtt("self_multiplication", netCDF::ncDouble,
			self->self_total() / (source.source_rate()
			+ self->self_total()));
		group.putAtt("self_chain_multiplication", netCDF::ncDouble,
			self->chain_multiplication());
		group.putAtt("self_num_below_threshold", netCDF::ncInt64,
			self->num_below_threshold());
		group.putAtt("self_num_above_table", netCDF::ncInt64,
			self->num_above_table());

		// Reflection, only if on, so a run without it has the same output
		// as before it existed. redeposited counts only what stuck.
		if (!self->reflect_on()) return;
		save_vector_1d(group, self->reflected(), "reflected", dim_elem,
			"rate reflected off the element (sum of weight * reflection "
			"coefficient); not counted in redeposited", "(atoms/s)");
		const netCDF::NcDim dim_refl {group.addDim("reflections",
			self->reflection_weight().size())};
		save_vector_1d(group, self->reflection_weight(), "reflection_weight",
			dim_refl, "rate carried on as atoms reflected k times (index k; "
			"0 is left empty)", "(atoms/s)");
		save_vector_1d(group, self->reflection_landed(), "reflection_landed",
			dim_refl, "rate landing on wall elements from atoms reflected k "
			"times", "(atoms/s)");
		group.putAtt("reflected_total", netCDF::ncDouble,
			self->reflected_total());
		group.putAtt("reflected_mean_R", netCDF::ncDouble,
			self->mean_reflection());
		group.putAtt("reflected_carried", netCDF::ncDouble,
			self->reflected_carried());
		group.putAtt("reflected_mean_energy", netCDF::ncDouble,
			self->reflected_mean_energy());
		group.putAtt("reflected_mean_angle", netCDF::ncDouble,
			self->reflected_mean_angle());
		if (fates != nullptr)
			group.putAtt("fates_reflected", netCDF::ncInt64, fates->reflected);
	}

	/**
	* Saves everything into a netCDF file named <case_name>.nc.
	*
	* An existing file with that name is deleted first. The dimensions are
	* created here, then the commit hash, input options, geometry,
	* background and impurity results are saved (see the @file block for
	* the layout).
	*
	* @param bkg Background plasma, used for the dimensions and saved in
	*        the geometry and background groups.
	* @param imp_stats Impurity statistics to save.
	* @param opts Simulation options.
	* @param source Sputtered source, saved in the sputtering group if
	*        given.
	* @param deposition Where the sputtered atoms landed back on the wall,
	*        saved in the sputtering group if given along with source.
	* @param fates What happened to the particles, saved as attributes of
	*        the sputtering group if given along with source.
	* @param skew_counts How the thermal force's skewed sampling went for
	*        ions [0] and electrons [1], saved as attributes of a
	*        thermal_force group if given.
	* @return The file written, case_name.nc.
	*/
	std::string save_netcdf(const Background::Background& bkg, 
		Impurity::Statistics& imp_stats, const Options::Options& opts,
		const Sputtering::Source* source,
		const Sputtering::Deposition* deposition,
		const Boundary::Fates* fates,
		const std::array<Collisions::SkewCounts, 2>* skew_counts)
	{
		// Reusable string to pass in descriptions
		std::string desc {};

		// Open new netCDF file named after this case. replace tells netCDF
		// to overwrite the file if it exists. NcFile can't be copied, so it
		// is passed to the save functions by reference, and it closes
		// automatically once it goes out of scope.
		std::string nc_filename {opts.case_name() + ".nc"};

		// If file already exists, delete it otherwise we may encounter a
		// permission error if it is open elsewhere, like in a python 
		// interpretor.
		if (std::filesystem::exists(nc_filename)) 
			std::filesystem::remove(nc_filename);
		
		netCDF::NcFile nc_file {nc_filename, netCDF::NcFile::replace};

		// Scalars just have length 1 dimension.
		netCDF::NcDim dim_scalar {nc_file.addDim("scalar", 1)};

		// Dimension for string variables. Also length one (technically can
		// reuse dim_scalar, but leave separate in case this changes).
		netCDF::NcDim dim_str {nc_file.addDim("num_string", 1)};

		// Dimensions for the arrays containing data at the cell centers. 
		// First dimension is time, then x, y, z. With more than one zone,
		// each zone's group has its own x, y and z (see save_zones).
		netCDF::NcDim dim1 {nc_file.addDim("time", bkg.get_dim1())};
		const bool one_zone {bkg.get_nzones() == 1};
		if (one_zone)
		{
			nc_file.addDim("x", bkg.get_dim2());
			nc_file.addDim("y", bkg.get_dim3());
			nc_file.addDim("z", bkg.get_dim4());

			// Dimensions for the grid points. They're just bigger than the
			// cell center lengths.
			nc_file.addDim("grid x", bkg.get_dim2() + 1);
			nc_file.addDim("grid y", bkg.get_dim3() + 1);
			nc_file.addDim("grid z", bkg.get_dim4() + 1);

			// Dimensions for the particle track
			nc_file.addDim("track", imp_stats.get_track_x().size());
		}

		// Details about the simulation (system, time run, time spent, etc.)
		// To-do

		// Save the version and commit hash, so results can be traced to
		// the code that made them
		const std::string version {Version::version};
		desc = "flan version (YEAR.MONTH.N, from the git tag)";
		save_string(nc_file, version, "version", dim_str, desc);

		const std::string commit_hash {Version::git_commit};
		desc = "commit hash";
		save_string(nc_file, commit_hash, "commit", dim_str, desc);

		// Save all input options used for this case
		save_input_options(nc_file, opts);

		if (one_zone)
		{
			// Save all geometry related variables
			save_geometry(nc_file, bkg);

			// Save all background related variables
			save_background(nc_file, opts, bkg);

			// Save impurity transport results
			save_output(nc_file, opts, bkg, imp_stats);
		}

		// With more than one zone, only the times are in the top-level
		// geometry group, and everything else is per zone
		else
		{
			netCDF::NcGroup geo_group {nc_file.addGroup("geometry")};
			save_vector_1d(geo_group, bkg.get_times(), "time", dim1,
				"time for each frame", "(s)");
			save_zones(nc_file, opts, bkg, imp_stats);
		}

		if (source != nullptr)
			save_sputtering(nc_file, *source, opts, deposition, fates);

		// How the thermal force's skewed sampling went: per species, the
		// background particles sampled with a skew, the Maxwellian draws
		// they took, draws clipped (skew factor < 0), and samples with
		// |eps| capped at 1
		if (skew_counts != nullptr)
		{
			netCDF::NcGroup tf {nc_file.addGroup("thermal_force")};
			for (int s {}; s < 2; ++s)
			{
				const Collisions::SkewCounts& c {(*skew_counts)[s]};
				const std::string sp {s == 0 ? "ions_" : "electrons_"};
				tf.putAtt(sp + "samples", netCDF::ncInt64, c.samples);
				tf.putAtt(sp + "draws", netCDF::ncInt64, c.draws);
				tf.putAtt(sp + "negative", netCDF::ncInt64, c.negative);
				tf.putAtt(sp + "eps_capped", netCDF::ncInt64, c.eps_capped);
			}
		}

		std::vector<std::string>& skipped {skipped_empty()};
		if (!skipped.empty())
		{
			std::string list {};
			for (const std::string& name : skipped)
				list += (list.empty() ? "" : ", ") + name;
			Output::debug("Empty, so not saved: " + list + ".");
			skipped.clear();
		}
		return nc_filename;
	}

}  // namespace SaveResults
