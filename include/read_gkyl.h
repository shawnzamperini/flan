/**
* @file read_gkyl.h
*
* @brief Header file for read_gkyl.cpp
*/

#ifndef READ_GKYL_H
#define READ_GKYL_H

#include <cstdint>
#include <string>
#include <vector>

#include "background.h"
#include "flan_types.h"
#include "options.h"
#include "vectors.h"

namespace Gkyl
{
	// Alias for tuple to hold all the grid data to be passed around
	using grid_data_t = std::tuple<std::vector<double>&, 
		std::vector<double>&, std::vector<double>&, 
		std::vector<double>&, std::vector<double>&, 
		std::vector<double>&, std::vector<double>&,
		Vectors::Vector3D<double>&, Vectors::Vector3D<double>&,
		Vectors::Vector3D<double>&, Vectors::Vector3D<double>&, 
		Vectors::Vector3D<double>&, Vectors::Vector3D<double>&>;

	Background::Background read_gkyl(const Options::Options& opts);
	
	std::string get_read_gkyl_py();

	std::vector<double> load_times();

	std::tuple<std::vector<double>, std::vector<double>, 
		std::vector<double>> load_grid();

	std::vector<std::string> load_interp_settings();

	template <typename T>
	void write_values(const Vectors::Vector4D<T>& vec4d, 
		const std::string& data_type);

	std::vector<double> cell_centers(std::vector<double>& grid);

	template <typename T>
	void read_data_pgkyl(const std::string& species, 
		const std::string& data_type, grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_data, const Options::Options& opts, 
		const double species_mass_amu=0, const bool force_load=false);

	// Calcuate the electric field using the gradient of gkyl_vp. This must
	// be run after read_potential.
	void calc_elec_field();

	template <typename T>
	void read_elec_density(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_ne, const Options::Options& opts);

	template <typename T>
	void read_elec_temperature(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_te, const Options::Options& opts);

	template <typename T>
	void read_ion_temperature(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_ti, const Options::Options& opts);

	template <typename T>
	void read_potential(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_vp, const Options::Options& opts);

	template <typename T>
	void read_magnetic_magnitude(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_bmag, const Options::Options& opts);

	template <typename T>
	void read_covariant_comp_b(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_b_x, Vectors::Vector4D<T>& gkyl_b_y,
		Vectors::Vector4D<T>& gkyl_b_z, const Options::Options& opts);

	template <typename T>
	void read_magnetic_field(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_bX, Vectors::Vector4D<T>& gkyl_bY, 
		Vectors::Vector4D<T>& gkyl_bZ, Vectors::Vector4D<T>& gkyl_bR,
		Vectors::Vector4D<T>& gkyl_bmag, const Options::Options& opts);

	template <typename T>
	void calc_magnetic_field(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_bX, Vectors::Vector4D<T>& gkyl_bY, 
		Vectors::Vector4D<T>& gkyl_bZ, Vectors::Vector4D<T>& gkyl_bR,
		Vectors::Vector4D<T>& gkyl_b_x, Vectors::Vector4D<T>& gkyl_b_y, 
		Vectors::Vector4D<T>& gkyl_b_z, Vectors::Vector4D<T>& gkyl_dxdX, 
		Vectors::Vector4D<T>& gkyl_dxdY, Vectors::Vector4D<T>& gkyl_dxdZ, 
		Vectors::Vector4D<T>& gkyl_dydX, Vectors::Vector4D<T>& gkyl_dydY, 
		Vectors::Vector4D<T>& gkyl_dydZ, Vectors::Vector4D<T>& gkyl_dzdX, 
		Vectors::Vector4D<T>& gkyl_dzdY, Vectors::Vector4D<T>& gkyl_dzdZ, 
		const Options::Options& opts);

	template <typename T>
	void read_jacobian(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_J, const Options::Options& opts);

	template <typename T>
	void read_gij(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_gij, const Options::Options& opts,
		const std::string& idx);

	template <typename T>
	void read_tangent_basis(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_dxdz, const Options::Options& opts,
		const std::string& idx);

	template <typename T>
	void read_reciprocal_basis(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_dzdx, const Options::Options& opts,
		const std::string& idx);

	std::string get_calc_elec_field_py();

	template <typename T>
	void calc_gradients(grid_data_t& grid_data, 
		const Vectors::Vector4D<double>& gkyl_vp, 
		Vectors::Vector4D<double>& gkyl_eX, 
		Vectors::Vector4D<double>& gkyl_eY, 
		Vectors::Vector4D<double>& gkyl_eZ, 
		Vectors::Vector4D<double>& gkyl_emag, 
		const Vectors::Vector4D<double>& gkyl_bmag, 
		Vectors::Vector4D<double>& gkyl_dbdX, 
		Vectors::Vector4D<double>& gkyl_dbdY, 
		Vectors::Vector4D<double>& gkyl_dbdZ, 
		const Vectors::Vector4D<T>& gkyl_dxdX, 
		const Vectors::Vector4D<T>& gkyl_dxdY, 
		const Vectors::Vector4D<T>& gkyl_dxdZ, 
		const Vectors::Vector4D<T>& gkyl_dydX, 
		const Vectors::Vector4D<T>& gkyl_dydY, 
		const Vectors::Vector4D<T>& gkyl_dydZ, 
		const Vectors::Vector4D<T>& gkyl_dzdX, 
		const Vectors::Vector4D<T>& gkyl_dzdY, 
		const Vectors::Vector4D<T>& gkyl_dzdZ,
		const Options::Options& opts);

	void calc_cell_XYZ_centers(grid_data_t& grid_data, 
		const Options::Options& opts);

	void calc_cell_XYZ_edges(grid_data_t& grid_data, 
		const Options::Options& opts);

	void read_gradient_data(grid_data_t& grid_data, 
		Vectors::Vector4D<double>& dataX, 
		Vectors::Vector4D<double>& dataY, 
		Vectors::Vector4D<double>& dataZ,
		Vectors::Vector4D<double>& gkyl_dataX, 
		Vectors::Vector4D<double>& gkyl_dataY, 
		Vectors::Vector4D<double>& gkyl_dataZ);

	void gradient_ybound_fix(grid_data_t& grid_data, 
		Vectors::Vector4D<double>& ecomp);

	void read_elec_field(grid_data_t& grid_data, 
		Vectors::Vector4D<double>& gkyl_eX, 
		Vectors::Vector4D<double>& gkyl_eY, 
		Vectors::Vector4D<double>& gkyl_eZ);

	void read_grad_elec_field(grid_data_t& grid_data, 
		Vectors::Vector4D<double>& gkyl_gradeX, 
		Vectors::Vector4D<double>& gkyl_gradeY, 
		Vectors::Vector4D<double>& gkyl_gradeZ);

	void read_gradb(grid_data_t& grid_data, 
		Vectors::Vector4D<double>& gkyl_gradbX, 
		Vectors::Vector4D<double>& gkyl_gradbY, 
		Vectors::Vector4D<double>& gkyl_gradbZ);

	void write_XYZ(grid_data_t& grid_data, const Options::Options& opts);

	template <typename T>
	void read_par_flow(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_uiz, const Options::Options& opts);
	
	template <typename T>
	void read_ion_vperp_sq(grid_data_t& grid_data, 
		Vectors::Vector4D<T>& gkyl_viperp_sq, const Options::Options& opts);

	void calc_bkg_flow(grid_data_t& grid_data, 
		Vectors::Vector4D<double>& gkyl_uiz, 
		Vectors::Vector4D<double>& gkyl_uX, 
		Vectors::Vector4D<double>& gkyl_uY, 
		Vectors::Vector4D<double>& gkyl_uZ,
		const Vectors::Vector4D<double>& gkyl_bX, 
		const Vectors::Vector4D<double>& gkyl_bY,
		const Vectors::Vector4D<double>& gkyl_bZ, 
		Vectors::Vector4D<double>& gkyl_eX, 
		Vectors::Vector4D<double>& gkyl_eY, 
		Vectors::Vector4D<double>& gkyl_eZ, 
		Vectors::Vector4D<double>& gkyl_gradbX, 
		Vectors::Vector4D<double>& gkyl_gradbY,
		Vectors::Vector4D<double>& gkyl_gradbZ, 
		Vectors::Vector4D<double>& gkyl_viperp_sq, 
		const Options::Options& opts);

	void check_tdim(Vectors::Vector4D<double>& gkyl_arr,
		const Options::Options& opts);

	bool is_species_data(const std::string& data_type);

	/**
	* Where the parallel conductive heat fluxes of a Gkeyll background
	* come from, once gkyl_heat_flux = "auto" is resolved.
	*/
	enum class HeatFluxSource {off, moments, conduction};

	HeatFluxSource heat_flux_source(const Options::Options& opts);

	bool has_third_moments(const Options::Options& opts, const int frame);

	/**
	* The moments of one species its parallel conductive heat flux is
	* calculated from, each (t, x, y, z) on the same points as the rest of
	* the background. All in SI units, as Gkeyll saves them.
	*/
	struct HeatFluxMoments
	{
		/// Density (m^-3)
		Vectors::Vector4D<double> n {};
		/// Flow along the magnetic field (m/s)
		Vectors::Vector4D<double> u_par {};
		/// T_par / m (m^2/s^2)
		Vectors::Vector4D<double> vpar_sq {};
		/// T_perp / m (m^2/s^2)
		Vectors::Vector4D<double> vperp_sq {};
		/// M3par = int v_par^3 f d^3v (m^-3 (m/s)^3)
		Vectors::Vector4D<double> m3par {};
		/// M3perp = int v_par v_perp^2 f d^3v (m^-3 (m/s)^3)
		Vectors::Vector4D<double> m3perp {};
	};

	HeatFluxMoments read_heat_flux_moments(grid_data_t& grid_data,
		const std::string& species, const Options::Options& opts);

	double conductive_q_par(const double mass, const double n,
		const double u_par, const double vpar_sq, const double vperp_sq,
		const double m3par, const double m3perp);

	std::int64_t calc_q_par(const HeatFluxMoments& moms,
		const double mass, Vectors::Vector4D<double>& q_par);

	/**
	* Settings of the conduction fallback (gkyl_heat_flux =
	* "conduction"), from the gkyl_kappa_* options and gkyl_nu_frac.
	*/
	struct Conduction
	{
		double coef_e {3.16};		///< Electron kappa coefficient
		double coef_i {3.9};		///< Ion kappa coefficient
		double limit_alpha_e {-1.0};	///< Electron flux limiter, <= 0 none
		double limit_alpha_i {-1.0};	///< Ion flux limiter, <= 0 none
		double nu_frac {1.0};		///< Factor on the collision frequencies
		double ion_aa {2.014};		///< Ion mass (amu)
	};

	double dfdz(const Vectors::Vector4D<double>& f,
		const std::vector<double>& z, const int t, const int i, const int j,
		const int k);

	void calc_conduction(const Conduction& c, const std::vector<double>& z,
		const Vectors::Vector4D<double>& ne,
		const Vectors::Vector4D<double>& te,
		const Vectors::Vector4D<double>& ti,
		const Vectors::Vector4D<double>& bX,
		const Vectors::Vector4D<double>& bY,
		const Vectors::Vector4D<double>& bZ,
		const Vectors::Vector4D<double>& dXdz,
		const Vectors::Vector4D<double>& dYdz,
		const Vectors::Vector4D<double>& dZdz,
		Vectors::Vector4D<double>& q_par_e,
		Vectors::Vector4D<double>& q_par_i);
}

#endif
