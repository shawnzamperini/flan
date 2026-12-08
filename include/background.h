/**
* @file background.h
* @brief Header file for background.cpp
*/
#pragma once

#include <array>
#include <string>
#include <string_view>
#include <vector>

#include "background_device.h"
#include "flan_types.h"
#include "vectors.h"
#include "wall_face.h"
#include "zones.h"

#ifndef __CUDACC__
#include "mpi.h"
#endif

namespace Background
{
	/**
	* The outline of a wall in the poloidal plane, as a polyline of (R, Z)
	* points in meters. A closed outline repeats its first point at the
	* end. Only SOLEDGE3X backgrounds have walls (from the mesh file's
	* /walls group), used to get the normals of the sputtering surfaces
	* (see Sputtering::Surface).
	*/
	struct WallPolygon
	{
		std::vector<double> R {};	///< R of each point (m)
		std::vector<double> Z {};	///< Z of each point (m)
	};

	/**
	* @brief Contains time-dependent background plasma for simulation
	*
	* The simulation volume is split into one or more zones (see
	* Zones::Zones), each with its own computational grid. Every plasma,
	* field and geometry array is stored per zone in a ZonedVector, indexed
	* as (zone, t, x, y, z) or (zone, x, y, z).
	*/
	class Background
	{
	private:
		std::vector<double> m_times {};
		Zones::Zones m_zones {};
		Vectors::ZonedVector<double> m_ne {};
		Vectors::ZonedVector<double> m_te {};
		Vectors::ZonedVector<double> m_ti {};

		// Ion parallel conductive heat flux (W/m^2), positive along B
		// (SOLEDGE3X runs with face fluxes only, otherwise empty). It is
		// what skews the ion distribution for the thermal force.
		Vectors::ZonedVector<double> m_q_par_i {};

		// Electron parallel conductive heat flux (W/m^2), the same way
		Vectors::ZonedVector<double> m_q_par_e {};
		Vectors::ZonedVector<double> m_vp {};
		Vectors::ZonedVector<double> m_bX {};
		Vectors::ZonedVector<double> m_bY {};
		Vectors::ZonedVector<double> m_bZ {};
		Vectors::ZonedVector<double> m_bmag {};
		Vectors::ZonedVector<double> m_gradbX {};
		Vectors::ZonedVector<double> m_gradbY {};
		Vectors::ZonedVector<double> m_gradbZ {};
		Vectors::ZonedVector<double> m_eX {};
		Vectors::ZonedVector<double> m_eY {};
		Vectors::ZonedVector<double> m_eZ {};
		Vectors::ZonedVector<double> m_emag {};
		Vectors::ZonedVector<double> m_epar {};	///< b . E (V/m), kept on its
								///< own where the background has it (Gkeyll)
		Vectors::ZonedVector<double> m_uX {};
		Vectors::ZonedVector<double> m_uY {};
		Vectors::ZonedVector<double> m_uZ {};
		Vectors::ZonedVector<double> m_X {};
		Vectors::ZonedVector<double> m_Y {};
		Vectors::ZonedVector<double> m_Z {};
		Vectors::ZonedVector<double> m_grid_X {};
		Vectors::ZonedVector<double> m_grid_Y {};
		Vectors::ZonedVector<double> m_grid_Z {};
		Vectors::ZonedVector<double> m_J {};
		Vectors::ZonedVector<double> m_tor_angle {};	///< Toroidal angle of
								///< each point (rad), continuous over the
								///< grid, where the background has it (Gkeyll)
		Vectors::ZonedVector<double> m_gij_00 {};
		Vectors::ZonedVector<double> m_gij_01 {};
		Vectors::ZonedVector<double> m_gij_02 {};
		Vectors::ZonedVector<double> m_gij_11 {};
		Vectors::ZonedVector<double> m_gij_12 {};
		Vectors::ZonedVector<double> m_gij_22 {};
		Vectors::ZonedVector<double> m_dxdX {};
		Vectors::ZonedVector<double> m_dxdY {};
		Vectors::ZonedVector<double> m_dxdZ {};
		Vectors::ZonedVector<double> m_dydX {};
		Vectors::ZonedVector<double> m_dydY {};
		Vectors::ZonedVector<double> m_dydZ {};
		Vectors::ZonedVector<double> m_dzdX {};
		Vectors::ZonedVector<double> m_dzdY {};
		Vectors::ZonedVector<double> m_dzdZ {};
		Vectors::ZonedVector<double> m_dXdx {};
		Vectors::ZonedVector<double> m_dYdx {};
		Vectors::ZonedVector<double> m_dZdx {};
		Vectors::ZonedVector<double> m_dXdy {};
		Vectors::ZonedVector<double> m_dYdy {};
		Vectors::ZonedVector<double> m_dZdy {};
		Vectors::ZonedVector<double> m_dXdz {};
		Vectors::ZonedVector<double> m_dYdz {};
		Vectors::ZonedVector<double> m_dZdz {};

		// Wall mask: 1 inside the wall, 0 in the plasma (SOLEDGE3X only)
		Vectors::ZonedVector<double> m_chi {};

		// Wall outlines in the poloidal plane (SOLEDGE3X only)
		std::vector<WallPolygon> m_walls {};

		// The geometry of wall faces of curvilinear zones (Gkeyll only)
		std::vector<WallFace> m_wall_faces {};

		// The following are just for debugging and post analysis
		Vectors::ZonedVector<double> m_bR {};
		Vectors::ZonedVector<double> m_b_x {};
		Vectors::ZonedVector<double> m_b_y {};
		Vectors::ZonedVector<double> m_b_z {};
		Vectors::ZonedVector<double> m_gradeX {};
		Vectors::ZonedVector<double> m_gradeY {};
		Vectors::ZonedVector<double> m_gradeZ {};

		int m_dim1 {};

		double m_t_min {};
		double m_t_max {};

		// Masses of the background electrons and main ions (amu)
		double m_elec_mass_amu {};
		double m_ion_mass_amu {};

		// Handedness of the toroidal angle of a multi-zone background: a
		// point at major radius R and toroidal angle z is at
		// (R cos z, phi_sign R sin z, Z). +1 if (R, z, Z) is right handed.
		double m_phi_sign {1.0};

		// Which computational coordinate (0 = x, 1 = y, 2 = z) labels the
		// flux surfaces, i.e., which one's gradient (across B) is the
		// radial direction of the anomalous diffusion. Set by each reader.
		int m_radial_coord {0};

		void check_single_zone(const std::string_view caller) const;

	public:

		// Accessors
		const std::vector<double>& get_times() const;
		const Zones::Zones& get_zones() const;
		int get_nzones() const;
		const std::vector<double>& get_x(const int zone) const;
		const std::vector<double>& get_y(const int zone) const;
		const std::vector<double>& get_z(const int zone) const;
		const std::vector<double>& get_grid_x(const int zone) const;
		const std::vector<double>& get_grid_y(const int zone) const;
		const std::vector<double>& get_grid_z(const int zone) const;
		const Vectors::ZonedVector<double>& get_ne() const;
		Vectors::ZonedVector<double>& get_ne();
		const Vectors::ZonedVector<double>& get_te() const;
		Vectors::ZonedVector<double>& get_te();
		const Vectors::ZonedVector<double>& get_ti() const;
		Vectors::ZonedVector<double>& get_ti();
		const Vectors::ZonedVector<double>& get_q_par_i() const;
		const Vectors::ZonedVector<double>& get_q_par_e() const;
		const Vectors::ZonedVector<double>& get_vp() const;
		Vectors::ZonedVector<double>& get_vp();
		const Vectors::ZonedVector<double>& get_bX() const;
		Vectors::ZonedVector<double>& get_bX();
		const Vectors::ZonedVector<double>& get_bY() const;
		Vectors::ZonedVector<double>& get_bY();
		const Vectors::ZonedVector<double>& get_bZ() const;
		Vectors::ZonedVector<double>& get_bZ();
		const Vectors::ZonedVector<double>& get_bR() const;
		Vectors::ZonedVector<double>& get_bR();
		const Vectors::ZonedVector<double>& get_bmag() const;
		Vectors::ZonedVector<double>& get_bmag();
		const Vectors::ZonedVector<double>& get_gradbX() const;
		const Vectors::ZonedVector<double>& get_gradbY() const;
		const Vectors::ZonedVector<double>& get_gradbZ() const;
		const Vectors::ZonedVector<double>& get_eX() const;
		const Vectors::ZonedVector<double>& get_eY() const;
		const Vectors::ZonedVector<double>& get_eZ() const;
		const Vectors::ZonedVector<double>& get_emag() const;
		const Vectors::ZonedVector<double>& get_epar() const;
		Vectors::ZonedVector<double>& get_eX();
		Vectors::ZonedVector<double>& get_eY();
		Vectors::ZonedVector<double>& get_eZ();
		Vectors::ZonedVector<double>& get_emag();
		const Vectors::ZonedVector<double>& get_gradeX() const;
		const Vectors::ZonedVector<double>& get_gradeY() const;
		const Vectors::ZonedVector<double>& get_gradeZ() const;
		const Vectors::ZonedVector<double>& get_uX() const;
		const Vectors::ZonedVector<double>& get_uY() const;
		const Vectors::ZonedVector<double>& get_uZ() const;
		Vectors::ZonedVector<double>& get_uX();
		Vectors::ZonedVector<double>& get_uY();
		Vectors::ZonedVector<double>& get_uZ();
		const Vectors::ZonedVector<double>& get_X() const;
		const Vectors::ZonedVector<double>& get_Y() const;
		const Vectors::ZonedVector<double>& get_Z() const;
		const Vectors::ZonedVector<double>& get_grid_X() const;
		const Vectors::ZonedVector<double>& get_grid_Y() const;
		const Vectors::ZonedVector<double>& get_grid_Z() const;
		const Vectors::ZonedVector<double>& get_J() const;
		const Vectors::ZonedVector<double>& get_tor_angle() const;
		bool has_tor_angle() const;
		const Vectors::ZonedVector<double>& get_gij_00() const;
		const Vectors::ZonedVector<double>& get_gij_01() const;
		const Vectors::ZonedVector<double>& get_gij_02() const;
		const Vectors::ZonedVector<double>& get_gij_11() const;
		const Vectors::ZonedVector<double>& get_gij_12() const;
		const Vectors::ZonedVector<double>& get_gij_22() const;
		const Vectors::ZonedVector<double>& get_dxdX() const;
		const Vectors::ZonedVector<double>& get_dxdY() const;
		const Vectors::ZonedVector<double>& get_dxdZ() const;
		const Vectors::ZonedVector<double>& get_dydX() const;
		const Vectors::ZonedVector<double>& get_dydY() const;
		const Vectors::ZonedVector<double>& get_dydZ() const;
		const Vectors::ZonedVector<double>& get_dzdX() const;
		const Vectors::ZonedVector<double>& get_dzdY() const;
		const Vectors::ZonedVector<double>& get_dzdZ() const;
		Vectors::ZonedVector<double>& get_dxdX();
		Vectors::ZonedVector<double>& get_dxdY();
		Vectors::ZonedVector<double>& get_dxdZ();
		Vectors::ZonedVector<double>& get_dydX();
		Vectors::ZonedVector<double>& get_dydY();
		Vectors::ZonedVector<double>& get_dydZ();
		Vectors::ZonedVector<double>& get_dzdX();
		Vectors::ZonedVector<double>& get_dzdY();
		Vectors::ZonedVector<double>& get_dzdZ();
		const Vectors::ZonedVector<double>& get_dXdx() const;
		const Vectors::ZonedVector<double>& get_dYdx() const;
		const Vectors::ZonedVector<double>& get_dZdx() const;
		const Vectors::ZonedVector<double>& get_dXdy() const;
		const Vectors::ZonedVector<double>& get_dYdy() const;
		const Vectors::ZonedVector<double>& get_dZdy() const;
		const Vectors::ZonedVector<double>& get_dXdz() const;
		const Vectors::ZonedVector<double>& get_dYdz() const;
		const Vectors::ZonedVector<double>& get_dZdz() const;
		const Vectors::ZonedVector<double>& get_b_x() const;
		const Vectors::ZonedVector<double>& get_b_y() const;
		const Vectors::ZonedVector<double>& get_b_z() const;
		const Vectors::ZonedVector<double>& get_chi() const;
		const std::vector<WallPolygon>& get_walls() const;
		void set_walls(const std::vector<WallPolygon>& walls);
		const std::vector<WallFace>& get_wall_faces() const;
		void set_wall_faces(std::vector<WallFace>&& faces);
		double get_elec_mass_amu() const;
		double get_ion_mass_amu() const;
		void set_elec_mass_amu(const double elec_mass_amu);
		void set_ion_mass_amu(const double ion_mass_amu);
		double get_phi_sign() const;
		void set_phi_sign(const double phi_sign);
		int get_radial_coord() const;
		void set_radial_coord(const int radial_coord);
		int get_dim1() const;
		int get_dim2() const;
		int get_dim3() const;
		int get_dim4() const;

		// Psuedo-accessors to get the bound of the simulation spacetime.
		double get_t_min() const;
		double get_t_max() const;
		double get_x_min(const int zone) const;
		double get_x_max(const int zone) const;
		double get_y_min(const int zone) const;
		double get_y_max(const int zone) const;
		double get_z_min(const int zone) const;
		double get_z_max(const int zone) const;

		// Setters using move semantics. No idea if this is the proper
		// way to do it but it works.
		void move_into_times(std::vector<double>& times);
		void move_into_zones(Zones::Zones& zones);
		void move_into_ne(Vectors::Vector4D<double>& ne);
		void move_into_te(Vectors::Vector4D<double>& te);
		void move_into_ti(Vectors::Vector4D<double>& ti);
		void move_into_q_par_i(Vectors::Vector4D<double>& q_par_i);
		void move_into_q_par_e(Vectors::Vector4D<double>& q_par_e);
		void move_into_vp(Vectors::Vector4D<double>& vp);
		void move_into_bX(Vectors::Vector4D<double>& bX);
		void move_into_bY(Vectors::Vector4D<double>& bY);
		void move_into_bZ(Vectors::Vector4D<double>& bZ);
		void move_into_bR(Vectors::Vector4D<double>& bR);
		void move_into_bmag(Vectors::Vector4D<double>& bmag);
		void move_into_gradbX(Vectors::Vector4D<double>& gradbX);
		void move_into_gradbY(Vectors::Vector4D<double>& gradbY);
		void move_into_gradbZ(Vectors::Vector4D<double>& gradbZ);
		void move_into_eX(Vectors::Vector4D<double>& eX); 
		void move_into_eY(Vectors::Vector4D<double>& eY);
		void move_into_eZ(Vectors::Vector4D<double>& eZ);
		void move_into_emag(Vectors::Vector4D<double>& emag);
		void move_into_epar(Vectors::Vector4D<double>& epar);
		void move_into_gradeX(Vectors::Vector4D<double>& gradeX); 
		void move_into_gradeY(Vectors::Vector4D<double>& gradeY);
		void move_into_gradeZ(Vectors::Vector4D<double>& gradeZ);
		void move_into_uX(Vectors::Vector4D<double>& uX); 
		void move_into_uY(Vectors::Vector4D<double>& uY);
		void move_into_uZ(Vectors::Vector4D<double>& uZ);
		void move_into_X(Vectors::Vector3D<double>& X);
		void move_into_Y(Vectors::Vector3D<double>& Y);
		void move_into_Z(Vectors::Vector3D<double>& Z);
		void move_into_grid_X(Vectors::Vector3D<double>& grid_X);
		void move_into_grid_Y(Vectors::Vector3D<double>& grid_Y);
		void move_into_grid_Z(Vectors::Vector3D<double>& grid_Z);
		void move_into_J(Vectors::Vector3D<double>& J);
		void move_into_tor_angle(Vectors::Vector3D<double>& tor_angle);
		void move_into_gij_00(Vectors::Vector3D<double>& gij_00);
		void move_into_gij_01(Vectors::Vector3D<double>& gij_01);
		void move_into_gij_02(Vectors::Vector3D<double>& gij_02);
		void move_into_gij_11(Vectors::Vector3D<double>& gij_11);
		void move_into_gij_12(Vectors::Vector3D<double>& gij_12);
		void move_into_gij_22(Vectors::Vector3D<double>& gij_22);
		void move_into_dxdX(Vectors::Vector3D<double>& dxdX);
		void move_into_dxdY(Vectors::Vector3D<double>& dxdY);
		void move_into_dxdZ(Vectors::Vector3D<double>& dxdZ);
		void move_into_dydX(Vectors::Vector3D<double>& dydX);
		void move_into_dydY(Vectors::Vector3D<double>& dydY);
		void move_into_dydZ(Vectors::Vector3D<double>& dydZ);
		void move_into_dzdX(Vectors::Vector3D<double>& dzdX);
		void move_into_dzdY(Vectors::Vector3D<double>& dzdY);
		void move_into_dzdZ(Vectors::Vector3D<double>& dzdZ);
		void move_into_dXdx(Vectors::Vector3D<double>& dXdx);
		void move_into_dYdx(Vectors::Vector3D<double>& dYdx);
		void move_into_dZdx(Vectors::Vector3D<double>& dZdx);
		void move_into_dXdy(Vectors::Vector3D<double>& dXdy);
		void move_into_dYdy(Vectors::Vector3D<double>& dYdy);
		void move_into_dZdy(Vectors::Vector3D<double>& dZdy);
		void move_into_dXdz(Vectors::Vector3D<double>& dXdz);
		void move_into_dYdz(Vectors::Vector3D<double>& dYdz);
		void move_into_dZdz(Vectors::Vector3D<double>& dZdz);
		void move_into_b_x(Vectors::Vector3D<double>& b_x);
		void move_into_b_y(Vectors::Vector3D<double>& b_y);
		void move_into_b_z(Vectors::Vector3D<double>& b_z);

		// Setters for data with any number of zones
		void move_into_ne(Vectors::ZonedVector<double>& ne);
		void move_into_te(Vectors::ZonedVector<double>& te);
		void move_into_ti(Vectors::ZonedVector<double>& ti);
		void move_into_q_par_i(Vectors::ZonedVector<double>& q_par_i);
		void move_into_q_par_e(Vectors::ZonedVector<double>& q_par_e);
		void move_into_vp(Vectors::ZonedVector<double>& vp);
		void move_into_bX(Vectors::ZonedVector<double>& bX);
		void move_into_bY(Vectors::ZonedVector<double>& bY);
		void move_into_bZ(Vectors::ZonedVector<double>& bZ);
		void move_into_bR(Vectors::ZonedVector<double>& bR);
		void move_into_bmag(Vectors::ZonedVector<double>& bmag);
		void move_into_gradbX(Vectors::ZonedVector<double>& gradbX);
		void move_into_gradbY(Vectors::ZonedVector<double>& gradbY);
		void move_into_gradbZ(Vectors::ZonedVector<double>& gradbZ);
		void move_into_eX(Vectors::ZonedVector<double>& eX);
		void move_into_eY(Vectors::ZonedVector<double>& eY);
		void move_into_eZ(Vectors::ZonedVector<double>& eZ);
		void move_into_emag(Vectors::ZonedVector<double>& emag);
		void move_into_gradeX(Vectors::ZonedVector<double>& gradeX);
		void move_into_gradeY(Vectors::ZonedVector<double>& gradeY);
		void move_into_gradeZ(Vectors::ZonedVector<double>& gradeZ);
		void move_into_uX(Vectors::ZonedVector<double>& uX);
		void move_into_uY(Vectors::ZonedVector<double>& uY);
		void move_into_uZ(Vectors::ZonedVector<double>& uZ);
		void move_into_X(Vectors::ZonedVector<double>& X);
		void move_into_Y(Vectors::ZonedVector<double>& Y);
		void move_into_Z(Vectors::ZonedVector<double>& Z);
		void move_into_J(Vectors::ZonedVector<double>& J);
		void move_into_gij_00(Vectors::ZonedVector<double>& gij_00);
		void move_into_gij_01(Vectors::ZonedVector<double>& gij_01);
		void move_into_gij_02(Vectors::ZonedVector<double>& gij_02);
		void move_into_gij_11(Vectors::ZonedVector<double>& gij_11);
		void move_into_gij_12(Vectors::ZonedVector<double>& gij_12);
		void move_into_gij_22(Vectors::ZonedVector<double>& gij_22);
		void move_into_dxdX(Vectors::ZonedVector<double>& dxdX);
		void move_into_dxdY(Vectors::ZonedVector<double>& dxdY);
		void move_into_dxdZ(Vectors::ZonedVector<double>& dxdZ);
		void move_into_dydX(Vectors::ZonedVector<double>& dydX);
		void move_into_dydY(Vectors::ZonedVector<double>& dydY);
		void move_into_dydZ(Vectors::ZonedVector<double>& dydZ);
		void move_into_dzdX(Vectors::ZonedVector<double>& dzdX);
		void move_into_dzdY(Vectors::ZonedVector<double>& dzdY);
		void move_into_dzdZ(Vectors::ZonedVector<double>& dzdZ);
		void move_into_dXdx(Vectors::ZonedVector<double>& dXdx);
		void move_into_dYdx(Vectors::ZonedVector<double>& dYdx);
		void move_into_dZdx(Vectors::ZonedVector<double>& dZdx);
		void move_into_dXdy(Vectors::ZonedVector<double>& dXdy);
		void move_into_dYdy(Vectors::ZonedVector<double>& dYdy);
		void move_into_dZdy(Vectors::ZonedVector<double>& dZdy);
		void move_into_dXdz(Vectors::ZonedVector<double>& dXdz);
		void move_into_dYdz(Vectors::ZonedVector<double>& dYdz);
		void move_into_dZdz(Vectors::ZonedVector<double>& dZdz);
		void move_into_b_x(Vectors::ZonedVector<double>& b_x);
		void move_into_b_y(Vectors::ZonedVector<double>& b_y);
		void move_into_b_z(Vectors::ZonedVector<double>& b_z);
		void move_into_chi(Vectors::ZonedVector<double>& chi);
		void move_into_grid_X(Vectors::ZonedVector<double>& grid_X);
		void move_into_grid_Y(Vectors::ZonedVector<double>& grid_Y);
		void move_into_grid_Z(Vectors::ZonedVector<double>& grid_Z);

		double interp_4d(const Vectors::ZonedVector<double>& vec,
			const int zone, const double t0, const double x0, const double y0,
			const double z0, const bool aligned = false) const;

		std::array<double, 3> interp_vec3(
			const Vectors::ZonedVector<double>& vX,
			const Vectors::ZonedVector<double>& vY,
			const Vectors::ZonedVector<double>& vZ, const int zone,
			const double t0, const double x0, const double y0,
			const double z0,
			const bool aligned = true) const;

		std::array<double, 3> interp_u(const int zone, const double t0,
			const double x0, const double y0, const double z0) const;

		double interp_te(const int zone, const double t0, const double x0,
			const double y0, const double z0) const;

		double interp_ti(const int zone, const double t0, const double x0,
			const double y0, const double z0) const;

		double interp_ne(const int zone, const double t0, const double x0,
			const double y0, const double z0) const;

		double interp_q_par_i(const int zone, const double t0,
			const double x0, const double y0, const double z0) const;

		double interp_q_par_e(const int zone, const double t0,
			const double x0, const double y0, const double z0) const;


		std::string check_dim(const int m_dim, const int in_dim, 
			const int dim_num);

		template <typename T>
		void set_dims(const Vectors::Vector4D<T>& v,
			const std::string_view data);

		void set_dims(const Vectors::ZonedVector<double>& v,
			const std::string_view data, const bool time_dependent,
			const bool corners = false);

#ifndef __CUDACC__
		void broadcast(MPI_Comm comm);
#endif

		BackgroundDevice to_device(int device_id = 0);

		std::size_t device_bytes() const;

		double interp_te();
	};

	void free_bkg(BackgroundDevice& bkg_d, int device_id = 0);
}
