/**
* @file zones.h
*
* @brief Header file for zones.cpp
*/

#pragma once

#include <array>
#include <utility>
#include <vector>

#include "vectors.h"
#include "zones_hd.h"

#ifndef __CUDACC__
#include "mpi.h"
#endif

namespace Zones
{
	/// A cell of a zone. i, j and k may be ghost cell indices.
	struct Cell
	{
		int zone {};
		int i {};
		int j {};
		int k {};

		bool operator==(const Cell& other) const
		{
			return zone == other.zone && i == other.i && j == other.j
				&& k == other.k;
		}
	};

	/// A ghost cell and the interior cells its value is the average of
	struct GhostCell
	{
		Cell ghost {};
		std::vector<Cell> sources {};
	};

	/**
	* The flat arrays behind the host's ZonesView (see Zones::view), built
	* from the nested vectors in Zones whenever the zones change.
	*
	* Copying one points the copy's view at the copy's own arrays. Moving
	* one keeps the arrays' buffers, so the view stays valid.
	*/
	class FlatZones
	{
	public:
		int nzones {};
		int ghost {};
		std::array<std::vector<int>, 3> n {};
		std::vector<int> faces {};
		std::array<std::vector<int>, 3> center_offset {};
		std::array<std::vector<double>, 3> centers {};
		std::array<std::vector<int>, 3> edge_offset {};
		std::array<std::vector<double>, 3> edges {};
		std::vector<std::size_t> cell_offset {};
		std::vector<int> flags {};
		std::vector<double> y_turn {};
		std::vector<long long> z_shift_offset {};
		std::vector<double> z_shift {};
		std::vector<int> core_offset {};
		std::vector<int> core_zones {};

		FlatZones() = default;
		FlatZones(const FlatZones& other);
		FlatZones& operator=(const FlatZones& other);
		FlatZones(FlatZones&& other) noexcept = default;
		FlatZones& operator=(FlatZones&& other) noexcept = default;

		void refresh_view();

		const ZonesView& view() const {return m_view;}

	private:
		ZonesView m_view {};	///< Pointers into the arrays above
	};

	/**
	* Describes how the simulation volume is split into logically
	* rectangular zones and how the zones connect.
	*
	* Each zone has its own computational grid (cell centers and edges in x,
	* y and z). Each face of a zone has a code: a value >= 0 is the zone
	* across that face, where the zone itself means the face is periodic,
	* and a negative value is one of the face_* boundary codes. Zones that
	* share a face share it entirely and have the same cell indices along
	* it, so a particle crossing a face only needs its coordinate shifted.
	*
	* A Gkeyll background is a single zone whose faces come from the
	* *bound_type options. A SOLEDGE3X background has one zone per
	* SOLEDGE3X zone. See zones.cpp for the member function docs.
	*/
	class Zones
	{
	private:
		int m_ghost {};		///< Ghost cells on each side of every zone
		std::vector<std::vector<double>> m_x {};		///< x cell centers
		std::vector<std::vector<double>> m_y {};		///< y cell centers
		std::vector<std::vector<double>> m_z {};		///< z cell centers
		std::vector<std::vector<double>> m_grid_x {};	///< x cell edges
		std::vector<std::vector<double>> m_grid_y {};	///< y cell edges
		std::vector<std::vector<double>> m_grid_z {};	///< z cell edges
		std::array<std::vector<int>, num_faces> m_faces {};	///< Face codes

		/// Each zone's toroidal shift of the field line, zShift(x, y), on
		/// its cells including the ghost cells (see set_z_shift). Empty
		/// for zones without one.
		std::vector<std::vector<double>> m_z_shift {};

		/// 1 for zones whose z is the toroidal angle in radians (see
		/// set_toroidal), 0 otherwise. Empty if no zone is.
		std::vector<int> m_toroidal {};

		/// 1 for zones whose x, y and z are the Cartesian X, Y and Z in
		/// meters (see set_cartesian), 0 otherwise. Empty if no zone is.
		std::vector<int> m_cartesian {};

		/// Toroidal angle per unit y of zones whose periodic y faces join
		/// points a wedge apart around the torus (see set_y_turn), 0
		/// otherwise. Empty if no zone has one.
		std::vector<double> m_y_turn {};

		/// Every ghost cell and its sources, built by fill_ghosts the first
		/// time it's needed and cleared whenever the zones change
		mutable std::vector<GhostCell> m_ghost_cells {};

		/// The grids as flat arrays, for view() and to_device
		FlatZones m_flat {};

		void rebuild_flat();

		double step_to_center(const int zone, const int dim, int i) const;

		bool in_range(const Cell& cell, const int dim) const;

		bool step_across(Cell& cell, const std::array<int, 3>& order,
			const int ndims) const;

		void build_ghost_cells() const;

	public:

		Zones();

		explicit Zones(int ghost);

		int add_zone(std::vector<double> x, std::vector<double> y,
			std::vector<double> z, std::vector<double> grid_x,
			std::vector<double> grid_y, std::vector<double> grid_z);

		void set_face(const int zone, const Face face, const int code);

		int get_face(const int zone, const Face face) const;

		int get_nzones() const;

		int get_ghost() const;

		int get_nx(const int zone) const;

		int get_ny(const int zone) const;

		int get_nz(const int zone) const;

		std::vector<int> get_nx_all() const;

		std::vector<int> get_ny_all() const;

		std::vector<int> get_nz_all() const;

		const std::vector<double>& get_x(const int zone) const;

		const std::vector<double>& get_y(const int zone) const;

		const std::vector<double>& get_z(const int zone) const;

		const std::vector<double>& get_grid_x(const int zone) const;

		const std::vector<double>& get_grid_y(const int zone) const;

		const std::vector<double>& get_grid_z(const int zone) const;

		double get_x_min(const int zone) const;

		double get_x_max(const int zone) const;

		double get_y_min(const int zone) const;

		double get_y_max(const int zone) const;

		double get_z_min(const int zone) const;

		double get_z_max(const int zone) const;

		int get_n(const int zone, const int dim) const;

		double get_min(const int zone, const int dim) const;

		double get_max(const int zone, const int dim) const;

		std::vector<int> get_core_zones() const;

		std::vector<int> get_core_zones(const Face face) const;

		const std::vector<double>& get_centers(const int zone,
			const int dim) const;

		double center(const int zone, const int dim, int i) const;

		const ZonesView& view() const;

		ZonesView to_device(int device_id) const;

		std::size_t device_bytes() const;

		int neighbor_index(const int zone, const int dim, const double coord,
			const int idx) const;

		std::pair<int, int> bracket(const int zone, const int dim,
			const double coord) const;

		void validate() const;

		void set_z_shift(const int zone, std::vector<double> table);

		bool has_z_shift(const int zone) const;

		double z_shift(const int zone, const int i, const int j) const;

		double z_period(const int zone) const;

		double wrap_z(const int zone, const double z) const;

		void set_toroidal(const int zone);

		bool is_toroidal(const int zone) const;

		void set_cartesian(const int zone);

		bool is_cartesian(const int zone) const;

		void set_y_turn(const int zone, const double dphi_dy);

		double y_turn(const int zone) const;

		bool is_wedge(const int zone) const;

		bool any_wedge() const;

		std::vector<Cell> resolve_cell(const Cell& cell) const;

		const std::vector<GhostCell>& get_ghost_cells() const;

		template <typename T>
		void fill_ghosts(Vectors::ZonedVector<T>& v) const;

		template <typename T>
		void fill_ghosts(Vectors::ZonedVector<T>& vX,
			Vectors::ZonedVector<T>& vY, const double phi_sign) const;

#ifndef __CUDACC__
		void broadcast(MPI_Comm comm);
#endif
	};

	int face_from_bound_type(const int bound_type, const int zone);

	void free_zones(ZonesView& v, int device_id);
}
