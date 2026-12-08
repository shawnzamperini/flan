/**
* @file gkyl_geometry.h
*
* @brief The geometry of a Gkeyll background from the positions of its
*        grid nodes.
*/

#ifndef GKYL_GEOMETRY_H
#define GKYL_GEOMETRY_H

#include <array>
#include <vector>

#include "vectors.h"
#include "wall_face.h"

namespace GkylGeometry
{
	/**
	* Gkeyll's geometry types (its gkyl_geometry_id), as written in the
	* metadata of its geometry files. Only the tokamak and mirror ones,
	* whose nodes are (R, Z, phi), are supported.
	*/
	enum GeometryType
	{
		geometry_none = 0,
		geometry_tokamak = 1,
		geometry_mirror = 2,
		geometry_mapc2p = 3,
		geometry_fromfile = 4
	};

	/**
	* Positions of Gkeyll's grid nodes, as read_gkyl.py saves them.
	*/
	struct Nodes
	{
		int geometry_type {};		///< Gkeyll's geometry type
		std::array<std::vector<double>, 3> coords {};	///< Computational
								///< coordinates of the nodes in x, y, z
		Vectors::Vector4D<double> pos {};	///< (R, Z, phi) at each node,
								///< as (component, x, y, z)
	};

	/**
	* The geometry at Flan's grid points, built from the nodes.
	*
	* The vectors are Cartesian, with X = R cos(phi), Y = R sin(phi). Each
	* array is (1, x, y, z), one time slice, like the other time-
	* independent Gkeyll data. The tangent basis is in the order dX/dx,
	* dY/dx, dZ/dx, dX/dy, ..., dZ/dz, and the reciprocal basis dx/dX,
	* dx/dY, dx/dZ, dy/dX, ..., dz/dZ.
	*/
	struct Basis
	{
		std::array<Vectors::Vector4D<double>, 9> tang {};	///< e_x, e_y, e_z
		std::array<Vectors::Vector4D<double>, 9> recp {};	///< grad x, y, z
		Vectors::Vector4D<double> J {};		///< |e_x . (e_y x e_z)|
		Vectors::Vector3D<double> R {};		///< Major radius (m)
		Vectors::Vector3D<double> Z {};		///< Vertical position (m)
		Vectors::Vector3D<double> phi {};	///< Toroidal angle, continuous
											///< over the grid (rad)
		std::vector<int> split_cells {};	///< z cells the splines are
											///< split at (jumps)
		double max_dphi {};		///< Largest |phi change| over a z cell
		double dphi_dy {};		///< Mean phi change per unit y across
								///< the y period, at fixed x and z
		double dphi_dy_spread {};	///< Largest departure of the change
								///< across the y period from its mean
								///< (rad)
		int n_positive_J {};	///< Points where the triple product is > 0
		int n_negative_J {};	///< Points where it is < 0
		int n_negative_J_split {};	///< Of those, points in split cells
	};

	/**
	* Interpolating cubic spline through values at fixed knots, with
	* not-a-knot ends (a parabola through three knots, a line through two,
	* a constant for one). The linear system for the second derivatives
	* depends only on the knots, so it is factored once and reused for
	* every set of values.
	*/
	class Spline1D
	{
	private:
		std::vector<double> m_knots {};	///< Knot positions, increasing
		std::vector<double> m_lu {};	///< LU factors, row-major n x n
		std::vector<int> m_piv {};		///< Row pivots of the LU factors

	public:
		explicit Spline1D(std::vector<double> knots);

		std::vector<double> second_derivatives(const double* y,
			const int stride) const;

		double eval(const double* y, const int stride,
			const std::vector<double>& m2, const double t,
			const int nu) const;
	};

	std::vector<double> eval_axis(const std::vector<double>& data,
		std::array<int, 3>& dims, const int axis,
		const std::vector<double>& knots, const std::vector<double>& targets,
		const int nu, const std::vector<int>& split_cells = {});

	int unwrap_phi(Vectors::Vector4D<double>& pos);

	std::vector<int> find_jumps(const Vectors::Vector4D<double>& pos,
		const double ratio = 2.0);

	Basis basis_from_nodes(const Nodes& nodes, const std::vector<double>& x,
		const std::vector<double>& y, const std::vector<double>& z);

	Background::WallFace face_geometry(const Nodes& nodes,
		const std::array<std::vector<double>, 3>& edges, int face,
		double b_sign);

	/**
	* The magnetic flux through each field line's flux tube per unit dx dy,
	* C = |B| J / |e_z| (= J B^z), which is the same all along a field line
	* (see flux_tube_constant).
	*/
	struct FluxTube
	{
		std::vector<double> C {};	///< Per field line (x, y), x-major
		double spread {};			///< Median over the field lines of
									///< (upper - lower quartile) / median
									///< of C along them
	};

	FluxTube flux_tube_constant(const Basis& basis,
		const Vectors::Vector4D<double>& bmag);

	void flux_tube_b_n(Background::WallFace& wf, const FluxTube& tube,
		const Vectors::Vector4D<double>& bmag,
		const std::array<std::vector<double>, 3>& edges);
}

#endif
