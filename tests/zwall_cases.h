#pragma once
/*
* A test background whose z ends are walls of a curvilinear zone, as a
* Gkeyll background's targets are, for the sputtering and sheath tests on
* the CPU and the GPU.
*
* It is the slab (read_slab.cpp, the 5 cm box of 8 x 8 x 8 cells: x from
* 0 to 5 cm, y and z from -2.5 to 2.5 cm) with:
*
* - B at angle a to the x-y plane, 2 T (cos a, 0, sin a), and the plasma
*   flowing along B at 1e4 m/s, so onto the z max end, with E_par = b . E
*   for the push;
* - y periodic and both z ends "wall" faces;
* - a toroidal angle at every cell center (Background::get_tor_angle),
*   tor_phi below, so the push's angle (and the frame the wall normals are
*   turned to) changes across the faces;
* - the faces' geometry (Background::WallFace) by hand: flat plates at
*   z = -2.5 and 2.5 cm, with the normal into the plasma (n_R, n_phi,
*   n_Z) = (tilt, tilt / 2, +-1) normalized, the area of each cell face
*   dx dy and b . n from B and that normal. With tilt = 0 they are the true
*   plates; a tilt makes the normal turn with the angle, for checking that
*   the CPU and the GPU turn it the same way.
*/

#include <cmath>
#include <utility>
#include <vector>

#include "background.h"
#include "options.h"
#include "read_bkg.h"
#include "vectors.h"
#include "wall_face.h"
#include "zones.h"

namespace ZWall
{
	constexpr double half {0.025};	///< Half the box's side (m)
	constexpr int n {8};			///< Cells along each axis

	/// The toroidal angle given to the point (x, y, z) (rad)
	inline double tor_phi(const double x, const double y, const double z)
	{
		return 4.0 * x + 6.0 * y + 2.0 * z;
	}

	/// Slab options for the case, with W as the impurity
	inline Options::Options options()
	{
		Options::Options opts {};
		opts.set_imp_atom_num(74);
		opts.set_imp_num(1000);
		opts.set_bkg_source("slab");
		opts.set_slab_ne(1e19);
		opts.set_slab_te(20.0);
		opts.set_slab_ti(20.0);
		opts.set_slab_bmag(2.0);
		opts.set_slab_tmax(1e-5);
		return opts;
	}

	/**
	* The background (see the top of the file).
	*
	* @param angle_deg Angle between B and the plates (degrees).
	* @param tilt The normals' tilt (0 for the true plates).
	*/
	inline Background::Background background(const double angle_deg = 30.0,
		const double tilt = 0.0)
	{
		Background::Background bkg {Background::read_bkg(options())};
		const double a {angle_deg * 3.14159265358979323846 / 180.0};
		const double bx {std::cos(a)};
		const double bz {std::sin(a)};

		// B and the flow along it
		auto fill = [&](const Vectors::ZonedVector<double>& like,
			const double value)
		{
			Vectors::ZonedVector<double> v {like};
			for (auto& x : v.get_data()) x = value;
			return v;
		};
		auto bX {fill(bkg.get_bX(), 2.0 * bx)};
		auto bY {fill(bkg.get_bY(), 0.0)};
		auto bZ {fill(bkg.get_bZ(), 2.0 * bz)};
		auto uX {fill(bkg.get_uX(), 1e4 * bx)};
		auto uY {fill(bkg.get_uY(), 0.0)};
		auto uZ {fill(bkg.get_uZ(), 1e4 * bz)};
		bkg.move_into_bX(bX);
		bkg.move_into_bY(bY);
		bkg.move_into_bZ(bZ);
		bkg.move_into_uX(uX);
		bkg.move_into_uY(uY);
		bkg.move_into_uZ(uZ);

		// E_par = b . E, which the push reads on a background with a
		// toroidal angle at its points (rotated_interp_hd.h)
		const int nt {static_cast<int>(bkg.get_times().size())};
		Vectors::Vector4D<double> epar(nt, n, n, n);
		for (int t {}; t < nt; ++t)
			for (int i {}; i < n; ++i)
				for (int j {}; j < n; ++j)
					for (int k {}; k < n; ++k)
					{
						epar(t, i, j, k) = bx * bkg.get_eX()(0, t, i, j, k)
							+ bz * bkg.get_eZ()(0, t, i, j, k);
					}
		bkg.move_into_epar(epar);

		// y periodic, the z ends walls
		Zones::Zones zones {bkg.get_zones()};
		zones.set_face(0, Zones::ymin, 0);
		zones.set_face(0, Zones::ymax, 0);
		zones.set_face(0, Zones::zmin, Zones::face_wall);
		zones.set_face(0, Zones::zmax, Zones::face_wall);
		const auto gx {zones.get_grid_x(0)};
		const auto gy {zones.get_grid_y(0)};
		const auto gz {zones.get_grid_z(0)};
		bkg.move_into_zones(zones);

		// The toroidal angle at the cell centers
		Vectors::Vector3D<double> ang(n, n, n);
		for (int i {}; i < n; ++i)
			for (int j {}; j < n; ++j)
				for (int k {}; k < n; ++k)
				{
					ang(i, j, k) = tor_phi(0.5 * (gx[i] + gx[i + 1]),
						0.5 * (gy[j] + gy[j + 1]), 0.5 * (gz[k] + gz[k + 1]));
				}
		bkg.move_into_tor_angle(ang);

		// The plates
		std::vector<Background::WallFace> faces {};
		for (const int f : {Zones::zmin, Zones::zmax})
		{
			const double into {f == Zones::zmin ? 1.0 : -1.0};
			const double z {f == Zones::zmin ? gz.front() : gz.back()};
			const double len {std::sqrt(1.25 * tilt * tilt + 1.0)};
			Background::WallFace wf {};
			wf.zone = 0;
			wf.face = f;
			wf.n1 = n;
			wf.n2 = n;
			for (int c1 {}; c1 <= n; ++c1)
				for (int c2 {}; c2 <= n; ++c2)
				{
					wf.corner_R.push_back(gx[c1]);
					wf.corner_Z.push_back(z);
					wf.corner_phi.push_back(0.0);
				}
			for (int i {}; i < n; ++i)
				for (int j {}; j < n; ++j)
				{
					wf.R.push_back(0.5 * (gx[i] + gx[i + 1]));
					wf.Z.push_back(z);
					wf.phi.push_back(0.0);
					wf.n_R.push_back(tilt / len);
					wf.n_phi.push_back(0.5 * tilt / len);
					wf.n_Z.push_back(into / len);
					wf.area.push_back((gx[i + 1] - gx[i])
						* (gy[j + 1] - gy[j]));
					wf.b_n.push_back((bx * tilt + bz * into) / len);
				}
			faces.push_back(std::move(wf));
		}
		bkg.set_wall_faces(std::move(faces));
		return bkg;
	}
}
