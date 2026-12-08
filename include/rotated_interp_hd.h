#pragma once
/**
* @file rotated_interp_hd.h
*
* @brief Interpolation of Cartesian vectors on a background whose points
*        lie at different toroidal angles (Gkeyll), shared by the CPU and
*        the GPU (see host_device.h).
*
* The Cartesian components of a vector field turn with the toroidal angle
* phi: the same field one radian further around the torus has its (X, Y)
* part turned by one radian about Z. On a Gkeyll grid the points around a
* particle can be a radian or more apart in phi, so interpolating Cartesian
* components directly blends vectors pointing in different directions and
* shortens and tilts the result. Here each corner's (X, Y) part is first
* turned about Z from its own phi (Background::Background::get_tor_angle)
* to the particle's, which is interpolated from the same corners. The
* toroidal angle of the points is continuous over the grid and Gkeyll
* backgrounds have no ghost cells, so the corners never straddle a jump
* in phi.
*
* The electric field gets one more step. Its parallel part is thousands of
* times smaller than its perpendicular (mostly radial) part, so even a
* small tilt between the interpolated b and E would swamp it. E_par is
* interpolated on its own as a scalar, E_perp = E - E_par b at each corner
* as a vector, and at the particle E = E_perp + E_par b, with any part of
* E_perp along the interpolated b removed.
*
* The corners are the GPU stencil's (Interpolate::InterpolationStencil):
* the eight cell centers around the point, ordered by (x, y, z) offset as
* 000, 001, 010, 011, 100, 101, 110, 111, with the weights clamped as in
* Utilities::trilinear_box.
*/

#include <cstddef>

#include "gpu_real.h"
#include "host_device.h"
#include "utilities_hd.h"
#include "zones_hd.h"


namespace RotatedInterp
{
	/**
	* The eight corners around a point and the box of cell centers they
	* span.
	*/
	struct Box
	{
		int local[8];	///< Corner indices within a frame of the zone,
						///< ordered 000, 001, ..., 111 by (x, y, z) offset
		double x0;		///< x of corner 000
		double y0;		///< y of corner 000
		double z0;		///< z of corner 000
		double dx;		///< x from corner 000 to the 1xx corners (may be
						///< negative)
		double dy;		///< Same for y
		double dz;		///< Same for z
	};

	/**
	* Fills in a box from the two cells bracketing the point in each
	* dimension (either may be the lower one).
	*
	* @param zones The zones.
	* @param zone Zone the point is in.
	* @param i0 x index of corner 000.
	* @param i1 x index of the 1xx corners.
	* @param j0 y index of corner 000.
	* @param j1 y index of the x1x corners.
	* @param k0 z index of corner 000.
	* @param k1 z index of the xx1 corners.
	* @param[out] b The box.
	*/
	FLAN_HD inline void build_box(const Zones::ZonesView& zones,
		const int zone, const int i0, const int i1, const int j0,
		const int j1, const int k0, const int k1, Box& b)
	{
		// Strides of a frame of the zone, ghost cells included (as
		// Zones::flat_index)
		const int g {zones.ghost};
		const int pz {zones.n[2][zone] + 2 * g};
		const int pyz {(zones.n[1][zone] + 2 * g) * pz};
		const int a0 {(i0 + g) * pyz};
		const int a1 {(i1 + g) * pyz};
		const int c0 {(j0 + g) * pz};
		const int c1 {(j1 + g) * pz};
		b.local[0] = a0 + c0 + k0 + g;
		b.local[1] = a0 + c0 + k1 + g;
		b.local[2] = a0 + c1 + k0 + g;
		b.local[3] = a0 + c1 + k1 + g;
		b.local[4] = a1 + c0 + k0 + g;
		b.local[5] = a1 + c0 + k1 + g;
		b.local[6] = a1 + c1 + k0 + g;
		b.local[7] = a1 + c1 + k1 + g;
		b.x0 = Zones::center(zones, zone, 0, i0);
		b.y0 = Zones::center(zones, zone, 1, j0);
		b.z0 = Zones::center(zones, zone, 2, k0);
		b.dx = Zones::center(zones, zone, 0, i1) - b.x0;
		b.dy = Zones::center(zones, zone, 1, j1) - b.y0;
		b.dz = Zones::center(zones, zone, 2, k1) - b.z0;
	}

	/**
	* Start of a frame of a zone in flat ZonedVector data.
	*
	* @param zones The zones.
	* @param dim1 Frames in the data (1 for the geometry).
	* @param zone Zone.
	* @param t Frame.
	* @return Index of the frame's first value.
	*/
	FLAN_HD inline std::size_t frame_base(const Zones::ZonesView& zones,
		const int dim1, const int zone, const int t)
	{
		const std::size_t cells {zones.cell_offset[zone + 1]
			- zones.cell_offset[zone]};
		return static_cast<std::size_t>(dim1) * zones.cell_offset[zone]
			+ static_cast<std::size_t>(t) * cells;
	}

	/**
	* Trilinear interpolation of corner values in the box.
	*
	* @tparam T Type the interpolation is done in.
	* @param b The box.
	* @param v Values at the corners, in the box's order.
	* @param x x of the point.
	* @param y y of the point.
	* @param z z of the point.
	* @return Interpolated value.
	*/
	template <typename T>
	FLAN_HD inline T tri(const Box& b, const T v[8], const double x,
		const double y, const double z)
	{
		return Utilities::trilinear_box(b.x0, b.y0, b.z0, b.dx, b.dy, b.dz,
			v[0], v[4], v[2], v[6], v[1], v[5], v[3], v[7], x, y, z);
	}

	/**
	* The turn from each corner's toroidal angle to the point's, as its
	* cosine and sine. The point's angle is interpolated from the corners'.
	*
	* @tparam R Type of the stored angles.
	* @tparam T Type the interpolation is done in.
	* @param ang Toroidal angle of the points (flat 3D data, dim1 = 1).
	* @param base Start of the zone in ang (frame_base with dim1 = 1).
	* @param b The box.
	* @param x x of the point.
	* @param y y of the point.
	* @param z z of the point.
	* @param[out] cs cos(phi_point - phi_corner) at each corner.
	* @param[out] sn sin(phi_point - phi_corner) at each corner.
	*/
	template <typename R, typename T>
	FLAN_HD inline void corner_turns(const R* ang, const std::size_t base,
		const Box& b, const double x, const double y, const double z,
		T cs[8], T sn[8])
	{
		T a[8];
		for (int c {}; c < 8; ++c)
			a[c] = static_cast<T>(ang[base + b.local[c]]);
		const T ap {tri(b, a, x, y, z)};
		for (int c {}; c < 8; ++c)
		{
			cs[c] = FlanMath::cos(ap - a[c]);
			sn[c] = FlanMath::sin(ap - a[c]);
		}
	}

	/**
	* Interpolates a Cartesian vector in one frame, each corner turned to
	* the point's toroidal angle first.
	*
	* @tparam R Type of the stored values.
	* @tparam T Type the interpolation is done in.
	* @param vX X component (flat data).
	* @param vY Y component.
	* @param vZ Z component.
	* @param base Start of the frame (frame_base).
	* @param b The box.
	* @param cs From corner_turns.
	* @param sn From corner_turns.
	* @param x x of the point.
	* @param y y of the point.
	* @param z z of the point.
	* @param[out] out The vector at the point.
	*/
	template <typename R, typename T>
	FLAN_HD inline void vec_frame(const R* vX, const R* vY, const R* vZ,
		const std::size_t base, const Box& b, const T cs[8], const T sn[8],
		const double x, const double y, const double z, T out[3])
	{
		T cx[8], cy[8], cz[8];
		for (int c {}; c < 8; ++c)
		{
			const T px {static_cast<T>(vX[base + b.local[c]])};
			const T py {static_cast<T>(vY[base + b.local[c]])};
			cx[c] = cs[c] * px - sn[c] * py;
			cy[c] = sn[c] * px + cs[c] * py;
			cz[c] = static_cast<T>(vZ[base + b.local[c]]);
		}
		out[0] = tri(b, cx, x, y, z);
		out[1] = tri(b, cy, x, y, z);
		out[2] = tri(b, cz, x, y, z);
	}

	/**
	* Pointers to the push's fields, flat 4D data.
	*
	* @tparam R Type of the stored values.
	*/
	template <typename R>
	struct PushFields
	{
		const R* bX;	///< Magnetic field, X component (T)
		const R* bY;	///< Y component
		const R* bZ;	///< Z component
		const R* bmag;	///< Magnitude (T)
		const R* eX;	///< Electric field, X component (V/m)
		const R* eY;	///< Y component
		const R* eZ;	///< Z component
		const R* epar;	///< Parallel electric field b . E (V/m)
	};

	/// Number of values push_frame gives
	inline constexpr int n_push {9};

	/**
	* The push's fields in one frame: B turned to the point, |B|, E_perp
	* turned to the point, |E_perp| and E_par, interpolated.
	*
	* @tparam R Type of the stored values.
	* @tparam T Type the interpolation is done in.
	* @param f The fields.
	* @param base Start of the frame (frame_base).
	* @param b The box.
	* @param cs From corner_turns.
	* @param sn From corner_turns.
	* @param x x of the point.
	* @param y y of the point.
	* @param z z of the point.
	* @param[out] out B (3), |B|, E_perp (3), |E_perp|, E_par.
	*/
	template <typename R, typename T>
	FLAN_HD inline void push_frame(const PushFields<R>& f,
		const std::size_t base, const Box& b, const T cs[8], const T sn[8],
		const double x, const double y, const double z, T out[n_push])
	{
		T bx[8], by[8], bz[8], bm[8], ex[8], ey[8], ez[8], em[8], ep[8];
		for (int c {}; c < 8; ++c)
		{
			const std::size_t n {base + b.local[c]};
			const T Bx {static_cast<T>(f.bX[n])};
			const T By {static_cast<T>(f.bY[n])};
			const T Bz {static_cast<T>(f.bZ[n])};
			const T Bl {FlanMath::sqrt(Bx * Bx + By * By + Bz * Bz)};
			const T par {static_cast<T>(f.epar[n])};

			// E_perp = E - E_par b at the corner, in its own frame
			const T s {Bl > T(0) ? par / Bl : T(0)};
			const T Ex {static_cast<T>(f.eX[n]) - s * Bx};
			const T Ey {static_cast<T>(f.eY[n]) - s * By};
			const T Ez {static_cast<T>(f.eZ[n]) - s * Bz};

			// Turned to the point
			bx[c] = cs[c] * Bx - sn[c] * By;
			by[c] = sn[c] * Bx + cs[c] * By;
			bz[c] = Bz;
			bm[c] = static_cast<T>(f.bmag[n]);
			ex[c] = cs[c] * Ex - sn[c] * Ey;
			ey[c] = sn[c] * Ex + cs[c] * Ey;
			ez[c] = Ez;
			em[c] = FlanMath::sqrt(Ex * Ex + Ey * Ey + Ez * Ez);
			ep[c] = par;
		}
		out[0] = tri(b, bx, x, y, z);
		out[1] = tri(b, by, x, y, z);
		out[2] = tri(b, bz, x, y, z);
		out[3] = tri(b, bm, x, y, z);
		out[4] = tri(b, ex, x, y, z);
		out[5] = tri(b, ey, x, y, z);
		out[6] = tri(b, ez, x, y, z);
		out[7] = tri(b, em, x, y, z);
		out[8] = tri(b, ep, x, y, z);
	}

	/**
	* B and E at the point from the interpolated values of push_frame
	* (blended in time).
	*
	* B is rescaled to the interpolated |B| (the push does this for every
	* background, see Boris::push_one_cpu). E_perp loses any part along
	* the interpolated b and is rescaled to the interpolated |E_perp|, and
	* E = E_perp + E_par b, so b . E is exactly the interpolated E_par.
	*
	* @tparam T Type of the values.
	* @param v From push_frame.
	* @param[out] B Magnetic field (T), with |B| as the fourth value.
	* @param[out] E Electric field (V/m), with |E| as the fourth value.
	*/
	template <typename T>
	FLAN_HD inline void assemble(const T v[n_push], T B[4], T E[4])
	{
		const T bl {FlanMath::sqrt(v[0] * v[0] + v[1] * v[1]
			+ v[2] * v[2])};
		T bh[3] {T(0), T(0), T(0)};
		if (bl > T(0))
		{
			for (int k {}; k < 3; ++k) bh[k] = v[k] / bl;
		}
		for (int k {}; k < 3; ++k) B[k] = bh[k] * v[3];
		B[3] = v[3];

		const T along {bh[0] * v[4] + bh[1] * v[5] + bh[2] * v[6]};
		T ep[3];
		for (int k {}; k < 3; ++k) ep[k] = v[4 + k] - along * bh[k];
		const T el {FlanMath::sqrt(ep[0] * ep[0] + ep[1] * ep[1]
			+ ep[2] * ep[2])};
		const T scale {el > T(0) ? v[7] / el : T(0)};
		for (int k {}; k < 3; ++k) E[k] = ep[k] * scale + v[8] * bh[k];
		E[3] = FlanMath::sqrt(E[0] * E[0] + E[1] * E[1] + E[2] * E[2]);
	}

}  // namespace RotatedInterp
