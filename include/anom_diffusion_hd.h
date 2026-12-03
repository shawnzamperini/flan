#pragma once
/**
* @file anom_diffusion_hd.h
*
* @brief The directions of the anomalous cross-field diffusion, shared by
*        the CPU and the GPU (see host_device.h).
*
* On a steady background there is no turbulent E x B transport, so charged
* impurities are random walked across the field to stand in for it, with a
* coefficient for each of two directions perpendicular to B:
*
* - radial, r = (g - (b.g) b) / |g - (b.g) b|, with g the gradient of the
*   background's flux-surface label (Background::get_radial_coord) and b
*   the unit vector along B;
* - binormal, b x r: within the flux surface and across B.
*
* The directions are worked out from B and the reciprocal basis vectors
* (dxdX, ...) the background already has, so they need nothing new from
* the files. Only the lines matter, not which way along them r points,
* since the walk is symmetric and the diffusion tensor D_r r r + D_b
* (b x r)(b x r) doesn't change when r does.
*
* The directions, and the geometric drift that goes with them (see
* AnomDiffusion::Diffusion in anom_diffusion.h), are worked out once per
* cell at the start of a run and stored as computational components, so a
* step only interpolates them at the particle (interp_cells) and adds them
* up (displacement, step_one). Those are here too, so the CPU and GPU
* steps are the same code.
*
* The functions take plain arrays and views so the GPU kernels can call
* them as they are.
*/

#include <cmath>
#include <cstddef>

#include "gpu_real.h"
#include "host_device.h"
#include "interp_hd.h"
#include "zones_hd.h"

namespace AnomDiffusion
{
	/**
	* Copies the Cartesian gradient of one computational coordinate out of
	* the nine reciprocal basis components.
	*
	* @param recp The reciprocal basis in the order Boris::interp_recp
	*        returns it: dxdX, dxdY, dxdZ, dydX, dydY, dydZ, dzdX, dzdY,
	*        dzdZ.
	* @param coord Which coordinate: 0 for x, 1 for y, 2 for z (the
	*        background's radial_coord).
	* @param grad Set to (d coord/dX, d coord/dY, d coord/dZ).
	*/
	FLAN_HD inline void coord_gradient(const double* recp, const int coord,
		double* grad)
	{
		for (int j {}; j < 3; ++j) grad[j] = recp[3 * coord + j];
	}

	/**
	* The radial and binormal unit vectors at a point.
	*
	* The radial direction is the part of the flux-surface label's gradient
	* across B, so it is perpendicular to B even where the label's surfaces
	* aren't exactly field aligned (e.g., the straight slab's Y with the
	* field turned by slab_b_angle, or interpolation between cells). The
	* binormal is b x r, which makes (r, b x r, b) a right-handed set of
	* unit vectors.
	*
	* @param b Magnetic field, or its direction (needn't be a unit vector).
	* @param grad Gradient of the flux-surface label (coord_gradient).
	* @param r_hat Set to the radial unit vector.
	* @param binorm_hat Set to the binormal unit vector, b x r.
	* @return false, with both vectors set to 0, if B is zero or the
	*         gradient has (to rounding) no part across B; true otherwise.
	*/
	FLAN_HD inline bool radial_dirs(const double* b, const double* grad,
		double* r_hat, double* binorm_hat)
	{
		for (int j {}; j < 3; ++j) {r_hat[j] = 0.0; binorm_hat[j] = 0.0;}

		const double bmag {std::sqrt(b[0] * b[0] + b[1] * b[1]
			+ b[2] * b[2])};
		const double gmag {std::sqrt(grad[0] * grad[0] + grad[1] * grad[1]
			+ grad[2] * grad[2])};
		if (!(bmag > 0.0) || !(gmag > 0.0)) return false;

		double bh[3];
		for (int j {}; j < 3; ++j) bh[j] = b[j] / bmag;

		// Remove the part of the gradient along B
		const double g_par {bh[0] * grad[0] + bh[1] * grad[1]
			+ bh[2] * grad[2]};
		double r[3];
		for (int j {}; j < 3; ++j) r[j] = grad[j] - g_par * bh[j];
		const double rmag {std::sqrt(r[0] * r[0] + r[1] * r[1]
			+ r[2] * r[2])};

		// A gradient along B (to rounding) has no radial direction: the
		// label isn't a flux surface label there
		if (!(rmag > 1e-12 * gmag)) return false;

		for (int j {}; j < 3; ++j) r_hat[j] = r[j] / rmag;
		binorm_hat[0] = bh[1] * r_hat[2] - bh[2] * r_hat[1];
		binorm_hat[1] = bh[2] * r_hat[0] - bh[0] * r_hat[2];
		binorm_hat[2] = bh[0] * r_hat[1] - bh[1] * r_hat[0];
		return true;
	}

	/// Number of fields in a DiffusionView
	inline constexpr int num_fields {12};

	/**
	* The per-cell fields of the anomalous diffusion, as plain pointers so
	* a kernel can take it as it is. Each field is the flat data of a
	* ZonedVector with leading dimension 1, laid out for the zones (see
	* Zones::flat_index). Each is the computational component of a
	* Cartesian vector, i.e., grad x . v for x (and likewise y, z), so a
	* Cartesian displacement times it is the change of that coordinate.
	* In order:
	*
	* - 0-2: the radial unit vector r (x, y, z components);
	* - 3-5: the binormal unit vector b x r;
	* - 6-8: div(r r), the geometric drift per unit D_r (in Cartesian
	*   terms 1/m: times D_r it's a velocity);
	* - 9-11: div((b x r)(b x r)), the same per unit D_b.
	*
	* A cell without directions (radial_dirs false) has all zeros, so a
	* particle there isn't moved.
	*
	* @tparam T The fields' type: double on the CPU, GpuReal on the GPU.
	*/
	template <typename T>
	struct DiffusionViewT
	{
		const T* f[num_fields];	///< The fields, in the order above
		double D_r;		///< Radial coefficient (m^2/s)
		double D_b;		///< Binormal coefficient (m^2/s)
	};

	/// The CPU's view, of the fields in double
	using DiffusionView = DiffusionViewT<double>;

	/// The GPU's view, of the fields in GpuReal (Diffusion::to_device)
	using DiffusionViewDevice = DiffusionViewT<GpuReal>;

	/**
	* Interpolates N per-cell fields (leading dimension 1) at a point,
	* trilinearly between the centers of the cells that bracket it. Uses
	* the zones' brackets, which continue into the ghost cells across a
	* face shared with another zone, and weights clamped to [0, 1], so a
	* point past the last centers (e.g., one that has just stepped out of
	* the zone) takes the edge values rather than extrapolating. The cell
	* indices the particle carries aren't used, so they needn't be up to
	* date.
	*
	* @tparam N Number of fields.
	* @param fields Flat data of each field.
	* @param zones The zones.
	* @param zone Zone the point is in.
	* @param x Computational x of the point.
	* @param y Computational y of the point.
	* @param z Computational z of the point.
	* @param[out] out Interpolated value of each field (N values).
	*
	* @tparam T The fields' type, and the sums': the weights are found in
	*         double, from the double position, and rounded to T.
	*/
	template <int N, typename T>
	FLAN_HD inline void interp_cells(const T* const* fields,
		const Zones::ZonesView& zones, const int zone, const double x,
		const double y, const double z, T* out)
	{
		const double c[3] {x, y, z};
		Zones::IndexPair p[3];
		double w[3];
		for (int d {}; d < 3; ++d)
		{
			p[d] = Zones::bracket(zones, zone, d, c[d]);
			w[d] = Utilities::bracket_weight(c[d],
				Zones::center(zones, zone, d, p[d].lo),
				Zones::center(zones, zone, d, p[d].hi));
		}

		for (int n {}; n < N; ++n) out[n] = T(0);
		for (int a {}; a < 2; ++a)
		{
			const T wa {static_cast<T>(a ? w[0] : 1.0 - w[0])};
			if (wa == T(0)) continue;
			for (int b {}; b < 2; ++b)
			{
				const T wab {wa * static_cast<T>(b ? w[1] : 1.0 - w[1])};
				if (wab == T(0)) continue;
				for (int cc {}; cc < 2; ++cc)
				{
					const T wabc {wab * static_cast<T>(cc ? w[2] : 1.0 - w[2])};
					if (wabc == T(0)) continue;
					const std::size_t idx {Zones::flat_index(zones, 1, zone,
						0, a ? p[0].hi : p[0].lo, b ? p[1].hi : p[1].lo,
						cc ? p[2].hi : p[2].lo)};
					for (int n {}; n < N; ++n)
						out[n] += wabc * fields[n][idx];
				}
			}
		}
	}

	/**
	* The computational displacement of one particle in one time step,
	* from the fields at its position:
	*
	*     dc = xi_r sqrt(2 D_r dt) r + xi_b sqrt(2 D_b dt) (b x r)
	*          + (D_r div(r r) + D_b div((b x r)(b x r))) dt
	*
	* The random part is the walk across the field, the last the drift
	* that makes the walk match div(D grad_perp n) where the directions
	* change in space (see "Anomalous diffusion" in the physics docs, impurity-transport.md).
	*
	* @param v The fields at the particle (num_fields values, in the
	*        DiffusionView order).
	* @param D_r Radial coefficient (m^2/s).
	* @param D_b Binormal coefficient (m^2/s).
	* @param dt Time step (s).
	* @param xi_r Standard normal sample for the radial step.
	* @param xi_b Standard normal sample for the binormal step.
	* @param[out] dc Displacement in x, y and z.
	*
	* @tparam T The fields' and the arithmetic's type (DiffusionViewT).
	*         The coefficients and dt stay double; products of them are
	*         formed in double, then rounded to T.
	*/
	template <typename T>
	FLAN_HD inline void displacement(const T* v, const double D_r,
		const double D_b, const double dt, const T xi_r,
		const T xi_b, T* dc)
	{
		const T s_r {xi_r * FlanMath::sqrt(static_cast<T>(2.0 * D_r * dt))};
		const T s_b {xi_b * FlanMath::sqrt(static_cast<T>(2.0 * D_b * dt))};
		const T D_r_t {static_cast<T>(D_r)};
		const T D_b_t {static_cast<T>(D_b)};
		const T dt_t {static_cast<T>(dt)};
		for (int c {}; c < 3; ++c)
		{
			dc[c] = s_r * v[c] + s_b * v[3 + c]
				+ (D_r_t * v[6 + c] + D_b_t * v[9 + c]) * dt_t;
		}
	}

	/**
	* The computational displacement of one particle in one time step:
	* interpolates the fields at its position and calls displacement.
	*
	* @param d The fields and coefficients.
	* @param zones The zones.
	* @param zone Zone the particle is in.
	* @param x Computational x of the particle.
	* @param y Computational y of the particle.
	* @param z Computational z of the particle.
	* @param dt Time step (s).
	* @param xi_r Standard normal sample for the radial step (unused, and
	*        may be anything, if D_r is 0).
	* @param xi_b Standard normal sample for the binormal step (likewise).
	* @param[out] dc Displacement in x, y and z.
	*
	* @tparam T The fields' and the arithmetic's type (DiffusionViewT).
	*/
	template <typename T>
	FLAN_HD inline void step_one(const DiffusionViewT<T>& d,
		const Zones::ZonesView& zones, const int zone, const double x,
		const double y, const double z, const double dt, const T xi_r,
		const T xi_b, T* dc)
	{
		T v[num_fields];
		interp_cells<num_fields>(d.f, zones, zone, x, y, z, v);
		displacement(v, d.D_r, d.D_b, dt, d.D_r > 0.0 ? xi_r : T(0),
			d.D_b > 0.0 ? xi_b : T(0), dc);
	}
}
