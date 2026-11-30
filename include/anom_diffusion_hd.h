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
* Everything is Cartesian (X, Y, Z). The functions take plain arrays so
* the GPU kernels can call them as they are.
*/

#include <cmath>

#include "host_device.h"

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
}
