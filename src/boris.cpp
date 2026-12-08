/**
* @file  boris.cpp
*
* @brief Implementation of Boris algorithm for calculating the Lorentz force 
*        on a particle and updating its velocity.
*
* The velocity is updated in Cartesian space (vX, vY, vZ) using the electric
* and magnetic fields interpolated to the particle location. The velocity in
* computational coordinates (vx, vy, vz) is then found from the reciprocal
* basis vectors, which is what is used to move the particle.
*/

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>

#include "background.h"
#include "boris.h"
#include "rotated_interp_hd.h"
#include "constants.h"
#include "indices.h"
#include "options.h"
#include "sheath.h"
#include "slots.h"
#include "slots_device.h"
#include "utilities.h"
#include "vectors.h"

namespace Boris
{

	/**
	* The box of cell centers around a particle for rotated_interp_hd.h,
	* from the same neighbors as the rest of the push.
	*
	* @param bkg Background plasma.
	* @param zone Zone containing the particle.
	* @param xidx x index of the cell containing the particle.
	* @param yidx y index of the cell containing the particle.
	* @param zidx z index of the cell containing the particle.
	* @param x Computational x coordinate of the particle.
	* @param y Computational y coordinate of the particle.
	* @param z Computational z coordinate of the particle.
	* @return The box.
	*/
	RotatedInterp::Box particle_box(const Background::Background& bkg,
		const int zone, const int xidx, const int yidx, const int zidx,
		const double x, const double y, const double z)
	{
		const auto& zones {bkg.get_zones()};
		RotatedInterp::Box b {};
		RotatedInterp::build_box(zones.view(), zone, xidx,
			zones.neighbor_index(zone, 0, x, xidx), yidx,
			zones.neighbor_index(zone, 1, y, yidx), zidx,
			zones.neighbor_index(zone, 2, z, zidx), b);
		return b;
	}

	/**
	* Interpolates the reciprocal (contravariant) basis vectors at the particle
	* location.
	*
	* These convert a Cartesian vector into its computational components,
	* e.g., vx = dxdX * vX + dxdY * vY + dxdZ * vZ.
	*
	* Each of the nine components is trilinearly interpolated between the
	* centers of the cell containing the particle and its neighboring cells
	* on the side of the particle, since that is where the basis vectors are
	* defined.
	*
	* @param bkg Background plasma holding the basis vectors.
	* @param zone Zone containing the particle.
	* @param xidx x index of the grid cell containing the particle.
	* @param yidx y index of the grid cell containing the particle.
	* @param zidx z index of the grid cell containing the particle.
	* @param x Computational x coordinate of the particle.
	* @param y Computational y coordinate of the particle.
	* @param z Computational z coordinate of the particle.
	* @return Interpolated components in the order dxdX, dxdY, dxdZ, dydX,
	*         dydY, dydZ, dzdX, dzdY, dzdZ.
	*/
	std::array<double, 9> interp_recp(
		const Background::Background& bkg, const int zone, const int xidx,
		const int yidx, const int zidx, const double x, const double y,
		const double z)
	{
		// Get nearest neighbor indices for each direction. These tell us
		// which direction we should interpolate towards, i.e., which
		// rectangle made by the neighboring cell centers our particle
		// is bounded by.
		const int xidx_neighbor {bkg.get_zones().neighbor_index(zone, 0,
			x, xidx)};
		const int yidx_neighbor {bkg.get_zones().neighbor_index(zone, 1,
			y, yidx)};
		const int zidx_neighbor {bkg.get_zones().neighbor_index(zone, 2,
			z, zidx)};

		// On a background whose points are at different toroidal angles,
		// each corner's vectors are turned to the particle's angle first
		// (see rotated_interp_hd.h)
		if (bkg.has_tor_angle())
		{
			const RotatedInterp::Box b {particle_box(bkg, zone, xidx, yidx,
				zidx, x, y, z)};
			const std::size_t base {RotatedInterp::frame_base(
				bkg.get_zones().view(), 1, zone, 0)};
			double cs[8], sn[8];
			RotatedInterp::corner_turns(bkg.get_tor_angle().get_data().data(),
				base, b, x, y, z, cs, sn);
			const std::array<const Vectors::ZonedVector<double>*, 9> rb {
				&bkg.get_dxdX(), &bkg.get_dxdY(), &bkg.get_dxdZ(),
				&bkg.get_dydX(), &bkg.get_dydY(), &bkg.get_dydZ(),
				&bkg.get_dzdX(), &bkg.get_dzdY(), &bkg.get_dzdZ()};
			std::array<double, 9> out {};
			for (int a {}; a < 3; ++a)
			{
				RotatedInterp::vec_frame(rb[3 * a]->get_data().data(),
					rb[3 * a + 1]->get_data().data(),
					rb[3 * a + 2]->get_data().data(), base, b, cs, sn, x, y,
					z, &out[3 * a]);
			}
			return out;
		}

		// x, y, z coordinates of two bounding vertices to interpolate 
		// between. Note these are not grid vertices, but rather are formed
		// by cell center coordinates since that's where B/E are assumed
		// to be defined. It is essentially a cell shifted by dx/2, dy/2
		// and dz/2 if that helps.
		const double x0 {bkg.get_zones().center(zone, 0, xidx)};
		const double x1 {bkg.get_zones().center(zone, 0, xidx_neighbor)};
		const double y0 {bkg.get_zones().center(zone, 1, yidx)};
		const double y1 {bkg.get_zones().center(zone, 1, yidx_neighbor)};
		const double z0 {bkg.get_zones().center(zone, 2, zidx)};
		const double z1 {bkg.get_zones().center(zone, 2, zidx_neighbor)};

		// Array of references to each reciprocal basis vector
		const std::array<std::reference_wrapper<
			const Vectors::ZonedVector<double>>, 9> recp_basis {
			bkg.get_dxdX(), bkg.get_dxdY(), bkg.get_dxdZ(),
			bkg.get_dydX(), bkg.get_dydY(), bkg.get_dydZ(),
			bkg.get_dzdX(), bkg.get_dzdY(), bkg.get_dzdZ()};

		// Loop through and interpolate each basis vector
		std::array<double, 9> interp_vals {};
		for (int i {}; i < 9; ++i)
		{
			// Values at each vertex, 8 total because it's a rectangle.
			const double v000 {recp_basis[i](zone, xidx, yidx, zidx)};
			const double v100 {recp_basis[i](zone, xidx_neighbor, yidx, zidx)};
			const double v010 {recp_basis[i](zone, xidx, yidx_neighbor, zidx)};
			const double v110 {recp_basis[i](zone, xidx_neighbor, yidx_neighbor, 
				zidx)};
			const double v001 {recp_basis[i](zone, xidx, yidx, zidx_neighbor)};
			const double v101 {recp_basis[i](zone, xidx_neighbor, yidx, 
				zidx_neighbor)};
			const double v011 {recp_basis[i](zone, xidx, yidx_neighbor, 
				zidx_neighbor)};
			const double v111 {recp_basis[i](zone, xidx_neighbor, yidx_neighbor,	
				zidx_neighbor)};

			// Perform interpolation, storing value in our local array
			interp_vals[i] = Utilities::trilinear_interpolate(x0, y0, z0, 
				x1, y1, z1, v000, v100, v010, v110, v001, v101, v011, v111, 
				x, y, z);
		}
		return interp_vals;

	}  // interp_recp


	/**
	* Interpolates the tangent (covariant) basis vectors at the particle
	* location.
	*
	* These convert a computational vector into its Cartesian components.
	* Currently unused.
	*
	* Each of the nine components is trilinearly interpolated between the
	* centers of the cell containing the particle and its neighboring cells
	* on the side of the particle, since that is where the basis vectors are
	* defined.
	*
	* @param bkg Background plasma holding the basis vectors.
	* @param zone Zone containing the particle.
	* @param xidx x index of the grid cell containing the particle.
	* @param yidx y index of the grid cell containing the particle.
	* @param zidx z index of the grid cell containing the particle.
	* @param x Computational x coordinate of the particle.
	* @param y Computational y coordinate of the particle.
	* @param z Computational z coordinate of the particle.
	* @return Interpolated components in the order dXdx, dYdx, dZdx, dXdy,
	*         dYdy, dZdy, dXdz, dYdz, dZdz.
	*/
	std::array<double, 9> interp_tang(
		const Background::Background& bkg, const int zone, const int xidx,
		const int yidx, const int zidx, const double x, const double y,
		const double z)
	{
		// Get nearest neighbor indices for each direction. These tell us
		// which direction we should interpolate towards, i.e., which
		// rectangle made by the neighboring cell centers our particle
		// is bounded by.
		const int xidx_neighbor {bkg.get_zones().neighbor_index(zone, 0,
			x, xidx)};
		const int yidx_neighbor {bkg.get_zones().neighbor_index(zone, 1,
			y, yidx)};
		const int zidx_neighbor {bkg.get_zones().neighbor_index(zone, 2,
			z, zidx)};

		// x, y, z coordinates of two bounding vertices to interpolate 
		// between. Note these are not grid vertices, but rather are formed
		// by cell center coordinates since that's where B/E are assumed
		// to be defined. It is essentially a cell shifted by dx/2, dy/2
		// and dz/2 if that helps.
		const double x0 {bkg.get_zones().center(zone, 0, xidx)};
		const double x1 {bkg.get_zones().center(zone, 0, xidx_neighbor)};
		const double y0 {bkg.get_zones().center(zone, 1, yidx)};
		const double y1 {bkg.get_zones().center(zone, 1, yidx_neighbor)};
		const double z0 {bkg.get_zones().center(zone, 2, zidx)};
		const double z1 {bkg.get_zones().center(zone, 2, zidx_neighbor)};

		// Array of references to each tangent basis vector
		const std::array<std::reference_wrapper<
			const Vectors::ZonedVector<double>>, 9> tang_basis {
			bkg.get_dXdx(), bkg.get_dYdx(), bkg.get_dZdx(),
			bkg.get_dXdy(), bkg.get_dYdy(), bkg.get_dZdy(),
			bkg.get_dXdz(), bkg.get_dYdz(), bkg.get_dZdz()};

		// Loop through and interpolate each basis vector
		std::array<double, 9> interp_vals {};
		for (int i {}; i < 9; ++i)
		{
			// Values at each vertex, 8 total because it's a rectangle.
			const double v000 {tang_basis[i](zone, xidx, yidx, zidx)};
			const double v100 {tang_basis[i](zone, xidx_neighbor, yidx, zidx)};
			const double v010 {tang_basis[i](zone, xidx, yidx_neighbor, zidx)};
			const double v110 {tang_basis[i](zone, xidx_neighbor, yidx_neighbor, 
				zidx)};
			const double v001 {tang_basis[i](zone, xidx, yidx, zidx_neighbor)};
			const double v101 {tang_basis[i](zone, xidx_neighbor, yidx, 
				zidx_neighbor)};
			const double v011 {tang_basis[i](zone, xidx, yidx_neighbor, 
				zidx_neighbor)};
			const double v111 {tang_basis[i](zone, xidx_neighbor, yidx_neighbor,	
				zidx_neighbor)};

			// Perform interpolation, storing value in our local array
			interp_vals[i] = Utilities::trilinear_interpolate(x0, y0, z0, 
				x1, y1, z1, v000, v100, v010, v110, v001, v101, v011, v111, 
				x, y, z);
		}
		return interp_vals;

	}  // interp_tang


	/**
	* The Boris velocity update: half the electric kick, the rotation about
	* B, then the other half of the electric kick. It conserves energy in a
	* pure magnetic field and is time reversible, which the near-wall
	* sub-stepping relies on (see substep_cpu). push_one_cpu and the sheath
	* impact sampler (Sheath::sample_impacts) both use it, so they push
	* particles the same way.
	*
	* @param v Velocity (m/s), updated in place.
	* @param E Electric field (V/m).
	* @param B Magnetic field (T).
	* @param q_m Charge over mass (C/kg).
	* @param dt Time step (s). Negative pushes backward.
	*/
	void kick(std::array<double, 3>& v, const std::array<double, 3>& E,
		const std::array<double, 3>& B, const double q_m, const double dt)
	{
		// t = q B dt / 2m, and s = 2 t / (1 + t^2)
		std::array<double, 3> t {};
		for (int j {}; j < 3; ++j) t[j] = q_m * B[j] * 0.5 * dt;
		const double tmag2 {t[0] * t[0] + t[1] * t[1] + t[2] * t[2]};
		std::array<double, 3> s {};
		for (int j {}; j < 3; ++j) s[j] = 2.0 * t[j] / (1.0 + tmag2);

		// v- (half the electric kick), v' and v+ (the rotation)
		std::array<double, 3> vminus {};
		for (int j {}; j < 3; ++j) vminus[j] = v[j] + q_m * E[j] * 0.5 * dt;
		const std::array<double, 3> vminus_cross_t
			{Utilities::cross_product(vminus, t)};
		std::array<double, 3> vprime {};
		for (int j {}; j < 3; ++j) vprime[j] = vminus[j] + vminus_cross_t[j];
		const std::array<double, 3> vprime_cross_s
			{Utilities::cross_product(vprime, s)};

		// v+ and the other half of the electric kick
		for (int j {}; j < 3; ++j)
			v[j] = vminus[j] + vprime_cross_s[j] + q_m * E[j] * 0.5 * dt;
	}

	/**
	* Advances the velocity of one particle by dt with the Boris algorithm
	* (see update_velocity_cpu for the method). The particle's cell
	* indices (tidx, xidx, yidx, zidx) must be those of its position.
	*
	* @param slots Particle slots. Particle i's velocities are updated.
	* @param bkg Background plasma holding the fields and basis vectors.
	* @param i Slot of the particle.
	* @param dt Time step (s). Negative pushes backward.
	* @param sheath If given, the sheath field in front of the walls
	*        (Sheath::Sheath::field_at) is added to the background's E.
	*/
	void push_one_cpu(Slots::Slots& slots, const Background::Background& bkg,
		const int i, const double dt, const Sheath::Sheath* sheath)
	{
		// Local variables
		const int zone {slots.zone()[i]};
		int tidx {slots.tidx()[i]};
		int xidx {slots.xidx()[i]};
		int yidx {slots.yidx()[i]};
		int zidx {slots.zidx()[i]};

		// Get nearest neighbor indices for each direction. These tell us
		// which direction we should interpolate towards, i.e., which
		// rectangle made by the neighboring cell centers our particle
		// is bounded by.
		const int tidx_neighbor {Utilities::get_neighbor_index(slots.t()[i], 
			bkg.get_times(), tidx)};
		const int xidx_neighbor {bkg.get_zones().neighbor_index(zone, 0,
			slots.x()[i], xidx)};
		const int yidx_neighbor {bkg.get_zones().neighbor_index(zone, 1,
			slots.y()[i], yidx)};
		const int zidx_neighbor {bkg.get_zones().neighbor_index(zone, 2,
			slots.z()[i], zidx)};


		// Time between neighboring t frames
		const double frame_dt {bkg.get_times()[tidx_neighbor] 
			- bkg.get_times()[tidx]};

		// Trilinear interpolation to ensure we use a continous B/E in the 
		// algorithm. Without interpolating, the particle will:
		// a) Fail to follow the parallel direction of the field line due to
		//    it being discrete in the code (this is called "numerical
		//    diffusion" and introduces artificial cross-field transport).
		// b) Experience large "kicks" at cell boundaries where B/E is 
		//    discontinuous, which can introduce artificial drifts.
		// 
		// The issue in a) generally will still occur since we are still using
		// an approximation to the field line, but this greatly reduces the
		// numerical diffusion since B is now continous.
		//
		// In the following, we wrap the components into a couple nested arrays
		// so that we can use a single nested loop to iterate through each 
		// B and E component and not have to write the trilinear interpolation
		// loop twice for each vector (or even 6 times, one for each vector
		// component!). It adds a bit of complexity but avoids repeating code.

		// Wrap in convienent array. Need a const reference in reference_wrapper
		// because bkg.get_bX() returns a const ref. Need to match the getter. 
		const std::array<std::reference_wrapper<
			const Vectors::ZonedVector<double>>, 4> B 
			{bkg.get_bX(), bkg.get_bY(), bkg.get_bZ(), bkg.get_bmag()};
		const std::array<std::reference_wrapper<
			const Vectors::ZonedVector<double>>, 4> E 
			{bkg.get_eX(), bkg.get_eY(), bkg.get_eZ(), bkg.get_emag()};

		// And put again into single array so we can make an outer loop out
		// of these.
		const std::array outer {&B, &E};

		// Similarly, arrays to hold the output local values
		std::array<double, 4> B_local {};
		std::array<double, 4> E_local {};
		std::array<double, 4>* locals [] = {&B_local, &E_local};

		// x, y, z coordinates of two bounding vertices to interpolate 
		// between. Note these are not grid vertices, but rather are formed
		// by cell center coordinates since that's where B/E are assumed
		// to be defined. It is essentially a cell shifted by dx/2, dy/2
		// and dz/2 if that helps.
		const double x0 {bkg.get_zones().center(zone, 0, xidx)};
		const double x1 {bkg.get_zones().center(zone, 0, xidx_neighbor)};
		const double y0 {bkg.get_zones().center(zone, 1, yidx)};
		const double y1 {bkg.get_zones().center(zone, 1, yidx_neighbor)};
		const double z0 {bkg.get_zones().center(zone, 2, zidx)};
		const double z1 {bkg.get_zones().center(zone, 2, zidx_neighbor)};

		// In a zone with a zShift table (a shifted-metric grid), E is
		// stretched along the field line like the rest of the plasma,
		// so it is interpolated along the field line below instead.
		// B is axisymmetric and is still interpolated here.
		const bool aligned {bkg.get_zones().has_z_shift(zone)};

		// On a background whose points are at different toroidal angles
		// (Gkeyll), B and E are interpolated with each corner turned to the
		// particle's angle, and E is rebuilt from E_perp and E_par (see
		// rotated_interp_hd.h)
		const bool rotated {!aligned && bkg.has_tor_angle()};
		if (rotated)
		{
			const auto& view {bkg.get_zones().view()};
			const int tdim {static_cast<int>(bkg.get_times().size())};
			const RotatedInterp::Box b {particle_box(bkg, zone, xidx, yidx,
				zidx, slots.x()[i], slots.y()[i], slots.z()[i])};
			double cs[8], sn[8];
			RotatedInterp::corner_turns(bkg.get_tor_angle().get_data().data(),
				RotatedInterp::frame_base(view, 1, zone, 0), b, slots.x()[i],
				slots.y()[i], slots.z()[i], cs, sn);
			const RotatedInterp::PushFields<double> f {
				bkg.get_bX().get_data().data(), bkg.get_bY().get_data().data(),
				bkg.get_bZ().get_data().data(),
				bkg.get_bmag().get_data().data(),
				bkg.get_eX().get_data().data(), bkg.get_eY().get_data().data(),
				bkg.get_eZ().get_data().data(),
				bkg.get_epar().get_data().data()};
			double v0[RotatedInterp::n_push], v1[RotatedInterp::n_push];
			RotatedInterp::push_frame(f, RotatedInterp::frame_base(view, tdim,
				zone, tidx), b, cs, sn, slots.x()[i], slots.y()[i],
				slots.z()[i], v0);
			RotatedInterp::push_frame(f, RotatedInterp::frame_base(view, tdim,
				zone, tidx_neighbor), b, cs, sn, slots.x()[i], slots.y()[i],
				slots.z()[i], v1);

			// Linear in time, as below
			const double w {frame_dt != 0.0
				? (slots.t()[i] - bkg.get_times()[tidx]) / frame_dt : 0.0};
			double v[RotatedInterp::n_push];
			for (int k {}; k < RotatedInterp::n_push; ++k)
				v[k] = v0[k] + w * (v1[k] - v0[k]);
			RotatedInterp::assemble(v, B_local.data(), E_local.data());
		}

		// Loop through each B/E component, performing a trilinear interpolation
		// to get the local value of each. First loop is to choose B or E.
		for (int j = 0; j < (rotated ? 0 : aligned ? 1 : 2); ++j) 
		{ 
			// Index out (B or E), dereference and assign to comps. This is 
			// an object the same as B and E above.
			const auto& comps = *outer[j]; 

			// Get reference to output local values. This is a reference to
			// an array of 3 doubles, B_local or E_local.
			auto& out = *locals[j]; 

			// Loop through each component to get interpolated value for each
			for (int k = 0; k < 4; ++k) 
			{
				// Values at each vertex, 8 total because it's a rectangle.
				double v000 {comps[k](zone, tidx, xidx, yidx, zidx)};
				double v100 {comps[k](zone, tidx, xidx_neighbor, yidx, zidx)};
				double v010 {comps[k](zone, tidx, xidx, yidx_neighbor, zidx)};
				double v110 {comps[k](zone, tidx, xidx_neighbor, yidx_neighbor, 
					zidx)};
				double v001 {comps[k](zone, tidx, xidx, yidx, zidx_neighbor)};
				double v101 {comps[k](zone, tidx, xidx_neighbor, yidx, 
					zidx_neighbor)};
				double v011 {comps[k](zone, tidx, xidx, yidx_neighbor, 
					zidx_neighbor)};
				double v111 {comps[k](zone, tidx, xidx_neighbor, yidx_neighbor,	
					zidx_neighbor)};

				// Perform interpolation, storing value in our local array
				const double comp0 = Utilities::trilinear_interpolate(x0, y0, 
					z0, x1, y1, z1, v000, v100, v010, v110, v001, v101, v011, 
					v111, slots.x()[i], slots.y()[i], slots.z()[i]);

				// Now repeat for the previous time index so we can do a simple
				// linear interpolation in time. This is critical to get a
				// decent estimate of the polarization drift, for instance.
				// If we don't do this, the field will be discontinuous each
				// time the particle enters a new time frame, causing 
				// unphysical kicks.
				v000 = comps[k](zone, tidx_neighbor, xidx, yidx, zidx);
				v100 = comps[k](zone, tidx_neighbor, xidx_neighbor, yidx, zidx);
				v010 = comps[k](zone, tidx_neighbor, xidx, yidx_neighbor, zidx);
				v110 = comps[k](zone, tidx_neighbor, xidx_neighbor, 
					yidx_neighbor, zidx);
				v001 = comps[k](zone, tidx_neighbor, xidx, yidx, zidx_neighbor);
				v101 = comps[k](zone, tidx_neighbor, xidx_neighbor, yidx, 
					zidx_neighbor);
				v011 = comps[k](zone, tidx_neighbor, xidx, yidx_neighbor, 
					zidx_neighbor);
				v111 = comps[k](zone, tidx_neighbor, xidx_neighbor, 
					yidx_neighbor, zidx_neighbor);

				// Interpolate again at new time frame
				const double comp1 = Utilities::trilinear_interpolate(x0, y0, 
					z0, x1, y1, z1, v000, v100, v010, v110, v001, v101, v011, 
					v111, slots.x()[i], slots.y()[i], slots.z()[i]);

				// Now linearly interpolate in time (this is just point
				// slope). With one time frame (a steady background) the
				// neighbor is the frame itself, frame_dt is 0 and comp1 ==
				// comp0, so the field is just comp0.
				const double slope {frame_dt != 0.0
					? (comp1 - comp0) / frame_dt : 0.0};
				out[k] = slope * (slots.t()[i] - bkg.get_times()[tidx]) 
					+ comp0;
			}  // k loop

			// We interpolated the magnitude as well. This is because there is
			// no guarantee that the interpolated vector will have the same
			// magnitude (in fact it almost certainly shrinks). We are faced
			// with a choice:
			//   a) Leave as-is. B/E are continuous at cell boundaries, but
			//      the magntiude will be off. The size of the gyro-orbit will
			//      be affected as a result.
			//   b) Scale via the interpolated magnitude. B/E will be 
			//      discontinuous at cell boundaries, but definitely not as
			//      discontinous as without interpolation. Gyro-orbit will
			//      be more physically correct.
			// We choose option b), because getting the gyro-orbit correct is
			// central to Flan. Slight discontinuities are not ideal, but the
			// particle spends order of magnitude more time not crossing 
			// a boundary, therefore option b) also minimizes numerical
			// diffusion in that sense as well by ensuring the gyro-orbit is
			// as correct as possible.
			const double out_mag {std::sqrt(out[0] * out[0] + out[1] * out[1] 
				+ out[2] * out[2])};
			double mask {static_cast<double>(out_mag > 0)};
			for (int k {}; k < 3; ++k)
			{
				// out[3] contains the interpolated magnitude. If out_mag
				// is zero, mask will just multiply by zero to force the vector
				// to zero. It's a divide-by-zero guard.
				out[k] = out[k] * out[3] / std::max(out_mag, 1e-30) * mask;
			}  // k loop

		}  // j loop

		// Field-aligned E, rescaled to the interpolated |E| for the
		// same reason as above
		if (aligned)
		{
			const double t0 {slots.t()[i]};
			const double xp {slots.x()[i]};
			const double yp {slots.y()[i]};
			const double zp {slots.z()[i]};
			const auto e {bkg.interp_vec3(bkg.get_eX(), bkg.get_eY(),
				bkg.get_eZ(), zone, t0, xp, yp, zp)};
			const double emag {bkg.interp_4d(bkg.get_emag(), zone, t0,
				xp, yp, zp, true)};
			const double e_len {std::sqrt(e[0] * e[0] + e[1] * e[1]
				+ e[2] * e[2])};
			const double scale {e_len > 0.0 ? emag / e_len : 0.0};
			for (int k {}; k < 3; ++k) E_local[k] = e[k] * scale;
			E_local[3] = emag;
		}

		// The sheath in front of a wall, far thinner than a cell, isn't
		// in the background's E: add its field in the cells next to
		// walls. (E_local[3], the magnitude, isn't used by the push.)
		if (sheath != nullptr)
		{
			const auto e_sh {sheath->field_at(zone, tidx, xidx, yidx,
				zidx, {slots.x()[i], slots.y()[i], slots.z()[i]})};
			for (int k {}; k < 3; ++k) E_local[k] += e_sh[k];
		}

		// Normal Boris algorithm continues. Velocities are stored at the
		// half time steps before the position: x_i = x(t_i) and
		// v_i = v(t_i - dt/2).
		const double q_m {slots.q()[i] * -Constants::charge_e / slots.mass()};
		std::array<double, 3> v {slots.vX()[i], slots.vY()[i], slots.vZ()[i]};
		kick(v, {E_local[0], E_local[1], E_local[2]},
			{B_local[0], B_local[1], B_local[2]}, q_m, dt);
		slots.set_vX(i, v[0]);
		slots.set_vY(i, v[1]);
		slots.set_vZ(i, v[2]);

		// Interpolate reciprocal and tangent basis vector at impurity location
		std::array<double, 9> int_rec_bas {interp_recp(bkg, zone,
			slots.xidx()[i], slots.yidx()[i], slots.zidx()[i], slots.x()[i],
			slots.y()[i], slots.z()[i])};

		//std::array<double, 9> int_tan_bas {interp_tang(imp, bkg, xidx, 
		//	yidx, zidx)};

		// Put basis vectors into arrays for easier manipulation below. Can
		// either use the interpolated ones or the discrete ones without
		// interpolation.
		//std::array<double, 3> e1 {int_rec_bas[0], int_rec_bas[1], 
		//	int_rec_bas[2]};
		//std::array<double, 3> e2 {int_rec_bas[3], int_rec_bas[4], 
		//	int_rec_bas[5]};
		//std::array<double, 3> e3 {int_rec_bas[6], int_rec_bas[7], 
		//	int_rec_bas[8]};
		//std::array<double, 3> e_1 {int_tan_bas[0], int_tan_bas[1], 
		//	int_tan_bas[2]};
		//std::array<double, 3> e_2 {int_tan_bas[3], int_tan_bas[4], 
		//	int_tan_bas[5]};
		//std::array<double, 3> e_3 {int_tan_bas[6], int_tan_bas[7], 
		//	int_tan_bas[8]};
		
		// Discrete, no interpolation
		//std::array<double, 3> e1 {bkg.get_dxdX()(xidx, yidx, zidx),
		//	bkg.get_dxdY()(xidx, yidx, zidx),
		//	bkg.get_dxdZ()(xidx, yidx, zidx)};
		//std::array<double, 3> e2 {bkg.get_dydX()(xidx, yidx, zidx),
		//	bkg.get_dydY()(xidx, yidx, zidx),
		//	bkg.get_dydZ()(xidx, yidx, zidx)};
		//std::array<double, 3> e3 {bkg.get_dzdX()(xidx, yidx, zidx),
		//	bkg.get_dzdY()(xidx, yidx, zidx),
		//	bkg.get_dzdZ()(xidx, yidx, zidx)};
		//std::array<double, 3> e_1 {bkg.get_dXdx()(xidx, yidx, zidx),
		//	bkg.get_dYdx()(xidx, yidx, zidx),
		//	bkg.get_dZdx()(xidx, yidx, zidx)};
		//std::array<double, 3> e_2 {bkg.get_dXdy()(xidx, yidx, zidx),
		//	bkg.get_dYdy()(xidx, yidx, zidx),
		//	bkg.get_dZdy()(xidx, yidx, zidx)};
		//std::array<double, 3> e_3 {bkg.get_dXdz()(xidx, yidx, zidx),
		//	bkg.get_dYdz()(xidx, yidx, zidx),
		//	bkg.get_dZdz()(xidx, yidx, zidx)};


		// Calculate velocity vector in computational coordinates using
		// interpolated reciprocal basis vector.
		slots.set_vx(i, int_rec_bas[0] * slots.vX()[i] 
			+ int_rec_bas[1] * slots.vY()[i] 
			+ int_rec_bas[2] * slots.vZ()[i]);
		slots.set_vy(i, int_rec_bas[3] * slots.vX()[i] 
			+ int_rec_bas[4] * slots.vY()[i] 
			+ int_rec_bas[5] * slots.vZ()[i]);
		slots.set_vz(i, int_rec_bas[6] * slots.vX()[i] 
			+ int_rec_bas[7] * slots.vY()[i] 
			+ int_rec_bas[8] * slots.vZ()[i]);
	}  // push_one_cpu

	/**
	* Advances the velocity of every particle by one time step using the
	* Boris algorithm.
	*
	* The electric and magnetic fields (components and magnitudes) are
	* trilinearly interpolated in space to the particle location, at the
	* particle's time frame and a neighboring one, and then linearly
	* interpolated in time. This keeps the fields continuous at cell
	* boundaries and between time frames, which avoids numerical diffusion
	* and unphysical kicks. Each interpolated vector is then rescaled to the
	* interpolated magnitude so the gyro-orbit is the correct size.
	*
	* The standard Boris rotation then updates the Cartesian velocity
	* (vX, vY, vZ). Velocities are stored at the half time steps before the
	* position, i.e., x_i = x(t_i) and v_i = v(t_i - dt/2). Finally, the
	* velocity in computational coordinates (vx, vy, vz) is calculated with
	* the interpolated reciprocal basis vectors from interp_recp.
	*
	* @param slots Particle slots. The velocities are updated in place.
	* @param bkg Background plasma holding the fields and basis vectors.
	* @param opts Simulation options. Currently unused.
	* @param dt Time step (s).
	* @param sheath If given, the sheath field in front of the walls
	*        (Sheath::Sheath::field_at) is added to the background's E.
	* @param skip If given, particles with skip[i] > 1 are left alone:
	*        they are sub-stepped near a wall by substep_cpu instead (the
	*        values are their numbers of sub-steps).
	*/
	void update_velocity_cpu(Slots::Slots& slots, 
		const Background::Background& bkg, 
		const Options::Options& opts,
		const double dt,
		const Sheath::Sheath* sheath,
		const std::vector<int>* skip)
	{

		#pragma omp parallel for
		for (int i=0; i < slots.N(); ++i)
		{
			// Skip dead particles, and those sub-stepped near a wall
			if (slots.state()[i] > 0) continue;
			if (skip != nullptr && (*skip)[i] > 1) continue;

			push_one_cpu(slots, bkg, i, dt, sheath);
		}  // i loop, omp parallel for
	}  // update_velocity_cpu

	/**
	* Pushes the particles close to a wall through one time step in
	* sub-steps, so the sheath field, whose scale lengths can be far
	* shorter than the distance a particle moves in a step, is resolved.
	*
	* Particle i takes nsub[i] sub-steps of h = dt / nsub[i] (from
	* Sheath::Sheath::substeps) if nsub[i] > 1; the rest are left for
	* update_velocity_cpu and step_cpu, which skip these. Each sub-step is
	* a Boris velocity update at the particle's position and time, then a
	* position update, with the cell indices found again for the next.
	*
	* Velocities are kept at the half steps (v at t - dt/2 for a particle
	* at t). A velocity update of (dt - h) / 2 at the start puts it at
	* t - h / 2 for the sub-steps, and one of -(dt - h) / 2 at the end puts
	* it back at t + dt / 2 for the next step. Boris updates are
	* reversible, so when a particle is sub-stepped in consecutive steps
	* the end of one and the start of the next cancel.
	*
	* A particle that leaves its zone's grid (into the wall, across a zone
	* face or a periodic boundary) gets a kick of (f - 1/2) h at its last
	* position inside, f the fraction of the sub-step at which it crossed,
	* so its velocity is the one it crossed with (its impact velocity, at a
	* wall), moves in a straight line for the rest of the
	* step, and is left to the boundary check, as after a normal step. If
	* it crossed into the plasma rather than the wall, its velocity is
	* then half a sub-step, rather than half a step, behind its position
	* for the next step, a small one-off error.
	*
	* The positions are updated here; step_cpu still advances the times.
	*
	* @param slots Particle slots.
	* @param bkg Background plasma holding the fields and grids.
	* @param dt The time step (s).
	* @param sheath The sheath field.
	* @param nsub Number of sub-steps for each slot.
	*/
	void substep_cpu(Slots::Slots& slots, const Background::Background& bkg,
		const double dt, const Sheath::Sheath& sheath,
		const std::vector<int>& nsub)
	{
		#pragma omp parallel for schedule(dynamic, 16)
		for (int i = 0; i < slots.N(); ++i)
		{
			if (slots.state()[i] > 0 || nsub[i] <= 1) continue;

			const int n {nsub[i]};
			const double h {dt / n};
			const double t0 {slots.t()[i]};
			const int zone {slots.zone()[i]};
			const auto& gx {bkg.get_grid_x(zone)};
			const auto& gy {bkg.get_grid_y(zone)};
			const auto& gz {bkg.get_grid_z(zone)};

			auto inside = [&]()
			{
				const double x {slots.x()[i]};
				const double y {slots.y()[i]};
				const double z {slots.z()[i]};
				return x >= gx.front() && x <= gx.back() && y >= gy.front()
					&& y <= gy.back() && z >= gz.front() && z <= gz.back();
			};
			auto set_cell = [&]()
			{
				slots.set_xidx(i, Indices::get_nearest_cell_index_cpu(gx,
					slots.x()[i]));
				slots.set_yidx(i, Indices::get_nearest_cell_index_cpu(gy,
					slots.y()[i]));
				slots.set_zidx(i, Indices::get_nearest_cell_index_cpu(gz,
					slots.z()[i]));
			};
			auto move = [&](const double tau)
			{
				slots.set_x(i, slots.x()[i] + slots.vx()[i] * tau);
				slots.set_y(i, slots.y()[i] + slots.vy()[i] * tau);
				slots.set_z(i, slots.z()[i] + slots.vz()[i] * tau);
			};

			// v from t0 - dt/2 to t0 - h/2
			push_one_cpu(slots, bkg, i, 0.5 * (dt - h), &sheath);

			bool left {};
			for (int s {}; s < n; ++s)
			{
				slots.set_t(i, t0 + s * h);
				if (s > 0) set_cell();
				push_one_cpu(slots, bkg, i, h, &sheath);
				const std::array<double, 3> before {slots.x()[i],
					slots.y()[i], slots.z()[i]};
				move(h);
				if (!inside())
				{
					// The fraction f of the sub-step at which it crossed the
					// grid's edge. v is at the sub-step's middle, so a kick
					// of (f - 1/2) h at the last position inside gives its
					// velocity when it crossed (its impact velocity, at a
					// wall).
					const std::array<double, 3> after {slots.x()[i],
						slots.y()[i], slots.z()[i]};
					double f {1.0};
					const std::array<const std::vector<double>*, 3> grids
						{&gx, &gy, &gz};
					for (int a {}; a < 3; ++a)
					{
						const double lo {grids[a]->front()};
						const double hi {grids[a]->back()};
						const double step {after[a] - before[a]};
						if (after[a] < lo && step < 0.0)
							f = std::min(f, (lo - before[a]) / step);
						else if (after[a] > hi && step > 0.0)
							f = std::min(f, (hi - before[a]) / step);
					}
					f = std::clamp(f, 0.0, 1.0);
					slots.set_x(i, before[0]);
					slots.set_y(i, before[1]);
					slots.set_z(i, before[2]);
					slots.set_t(i, t0 + (s + 0.5) * h);
					push_one_cpu(slots, bkg, i, (f - 0.5) * h, &sheath);
					slots.set_x(i, after[0]);
					slots.set_y(i, after[1]);
					slots.set_z(i, after[2]);
					move((n - s - 1) * h);
					left = true;
					break;
				}
			}

			// v from t0 + dt - h/2 back to t0 + dt/2
			if (!left)
			{
				slots.set_t(i, t0 + dt);
				set_cell();
				push_one_cpu(slots, bkg, i, -0.5 * (dt - h), &sheath);
			}

			// step_cpu advances the time
			slots.set_t(i, t0);
		}
	}  // substep_cpu

}  // namespace Boris
