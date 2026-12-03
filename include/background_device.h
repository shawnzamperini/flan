/**
* @file background_device.h
* @brief Contains struct to hold Background data for device-side access.
*/
#pragma once

#include "gpu_real.h"
#include "zones_hd.h"

namespace Background
{
	/**
	* Device-side copy of a Background, made by Background::to_device and
	* freed with free_bkg.
	*
	* The pointers are to global memory on the GPU. The fields are the flat
	* data of the host's ZonedVectors (zone after zone, ghost cells
	* included), so a value is found with Zones::flat_index on zones, with
	* dim1 = tdim for the 4D (t, x, y, z) fields and dim1 = 1 for the 3D
	* (x, y, z) ones. Vector components are in physical (Cartesian) X, Y and
	* Z.
	*
	* The plasma and field data and the basis vectors are stored in
	* GpuReal, the GPU's working precision (gpu_real.h), which halves their
	* memory and the bytes the kernels read in float; Background::to_device
	* converts them. The times, the grids (in zones) and the wall mask chi
	* stay double: the first two are compared against particle times and
	* positions, and chi is read through Boundary::BoundaryParams, which the
	* CPU shares.
	*/
	struct BackgroundDevice
	{
		int device_id;	///< ID of the GPU the arrays are on
		int tdim;		///< Number of background times
		double t_min;	///< First background time (s)
		double t_max;	///< Last background time (s)
		double* times;	///< Background times (s), tdim values

		/// The zones' grids, on the device (Zones::to_device)
		Zones::ZonesView zones;

		/// +1 if (R, z, Z) is right handed, -1 if not, for rotating
		/// vectors in toroidal zones (Background::get_phi_sign)
		double phi_sign;

		// Plasma and field data, 4D
		GpuReal* ne;		///< Electron density (m^-3)
		GpuReal* te;		///< Electron temperature (eV)
		GpuReal* ti;		///< Ion temperature (eV)
		//double* vp;

		GpuReal* bX;		///< Magnetic field X component (T)
		GpuReal* bY;		///< Magnetic field Y component (T)
		GpuReal* bZ;		///< Magnetic field Z component (T)
		GpuReal* bmag;	///< Magnetic field magnitude (T)

		//double* gradbX;
		//double* gradbY;
		//double* gradbZ;

		GpuReal* eX;		///< Electric field X component (V/m)
		GpuReal* eY;		///< Electric field Y component (V/m)
		GpuReal* eZ;		///< Electric field Z component (V/m)
		GpuReal* emag;	///< Electric field magnitude (V/m)

		GpuReal* uX;		///< Background flow X component (m/s)
		GpuReal* uY;		///< Background flow Y component (m/s)
		GpuReal* uZ;		///< Background flow Z component (m/s)

		/// Parallel ion and electron heat fluxes (W/m^2), for the thermal
		/// force, or nullptr if the background has none
		GpuReal* q_par_i;
		GpuReal* q_par_e;

		/// SOLEDGE3X wall mask chi, 3D (1 inside the wall), or nullptr if
		/// the background has none
		double* chi;

		// Reciprocal (contravariant) basis vectors, 3D
		GpuReal* dxdX;	///< Reciprocal basis vector grad x, X component
		GpuReal* dxdY;	///< Reciprocal basis vector grad x, Y component
		GpuReal* dxdZ;	///< Reciprocal basis vector grad x, Z component

		GpuReal* dydX;	///< Reciprocal basis vector grad y, X component
		GpuReal* dydY;	///< Reciprocal basis vector grad y, Y component
		GpuReal* dydZ;	///< Reciprocal basis vector grad y, Z component

		GpuReal* dzdX;	///< Reciprocal basis vector grad z, X component
		GpuReal* dzdY;	///< Reciprocal basis vector grad z, Y component
		GpuReal* dzdZ;	///< Reciprocal basis vector grad z, Z component

		// Tangent (covariant) basis vectors, 3D
		double* dXdx;	///< Tangent basis vector dR/dx, X component
		double* dYdx;	///< Tangent basis vector dR/dx, Y component
		double* dZdx;	///< Tangent basis vector dR/dx, Z component

		double* dXdy;	///< Tangent basis vector dR/dy, X component
		double* dYdy;	///< Tangent basis vector dR/dy, Y component
		double* dZdy;	///< Tangent basis vector dR/dy, Z component

		double* dXdz;	///< Tangent basis vector dR/dz, X component
		double* dYdz;	///< Tangent basis vector dR/dz, Y component
		double* dZdz;	///< Tangent basis vector dR/dz, Z component

	};  // BackgroundDevice

}  // namespace Background
