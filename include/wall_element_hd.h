#pragma once
/**
* @file wall_element_hd.h
*
* @brief The wall surface elements as flat arrays, and their normals at a
*        point, shared by the CPU and the GPU (see host_device.h).
*
* Sputtering (sputtering_hd.h) and the sheath (sheath_hd.h) both need an
* element's unit normal in Cartesian (X, Y, Z) at the place a particle is:
* to start atoms about it, to measure impact angles and to point the
* sheath field. Both read the same ElementsView.
*
* On a toroidal zone the normal (n_R, n_Z) turns with the particle's
* toroidal angle, its z coordinate. On a Cartesian zone it's (n_R, n_Z, 0)
* everywhere. On a curvilinear zone (Gkeyll) the normal (n_R, n_phi, n_Z)
* is turned to the toroidal angle the push gives the point
* (element_angle). The push turns the background's vectors to that angle
* (rotated_interp_hd.h), so the velocity, the field and the normal are all
* in the same frame. Near a zone's face that angle is held at the outer
* cell centers' (the interpolation doesn't extrapolate), which can be far
* from the face's own angle where the cells are long, but it is the frame
* the particle is pushed in.
*/

#include <cmath>
#include <cstddef>

#include "host_device.h"


namespace Sputtering
{
	/// Values of frame_phi per element: the 3 x 3 cell centers about it
	inline constexpr int n_frame_phi {9};

	/// Values of frame_c per element: 3 centers along each in-face axis
	inline constexpr int n_frame_c {6};

	/**
	* The surface elements as flat arrays, one value per element unless
	* said otherwise (see SurfaceElement for what each is).
	*/
	struct ElementsView
	{
		std::size_t n {};				///< Number of elements
		const int* zone {};				///< Zone of the plasma cell
		const int* i {};				///< x index of the plasma cell
		const int* j {};				///< y index of the plasma cell
		const int* k {};				///< z index of the plasma cell
		const int* face {};				///< Zones::Face on the wall
		const double* n_R {};			///< R part of the normal
		const double* n_Z {};			///< Z part of the normal
		const double* phi_min {};		///< Toroidal angle at one side
		const double* phi_max {};		///< At the other side
		const int* cartesian {};		///< 1 on a Cartesian zone

		// Curvilinear zones only (0 elsewhere)
		const int* curvilinear {};		///< 1 on a curvilinear zone
		const double* n_phi {};			///< phi part of the normal
		const double* frame_phi {};		///< The push's toroidal angle at
										///< the cell centers about the
										///< element (n_frame_phi each)
		const double* frame_c {};		///< Those centers' coordinates
										///< along the two in-face axes
										///< (n_frame_c each)
	};

	/**
	* The two computational axes in a face, in order (x, y, z without the
	* face's own).
	*
	* @param face Zones::Face (axis = face / 2).
	* @param[out] a1 First in-face axis.
	* @param[out] a2 Second.
	*/
	FLAN_HD inline void in_face_axes(const int face, int& a1, int& a2)
	{
		const int axis {face / 2};
		a1 = axis == 0 ? 1 : 0;
		a2 = axis == 2 ? 1 : 2;
	}

	/**
	* The toroidal angle the push gives a point on or next to a curvilinear
	* element: its bilinear interpolation between the cell centers about
	* the point, in the element's layer of cells.
	*
	* frame_phi holds the angle at the 3 x 3 centers about the element's
	* plasma cell along its two in-face axes (index 3 a + b, a along the
	* first, b along the second, 1 the cell itself), and frame_c their
	* coordinates (first axis then second). As in the push
	* (Zones::neighbor_index and Utilities::trilinear_box), the centers
	* used are the cell's and its neighbor on the point's side, with the
	* weight held to [0, 1]. At the edge of a zone the missing neighbor's
	* angle is the cell's own, so the angle is held there as the push's
	* is. Along the face's own axis the push holds the angle at the outer
	* centers too, which covers the half cell next to the face; the sheath
	* field and the starts and landings are all within it.
	*
	* @param el The elements.
	* @param e Index of the element (curvilinear).
	* @param pos The computational position of the point, 3 values.
	* @return The toroidal angle (rad).
	*/
	FLAN_HD inline double element_angle(const ElementsView& el,
		const std::size_t e, const double* pos)
	{
		int a1 {};
		int a2 {};
		in_face_axes(el.face[e], a1, a2);
		const double* c {el.frame_c + n_frame_c * e};
		const double* p {el.frame_phi + n_frame_phi * e};

		// The pair of centers on the point's side, and the weight
		auto pick = [](const double* cc, const double u, int& lo, double& t)
		{
			lo = u > cc[1] ? 1 : 0;
			const double w {(u - cc[lo]) / (cc[lo + 1] - cc[lo])};
			t = std::fmin(1.0, std::fmax(0.0, w));
		};
		int lo1 {};
		int lo2 {};
		double t1 {};
		double t2 {};
		pick(c, pos[a1], lo1, t1);
		pick(c + 3, pos[a2], lo2, t2);
		const double p00 {p[3 * lo1 + lo2]};
		const double p01 {p[3 * lo1 + lo2 + 1]};
		const double p10 {p[3 * (lo1 + 1) + lo2]};
		const double p11 {p[3 * (lo1 + 1) + lo2 + 1]};
		const double q0 {p00 + t2 * (p01 - p00)};
		const double q1 {p10 + t2 * (p11 - p10)};
		return q0 + t1 * (q1 - q0);
	}

	/**
	* Unit normal of an element into the plasma, in Cartesian (X, Y, Z),
	* at a point (SurfaceElement::normal_xyz): turned to the point's
	* toroidal angle, its z on a toroidal zone and element_angle on a
	* curvilinear one, and the same everywhere on a Cartesian zone.
	*
	* @param el The elements.
	* @param e Index of the element.
	* @param pos The computational position of the point, 3 values.
	* @param phi_sign Handedness of (R, phi, Z), +1 or -1.
	* @param[out] n The normal, 3 values.
	*/
	FLAN_HD inline void element_normal(const ElementsView& el,
		const std::size_t e, const double* pos, const double phi_sign,
		double* n)
	{
		if (el.cartesian[e])
		{
			n[0] = el.n_R[e];
			n[1] = el.n_Z[e];
			n[2] = 0.0;
			return;
		}
		const bool curv {el.curvilinear[e] != 0};
		const double phi {curv ? element_angle(el, e, pos) : pos[2]};
		const double n_phi {curv ? el.n_phi[e] : 0.0};
		const double c {std::cos(phi)};
		const double s {std::sin(phi)};
		n[0] = el.n_R[e] * c - n_phi * s;
		n[1] = phi_sign * (el.n_R[e] * s + n_phi * c);
		n[2] = el.n_Z[e];
	}
}
