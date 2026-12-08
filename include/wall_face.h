#pragma once
/**
* @file wall_face.h
*
* @brief The geometry of a wall face of a zone whose coordinates are
*        curvilinear (a Gkeyll grid), worked out by the background's
*        reader for the wall elements (Sputtering::Surface).
*/
#include <vector>

namespace Background
{
	/**
	* One wall face of a zone (a face with code Zones::face_wall) on a
	* curvilinear grid, cell by cell.
	*
	* On a toroidal zone (z is the toroidal angle) or a Cartesian one the
	* wall elements can be worked out from the cell corners alone, but on a
	* curvilinear grid (Gkeyll's field-aligned coordinates) the face can be
	* any of the six, its cells are curved, and the toroidal angle changes
	* across them in both directions. So the reader, which has the exact
	* geometry (for Gkeyll, the splines through its grid nodes), works out
	* what the elements need and stores it here.
	*
	* The face's two in-face axes are the other two of x, y and z, in that
	* order: a1 and a2 (y and z for an x face, x and z for a y face, x and
	* y for a z face). The face has n1 cells along a1 and n2 along a2, the
	* zone's own cells. Cell (i1, i2) is at index i1 * n2 + i2, and its
	* corner (c1, c2) (c1 = i1 or i1 + 1, likewise c2) at c1 * (n2 + 1) +
	* c2.
	*
	* Vectors are in cylindrical components (R, phi, Z) at the toroidal
	* angle of the point they belong to, where the Cartesian position of
	* (R, phi, Z) is (R cos phi, phi_sign R sin phi, Z) with the
	* background's phi_sign. The toroidal angles are continuous over the
	* face (not wrapped).
	*/
	struct WallFace
	{
		int zone {};		///< Zone the face belongs to
		int face {};		///< Which face (Zones::Face)
		int n1 {};			///< Cells along the first in-face axis
		int n2 {};			///< Cells along the second

		/// Corners of the cells, (n1 + 1) * (n2 + 1) each
		std::vector<double> corner_R {};	///< Major radius (m)
		std::vector<double> corner_Z {};	///< Vertical position (m)
		std::vector<double> corner_phi {};	///< Toroidal angle (rad)

		/// Centres of the cells, n1 * n2 each
		std::vector<double> R {};			///< Major radius (m)
		std::vector<double> Z {};			///< Vertical position (m)
		std::vector<double> phi {};			///< Toroidal angle (rad)
		std::vector<double> n_R {};			///< Unit normal into the
		std::vector<double> n_phi {};		///< plasma, cylindrical
		std::vector<double> n_Z {};			///< components at phi
		std::vector<double> area {};		///< Area of the cell face (m^2)
		std::vector<double> b_n {};			///< b . n, the magnetic field's
											///< unit vector along the
											///< normal into the plasma
	};
}
