#pragma once
/**
* @file wall_regions.h
*
* @brief Header file for wall_regions.cpp: regions of the wall made of
*        the impurity, and the share of a surface element they cover.
*/
#include <string>
#include <vector>


namespace WallRegions
{
	/**
	* One region of the wall: a polygon in the poloidal plane (R, Z), or
	* (X, Y) on a Cartesian zone, optionally limited to a range of the
	* toroidal angle (Z on a Cartesian zone). The region is the prism of
	* the polygon over that range, or over every angle without one.
	*/
	struct Region
	{
		std::string name {};	///< Name, used only in the output
		double coverage {1.0};	///< Share of the wall in it made of the
								///< impurity, 0 to 1
		bool has_phi {};		///< Limited to a toroidal range
		double phi_lo {};		///< Start of the range: degrees, or m on
								///< a Cartesian zone
		double phi_hi {};		///< End of the range, above phi_lo
		std::vector<double> R {};	///< Vertices' R (m), in order, the
									///< first not repeated at the end
		std::vector<double> Z {};	///< Vertices' Z (m)
	};

	/// A piece of an element, inside the same regions all over
	/// (Regions::pieces)
	struct Piece
	{
		double R {};		///< R of its middle (m), or X
		double Z {};		///< Z of its middle (m), or Y
		double phi {};		///< Toroidal angle of its middle (rad), or Z
		double weight {};	///< Its share of the element
	};

	/**
	* The regions of the wall made of the impurity, read from a
	* sput_wall_regions file (see wall_regions.cpp for the format), and
	* the coverage of a surface element: the share of it made of the
	* impurity. See wall_regions.cpp for the member function docs.
	*/
	class Regions
	{
	private:
		std::string m_path {};				///< File they were read from
		double m_outside {};				///< Coverage outside every region
		std::vector<Region> m_regions {};	///< In the file's order

	public:
		Regions() = default;

		explicit Regions(const std::string& path);

		std::vector<Piece> pieces(double R0, double Z0, double R1,
			double Z1, double phi_lo, double phi_hi, bool periodic) const;

		double coverage(double R0, double Z0, double R1, double Z1,
			double phi_lo, double phi_hi, bool periodic) const;

		std::vector<double> shares(double R0, double Z0, double R1,
			double Z1, double phi_lo, double phi_hi, bool periodic) const;

		double coverage_at(double R, double Z, double phi,
			bool periodic) const;

		const std::string& path() const;
		double outside() const;
		const std::vector<Region>& regions() const;
	};

	bool inside_polygon(const std::vector<double>& R,
		const std::vector<double>& Z, double r, double z);
}
