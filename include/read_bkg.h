#pragma once

/**
* @file  read_bkg.h
*
* @brief Header file for read_bkg.cpp
*/
#include <array>
#include <vector>

#include "background.h"
#include "flan_types.h"
#include "options.h"
#include "zones.h"

namespace Background
{
	Background read_bkg(const Options::Options& opts);

	Zones::Zones single_zone(std::vector<double>& x,
		std::vector<double>& y, std::vector<double>& z,
		std::vector<double>& grid_x, std::vector<double>& grid_y,
		std::vector<double>& grid_z, const Options::Options& opts);

	/**
	* How steeply field lines cross one face of a zone: the smallest and
	* largest |b . n| over the cells next to it (see field_line_crossing).
	* 0 where the field runs along the face, 1 where it is normal to it.
	*/
	struct FaceCrossing
	{
		double min_bn {};	///< Smallest |b . n| over the face's cells
		double max_bn {};	///< Largest |b . n|
		bool any {};		///< False if no cell had a field and a basis
	};

	std::array<FaceCrossing, Zones::num_faces> field_line_crossing(
		const Background& bkg, int zone);

	void check_wall_faces(const Background& bkg);
}
