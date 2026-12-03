#pragma once

/**
* @file  read_bkg.h
*
* @brief Header file for read_bkg.cpp
*/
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
}
