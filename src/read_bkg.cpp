/**
* @file  read_bkg.cpp
*
* @brief Entry point for loading the plasma background, which dispatches to
*        the reader for the requested background source.
*/
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "background.h"
#include "flan_types.h"
#include "errors.h"
#include "options.h"
#include "output.h"
#include "read_gkyl.h"
#include "read_hermes.h"
#include "read_s3xe.h"
#include "read_slab.h"
#include "zones.h"

namespace Background
{
	namespace
	{
		/**
		* Prints the size of the background read: its grid (or zones and
		* cells) and its frames, for the Background section.
		*
		* @param bkg The background.
		*/
		void print_summary(const Background& bkg)
		{
			const Zones::Zones& zones {bkg.get_zones()};
			const int nzones {zones.get_nzones()};
			std::int64_t cells {};
			for (int z {}; z < nzones; ++z)
			{
				cells += static_cast<std::int64_t>(zones.get_n(z, 0))
					* zones.get_n(z, 1) * zones.get_n(z, 2);
			}
			if (nzones == 1)
			{
				Output::field("Grid", std::to_string(zones.get_n(0, 0))
					+ " x " + std::to_string(zones.get_n(0, 1)) + " x "
					+ std::to_string(zones.get_n(0, 2)) + " cells");
			}
			else
			{
				Output::field("Zones", Output::count(nzones) + ", "
					+ Output::count(cells) + " cells");
			}

			const std::vector<double>& times {bkg.get_times()};
			if (times.size() <= 1) Output::field("Frames", "1 (steady)");
			else
			{
				// The span, since frames can be close together late in a
				// run (0.5 us apart at t = 0.17 s), where the start and end
				// times would print the same
				Output::field("Frames", Output::count(static_cast<
					std::int64_t>(times.size())) + " over "
					+ Output::num(times.back() - times.front(), "s")
					+ ", from " + Output::together("t = " + Output::num(
					times.front(), "s")));
			}
		}
	}

	/**
	* Reads in the plasma background from the source chosen by the
	* bkg_source option.
	*
	* "slab" makes a box of plasma in simple fields from the slab_* options
	* with Slab::read_slab,
	* "gkeyll" loads a Gkeyll simulation with Gkyl::read_gkyl and
	* "soledge3x" loads a SOLEDGE3X simulation with S3X::read_s3xe and
	* "hermes" a HERMES simulation with Hermes::read_hermes. If the
	* source is not recognized, the run is stopped with Errors::fatal_error.
	* Options::set_bkg_source already rejects any other value, so this is
	* only a safeguard.
	*
	* What was read is summarized in the Background section of the output
	* (print_summary), after anything the reader printed.
	*
	* The zone particles start in (imp_zone_start_val, numbered from 1) must
	* be one of the background's zones, otherwise the run is stopped.
	*
	* @param opts Simulation options.
	* @return Background object holding the plasma background.
	*/
	Background read_bkg(const Options::Options& opts)
	{
		// Background object to fill in
		Background bkg {};

		// Make the slab background, plasma in simple fields set
		// by the slab_* options
		if (opts.bkg_source_int() == 0)
		{
			bkg = Slab::read_slab(opts);
		}

		// Load in a Gkeyll background
		else if (opts.bkg_source_int() == 1)
		{
			bkg = Gkyl::read_gkyl(opts);
		}

		// Load in a SOLEDGE3X background
		else if (opts.bkg_source_int() == 2)
		{
			bkg = S3X::read_s3xe(opts);
		}

		// Load in a HERMES (JAX-Hermes3) background
		else if (opts.bkg_source_int() == 3)
		{
			bkg = Hermes::read_hermes(opts);
		}

		// Unrecognized option
		else
		{
			Errors::fatal_error("bkg_source = " + opts.bkg_source() 
				+ " not recognized.");
		}

		// Particles start in a zone that exists
		print_summary(bkg);

		const int start_zone {opts.imp_zone_start_val()};
		if (start_zone < 1 || start_zone > bkg.get_nzones())
		{
			Errors::fatal_error("imp_zone_start_val = "
				+ std::to_string(start_zone) + ", but the background's "
				"zones are numbered 1 to " + std::to_string(bkg.get_nzones())
				+ ".");
		}

		return bkg;
	}  // read_bkg

	/**
	* Builds the zones for a background made of a single zone, such as a
	* Gkeyll or slab background.
	*
	* The grid vectors are moved in, so they are left empty. Each face of
	* the zone comes from the matching *bound_type option with
	* Zones::face_from_bound_type, e.g., a periodic min_ybound_type connects
	* the ymin face to the zone itself.
	*
	* @param x x cell centers.
	* @param y y cell centers.
	* @param z z cell centers.
	* @param grid_x x cell edges.
	* @param grid_y y cell edges.
	* @param grid_z z cell edges.
	* @param opts Simulation options.
	* @return Zones holding the one zone.
	*/
	Zones::Zones single_zone(std::vector<double>& x,
		std::vector<double>& y, std::vector<double>& z,
		std::vector<double>& grid_x, std::vector<double>& grid_y,
		std::vector<double>& grid_z, const Options::Options& opts)
	{
		Zones::Zones zones {};
		const int zone {zones.add_zone(std::move(x), std::move(y),
			std::move(z), std::move(grid_x), std::move(grid_y),
			std::move(grid_z))};

		zones.set_face(zone, Zones::xmin, Zones::face_from_bound_type(
			opts.min_xbound_type_int(), zone));
		zones.set_face(zone, Zones::xmax, Zones::face_from_bound_type(
			opts.max_xbound_type_int(), zone));
		zones.set_face(zone, Zones::ymin, Zones::face_from_bound_type(
			opts.min_ybound_type_int(), zone));
		zones.set_face(zone, Zones::ymax, Zones::face_from_bound_type(
			opts.max_ybound_type_int(), zone));
		zones.set_face(zone, Zones::zmin, Zones::face_from_bound_type(
			opts.min_zbound_type_int(), zone));
		zones.set_face(zone, Zones::zmax, Zones::face_from_bound_type(
			opts.max_zbound_type_int(), zone));

		return zones;
	}
}  // namespace Background
