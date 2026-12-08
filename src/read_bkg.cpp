/**
* @file  read_bkg.cpp
*
* @brief Entry point for loading the plasma background, which dispatches to
*        the reader for the requested background source.
*/
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "background.h"
#include "constants.h"
#include "flan_types.h"
#include "errors.h"
#include "options.h"
#include "output.h"
#include "read_bkg.h"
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

		print_summary(bkg);

		// Gkeyll's walls are named by its *bound_type options, so check
		// them against the field. The slab's (slab_wall) may lie along the
		// field by design, and other backgrounds take theirs from the mesh.
		if (opts.bkg_source_int() == 1) check_wall_faces(bkg);

		// Particles start in a zone that exists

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

namespace Background
{
	/**
	* How steeply field lines cross each face of a zone, from the
	* background's own fields: for every cell next to the face,
	* |b . n| with b = B / |B| in the first time frame and n the unit
	* normal of the face, grad a / |grad a| for the face's coordinate a
	* (the reciprocal basis vector). Both are Cartesian vectors at the same
	* point, so they can be dotted as they are, with no turn for the
	* toroidal angle.
	*
	* Nothing here depends on what x, y and z mean. In field-aligned
	* coordinates (Gkeyll) b . grad x = b . grad y = 0, so field lines
	* cross only the z faces, which is where they end on the targets.
	* Cells without a field or a basis vector are skipped.
	*
	* @param bkg Background with B and the reciprocal basis.
	* @param zone Zone whose faces are checked.
	* @return For each face (Zones::Face), the smallest and largest |b . n|
	*         over its cells, and whether any cell had both.
	*/
	std::array<FaceCrossing, Zones::num_faces> field_line_crossing(
		const Background& bkg, const int zone)
	{
		std::array<FaceCrossing, Zones::num_faces> out {};
		const Zones::Zones& zones {bkg.get_zones()};
		const auto& bX {bkg.get_bX()};
		const auto& bY {bkg.get_bY()};
		const auto& bZ {bkg.get_bZ()};
		if (bX.get_data().empty() || bkg.get_dxdX().get_data().empty())
			return out;

		// The reciprocal basis vector of each coordinate
		const std::array<std::array<const Vectors::ZonedVector<double>*,
			3>, 3> recp {{
			{&bkg.get_dxdX(), &bkg.get_dxdY(), &bkg.get_dxdZ()},
			{&bkg.get_dydX(), &bkg.get_dydY(), &bkg.get_dydZ()},
			{&bkg.get_dzdX(), &bkg.get_dzdY(), &bkg.get_dzdZ()}}};
		const std::array<int, 3> n {zones.get_n(zone, 0),
			zones.get_n(zone, 1), zones.get_n(zone, 2)};

		for (int f {}; f < Zones::num_faces; ++f)
		{
			const int a {f / 2};
			const int layer {(f & 1) == 1 ? n[a] - 1 : 0};
			FaceCrossing& c {out[f]};
			c.min_bn = 1.0;
			c.max_bn = 0.0;

			// The cells next to the face: index a held at its layer
			std::array<int, 3> lo {0, 0, 0};
			std::array<int, 3> hi {n};
			lo[a] = layer;
			hi[a] = layer + 1;
			for (int i {lo[0]}; i < hi[0]; ++i)
			for (int j {lo[1]}; j < hi[1]; ++j)
			for (int k {lo[2]}; k < hi[2]; ++k)
			{
				const std::array<double, 3> B {bX(zone, 0, i, j, k),
					bY(zone, 0, i, j, k), bZ(zone, 0, i, j, k)};
				const std::array<double, 3> g {(*recp[a][0])(zone, i, j, k),
					(*recp[a][1])(zone, i, j, k), (*recp[a][2])(zone, i, j, k)};
				const double B_len {std::hypot(B[0], B[1], B[2])};
				const double g_len {std::hypot(g[0], g[1], g[2])};
				if (!(B_len > 0.0 && g_len > 0.0)) continue;
				const double bn {std::abs(B[0] * g[0] + B[1] * g[1]
					+ B[2] * g[2]) / (B_len * g_len)};
				c.min_bn = std::min(c.min_bn, bn);
				c.max_bn = std::max(c.max_bn, bn);
				c.any = true;
			}
			if (!c.any) c = {};
		}
		return out;
	}

	/**
	* Checks the wall faces of a single-zone background against its
	* magnetic field, and reports them (Gkeyll).
	*
	* A wall (a *bound_type of "wall", Zones::face_wall) stands for a
	* material surface the plasma flows onto along the field, such as a
	* divertor target, so field lines have to end on it. Where they run
	* along the face (|b . n| below 1e-6 on all of its cells, that is, B
	* within 6e-5 degrees of the face everywhere) the plasma can't reach
	* it, and the run stops: the face is probably the wrong one. The
	* geometry can't tell a plate from a cut through the plasma, and the
	* background files don't say which faces Gkeyll treated as sheaths,
	* so the walls are named by the user rather than found.
	*
	* The walls and the range of angles between B and them are printed:
	* on the faces themselves where the reader worked out their geometry
	* (Background::get_wall_faces), at the cells next to them otherwise.
	* Absorbing faces that field lines end on are noted, since they may be
	* targets that were meant to be walls.
	*
	* Backgrounds with more than one zone take their faces from the mesh,
	* and are skipped, as are faces without B or a reciprocal basis.
	*
	* @param bkg The background, with its zones, B and reciprocal basis.
	*/
	void check_wall_faces(const Background& bkg)
	{
		const Zones::Zones& zones {bkg.get_zones()};
		if (zones.get_nzones() != 1) return;

		const std::array<std::string, Zones::num_faces> option {
			"min_xbound_type", "max_xbound_type", "min_ybound_type",
			"max_ybound_type", "min_zbound_type", "max_zbound_type"};
		const std::array<std::string, Zones::num_faces> label {
			"x min", "x max", "y min", "y max", "z min", "z max"};
		constexpr double min_bn {1e-6};

		auto crossing {field_line_crossing(bkg, 0)};

		// Where the reader worked out the faces' geometry, the field's
		// angle to them is known on the faces themselves, rather than at
		// the cells next to them
		for (const WallFace& wf : bkg.get_wall_faces())
		{
			if (wf.zone != 0 || wf.b_n.empty()) continue;
			FaceCrossing& c {crossing[wf.face]};
			c.min_bn = 1.0;
			c.max_bn = 0.0;
			for (const double bn : wf.b_n)
			{
				c.min_bn = std::min(c.min_bn, std::abs(bn));
				c.max_bn = std::max(c.max_bn, std::abs(bn));
			}
			c.any = true;
		}
		std::vector<int> walls {};
		std::vector<int> crossed {};
		double lo {1.0};
		double hi {0.0};
		for (int f {}; f < Zones::num_faces; ++f)
		{
			const int code {zones.get_face(0, static_cast<Zones::Face>(f))};
			const FaceCrossing& c {crossing[f]};
			const bool ends {c.any && c.max_bn >= min_bn};
			if (code == Zones::face_wall)
			{
				if (!c.any) continue;
				if (!ends)
				{
					Errors::fatal_error(option[f] + " is \"wall\", but the "
						"magnetic field runs along the " + label[f] + " face, "
						"so the plasma can't flow onto it. A wall is a face "
						"that field lines end on, such as a divertor target.");
				}
				walls.push_back(f);
				lo = std::min(lo, c.min_bn);
				hi = std::max(hi, c.max_bn);
			}
			else if (code == Zones::face_absorbing && ends)
			{
				crossed.push_back(f);
			}
		}

		auto join = [&label](const std::vector<int>& faces)
		{
			std::string text {};
			for (std::size_t m {}; m < faces.size(); ++m)
			{
				if (m > 0) text += m + 1 == faces.size() ? " and " : ", ";
				text += label[faces[m]];
			}
			return text;
		};
		if (!walls.empty())
		{
			auto degrees = [](const double bn)
				{return std::asin(std::min(bn, 1.0)) * 180.0 / Constants::pi;};
			const std::string lo_deg {Output::num(degrees(lo))};
			const std::string hi_deg {Output::num(degrees(hi))};
			Output::field("Walls", join(walls) + "; B meets "
				+ (walls.size() > 1 ? "them" : "it") + " at "
				+ (lo_deg == hi_deg ? hi_deg : lo_deg + " to " + hi_deg)
				+ " deg");
		}
		if (!crossed.empty())
		{
			std::string names {};
			for (std::size_t m {}; m < crossed.size(); ++m)
			{
				if (m > 0) names += m + 1 == crossed.size() ? " and " : ", ";
				names += option[crossed[m]];
			}
			Output::info("Field lines end on the " + join(crossed)
				+ (crossed.size() > 1 ? " faces" : " face") + ", which "
				"absorb particles. Setting " + names + " to \"wall\" makes "
				"them material walls (targets).");
		}
	}
}
