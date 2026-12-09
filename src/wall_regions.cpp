/**
* @file wall_regions.cpp
*
* @brief Regions of the wall made of the impurity (sput_wall_regions),
*        and the share of a surface element they cover.
*
* By default every wall surface element is made of the impurity. With
* sput_wall_regions set, only the parts of the wall inside the regions
* listed in that file are, each to its own coverage (the share of the
* wall there made of it, 0 to 1). A region is a polygon in the poloidal
* plane, optionally limited to a range of toroidal angle. The sputtered
* source and self-sputtering are scaled by each element's coverage.
*
* The file is plain text, one item per line, with "#" starting a comment:
*
*     outside 0.0             coverage outside every region (default 0)
*     region outer_target     starts a region; the name is optional
*     coverage 1.0            optional, default 1
*     phi -30 30              optional toroidal range
*     1.40 -1.30              vertices, R Z (m), 3 or more, in order
*     1.60 -1.30
*     1.60 -1.10
*     end                     ends the region
*
* The toroidal range is in degrees, and it can't be more than a whole
* turn; a range through 0 is written with a negative start, e.g. -30 30.
* On a Cartesian zone (the straight slab) R and Z stand for X and Y, and
* the range is one of Z in m, as for SurfaceElement. A last vertex the
* same as the first is dropped, so closed and open lists both work.
* Polygons can be concave but not self-intersecting.
*
* Where regions overlap, the last one listed wins. So a large region
* followed by smaller ones of other coverages makes patches and holes in
* it.
*
* A surface element covers a segment of the poloidal plane, from (R0, Z0)
* to (R1, Z1), over a toroidal extent [phi_lo, phi_hi]. Its coverage is
* the area-weighted mean of the coverage over that rectangle (segment x
* extent), worked out exactly (coverage): the points where the segment
* crosses a polygon edge and the ends of the toroidal ranges cut it into
* pieces that are each in one set of regions, and the middle of each
* piece gives its coverage. So an element cut by a polygon edge gets a
* fractional coverage, and the results don't jump as an edge is moved
* across a grid cell.
*
* Points on a polygon's edge are counted by the crossing-number rule
* (inside_polygon), which puts each point on an edge shared by two
* polygons into exactly one of them. So a wall tiled by regions that
* share edges is covered once everywhere, even where an element runs
* along a shared edge.
*/
#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "errors.h"
#include "wall_regions.h"


namespace WallRegions
{
	namespace
	{
		/// Cross product of the 2D vectors (ax, ay) and (bx, by)
		double cross(const double ax, const double ay, const double bx,
			const double by)
		{
			return ax * by - ay * bx;
		}

		/**
		* Sign of the turn from a to b to c: +1 anticlockwise, -1
		* clockwise, 0 collinear.
		*/
		int orientation(const double ax, const double ay, const double bx,
			const double by, const double cx, const double cy)
		{
			const double c {cross(bx - ax, by - ay, cx - ax, cy - ay)};
			return (c > 0.0) - (c < 0.0);
		}

		/**
		* Whether c, collinear with a and b, lies on the segment from a to
		* b (its ends included).
		*/
		bool on_segment(const double ax, const double ay, const double bx,
			const double by, const double cx, const double cy)
		{
			return std::min(ax, bx) <= cx && cx <= std::max(ax, bx)
				&& std::min(ay, by) <= cy && cy <= std::max(ay, by);
		}

		/**
		* Whether the segments p1-p2 and q1-q2 meet, touching included.
		* Used to refuse self-intersecting polygons, so it errs toward
		* finding a meeting.
		*/
		bool segments_meet(const double p1x, const double p1y,
			const double p2x, const double p2y, const double q1x,
			const double q1y, const double q2x, const double q2y)
		{
			const int o1 {orientation(p1x, p1y, p2x, p2y, q1x, q1y)};
			const int o2 {orientation(p1x, p1y, p2x, p2y, q2x, q2y)};
			const int o3 {orientation(q1x, q1y, q2x, q2y, p1x, p1y)};
			const int o4 {orientation(q1x, q1y, q2x, q2y, p2x, p2y)};
			if (o1 != o2 && o3 != o4) return true;
			if (o1 == 0 && on_segment(p1x, p1y, p2x, p2y, q1x, q1y))
				return true;
			if (o2 == 0 && on_segment(p1x, p1y, p2x, p2y, q2x, q2y))
				return true;
			if (o3 == 0 && on_segment(q1x, q1y, q2x, q2y, p1x, p1y))
				return true;
			return o4 == 0 && on_segment(q1x, q1y, q2x, q2y, p2x, p2y);
		}

		/**
		* Checks a region's polygon, stopping the run if it isn't a simple
		* polygon: fewer than 3 vertices, a vertex repeated next to itself,
		* no area, an edge folding back on the one before it, or two edges
		* crossing or touching.
		*
		* @param r The region.
		* @param where The file and the line the region ends on, for the
		*        messages.
		*/
		void check_polygon(const Region& r, const std::string& where)
		{
			const std::size_t n {r.R.size()};
			const std::string what {where + ": region \"" + r.name + "\""};
			if (n < 3)
			{
				Errors::fatal_error(what + " has " + std::to_string(n)
					+ " vertices; a polygon needs at least 3.");
			}

			double area2 {};
			for (std::size_t i {}; i < n; ++i)
			{
				const std::size_t j {(i + 1) % n};
				if (r.R[i] == r.R[j] && r.Z[i] == r.Z[j])
				{
					Errors::fatal_error(what + " repeats vertex "
						+ std::to_string(i + 1) + " next to itself.");
				}
				area2 += cross(r.R[i], r.Z[i], r.R[j], r.Z[j]);
			}
			if (area2 == 0.0)
			{
				Errors::fatal_error(what + " has no area: its vertices "
					"are all on a line.");
			}

			// Edge i runs from vertex i to vertex i + 1. Neighboring edges
			// share a vertex, so they only go wrong by folding back along
			// each other; the rest mustn't meet at all.
			for (std::size_t i {}; i < n; ++i)
			{
				const std::size_t i1 {(i + 1) % n};
				const std::size_t i2 {(i + 2) % n};
				const double ax {r.R[i1] - r.R[i]};
				const double ay {r.Z[i1] - r.Z[i]};
				const double bx {r.R[i2] - r.R[i1]};
				const double by {r.Z[i2] - r.Z[i1]};
				if (cross(ax, ay, bx, by) == 0.0 && ax * bx + ay * by < 0.0)
				{
					Errors::fatal_error(what + " folds back on itself at "
						"vertex " + std::to_string(i1 + 1) + ".");
				}
				for (std::size_t j {i + 2}; j < n; ++j)
				{
					if (i == 0 && j == n - 1) continue;
					const std::size_t j1 {(j + 1) % n};
					if (segments_meet(r.R[i], r.Z[i], r.R[i1], r.Z[i1],
						r.R[j], r.Z[j], r.R[j1], r.Z[j1]))
					{
						Errors::fatal_error(what + " crosses itself: edges "
							+ std::to_string(i + 1) + " and "
							+ std::to_string(j + 1) + " meet. Regions "
							"must be simple polygons.");
					}
				}
			}
		}

		/**
		* Reads a number, stopping the run if the text isn't all one
		* finite number.
		*/
		double to_number(const std::string& s, const std::string& where)
		{
			double v {};
			const char* begin {s.data()};
			const char* end {s.data() + s.size()};
			// from_chars doesn't take a leading +
			if (begin != end && *begin == '+') ++begin;
			const auto [ptr, ec] {std::from_chars(begin, end, v)};
			if (ec != std::errc {} || ptr != end || !std::isfinite(v))
			{
				Errors::fatal_error(where + ": \"" + s + "\" isn't a "
					"number.");
			}
			return v;
		}

		/// A coverage, which has to be from 0 to 1
		double to_coverage(const std::string& s, const std::string& where)
		{
			const double c {to_number(s, where)};
			if (c < 0.0 || c > 1.0)
			{
				Errors::fatal_error(where + ": a coverage has to be from 0 "
					"to 1, not " + s + ".");
			}
			return c;
		}

		/// The toroidal range of a region in the element's units: radians
		/// with periodic, else as given (m)
		struct PhiRange
		{
			bool all {};		///< Covers every angle
			double lo {};
			double hi {};
		};

		PhiRange phi_range(const Region& r, const bool periodic)
		{
			if (!r.has_phi) return {true};
			if (!periodic) return {false, r.phi_lo, r.phi_hi};
			constexpr double deg {std::numbers::pi / 180.0};
			if (r.phi_hi - r.phi_lo >= 360.0) return {true};
			return {false, r.phi_lo * deg, r.phi_hi * deg};
		}

		/**
		* Whether a toroidal angle (or Z) is in a range, [lo, hi): with
		* periodic, after taking the angle to the turn starting at lo.
		*/
		bool in_range(const PhiRange& p, const double phi,
			const bool periodic)
		{
			if (p.all) return true;
			if (!periodic) return p.lo <= phi && phi < p.hi;
			constexpr double turn {2.0 * std::numbers::pi};
			double d {std::fmod(phi - p.lo, turn)};
			if (d < 0.0) d += turn;
			return d < p.hi - p.lo;
		}
	}

	/**
	* Whether a point is inside a polygon, by the crossing-number rule (a
	* ray toward +R crosses the edges an odd number of times).
	*
	* Each edge counts its lower end and not its upper one in Z, and a
	* point exactly on an edge is inside only if the edge is on its +R
	* side. These are the usual half-open rules: they put every point of
	* the plane, edges included, in exactly one of a set of polygons that
	* tile it, so neighboring regions don't both claim their shared edge.
	*
	* @param R The vertices' R, in order, the first not repeated.
	* @param Z The vertices' Z.
	* @param r R of the point.
	* @param z Z of the point.
	* @return True if the point is inside.
	*/
	bool inside_polygon(const std::vector<double>& R,
		const std::vector<double>& Z, const double r, const double z)
	{
		bool inside {};
		const std::size_t n {R.size()};
		for (std::size_t i {}, j {n - 1}; i < n; j = i++)
		{
			if ((Z[i] > z) != (Z[j] > z)
				&& r < (R[j] - R[i]) * (z - Z[i]) / (Z[j] - Z[i]) + R[i])
			{
				inside = !inside;
			}
		}
		return inside;
	}

	namespace
	{
		/// Whether a point is in a region: in its polygon and its toroidal
		/// range
		bool in_region(const Region& r, const double R, const double Z,
			const double phi, const bool periodic)
		{
			return in_range(phi_range(r, periodic), phi, periodic)
				&& inside_polygon(r.R, r.Z, R, Z);
		}
	}

	/**
	* Reads the regions from a sput_wall_regions file (format at the top
	* of this file), stopping the run with the line at fault if the file
	* can't be read or something in it is wrong.
	*
	* @param path The file.
	*/
	Regions::Regions(const std::string& path) : m_path {path}
	{
		std::ifstream in {path};
		if (!in)
		{
			Errors::fatal_error("The wall regions file (sput_wall_regions) "
				+ path + " can't be opened.");
		}

		bool have_outside {};
		bool in_region {};
		bool have_coverage {};
		Region region {};
		std::string line {};
		int line_num {};
		std::string where {};
		while (std::getline(in, line))
		{
			++line_num;
			where = path + ", line " + std::to_string(line_num);
			const std::size_t hash {line.find('#')};
			if (hash != std::string::npos) line.erase(hash);
			std::istringstream ss {line};
			std::vector<std::string> t {};
			for (std::string w; ss >> w;) t.push_back(w);
			if (t.empty()) continue;

			const std::string& key {t[0]};
			auto expect = [&](const std::size_t n)
			{
				if (t.size() != n)
				{
					Errors::fatal_error(where + ": \"" + key + "\" takes "
						+ std::to_string(n - 1) + " value"
						+ (n == 2 ? "" : "s") + ".");
				}
			};

			if (key == "region")
			{
				if (in_region)
				{
					Errors::fatal_error(where + ": a new region starts "
						"before region \"" + region.name + "\" has its "
						"\"end\".");
				}
				region = {};
				for (std::size_t k {1}; k < t.size(); ++k)
					region.name += (k > 1 ? " " : "") + t[k];
				if (region.name.empty())
				{
					region.name = "region "
						+ std::to_string(m_regions.size() + 1);
				}
				in_region = true;
				have_coverage = false;
			}
			else if (key == "end")
			{
				expect(1);
				if (!in_region)
				{
					Errors::fatal_error(where + ": \"end\" with no region "
						"to end.");
				}

				// A closing vertex the same as the first is dropped
				const std::size_t n {region.R.size()};
				if (n > 1 && region.R[0] == region.R[n - 1]
					&& region.Z[0] == region.Z[n - 1])
				{
					region.R.pop_back();
					region.Z.pop_back();
				}
				check_polygon(region, where);
				m_regions.push_back(region);
				in_region = false;
			}
			else if (key == "outside")
			{
				expect(2);
				if (in_region)
				{
					Errors::fatal_error(where + ": \"outside\" goes outside "
						"the regions, not in one.");
				}
				if (have_outside)
				{
					Errors::fatal_error(where + ": \"outside\" is given "
						"twice.");
				}
				m_outside = to_coverage(t[1], where);
				have_outside = true;
			}
			else if (key == "coverage" || key == "phi")
			{
				expect(key == "phi" ? 3 : 2);
				if (!in_region)
				{
					Errors::fatal_error(where + ": \"" + key + "\" goes in a "
						"region (between \"region\" and \"end\").");
				}
				if (key == "coverage")
				{
					if (have_coverage)
					{
						Errors::fatal_error(where + ": region \""
							+ region.name + "\" has its coverage twice.");
					}
					region.coverage = to_coverage(t[1], where);
					have_coverage = true;
				}
				else
				{
					if (region.has_phi)
					{
						Errors::fatal_error(where + ": region \""
							+ region.name + "\" has its phi range twice.");
					}
					region.phi_lo = to_number(t[1], where);
					region.phi_hi = to_number(t[2], where);
					if (!(region.phi_hi > region.phi_lo))
					{
						Errors::fatal_error(where + ": the end of a phi "
							"range has to be above its start. For a range "
							"through 0, start it below 0 (e.g. -30 30).");
					}
					region.has_phi = true;
				}
			}
			else
			{
				// Anything else has to be a vertex: two numbers
				const bool numeric {t[0].find_first_not_of("+-.0123456789eE")
					== std::string::npos};
				if (!numeric)
				{
					Errors::fatal_error(where + ": \"" + key + "\" isn't "
						"something a wall regions file has (outside, "
						"region, coverage, phi, end, or a vertex R Z).");
				}
				if (t.size() != 2)
				{
					Errors::fatal_error(where + ": a vertex is two "
						"numbers, R and Z.");
				}
				if (!in_region)
				{
					Errors::fatal_error(where + ": a vertex outside a "
						"region (between \"region\" and \"end\").");
				}
				region.R.push_back(to_number(t[0], where));
				region.Z.push_back(to_number(t[1], where));
			}
		}

		if (in_region)
		{
			Errors::fatal_error(path + ": region \"" + region.name + "\" "
				"has no \"end\".");
		}
		if (m_regions.empty())
		{
			Errors::fatal_error("The wall regions file (sput_wall_regions) "
				+ path + " has no regions.");
		}
	}

	/**
	* The coverage at a point: that of the last region containing it, or
	* the outside value if none does.
	*
	* @param R R of the point (m), or X on a Cartesian zone.
	* @param Z Z of the point (m), or Y.
	* @param phi Toroidal angle (rad), or Z (m) on a Cartesian zone.
	* @param periodic Whether phi is a toroidal angle (false on a
	*        Cartesian zone).
	* @return The coverage, 0 to 1.
	*/
	double Regions::coverage_at(const double R, const double Z,
		const double phi, const bool periodic) const
	{
		for (auto r {m_regions.rbegin()}; r != m_regions.rend(); ++r)
			if (in_region(*r, R, Z, phi, periodic)) return r->coverage;
		return m_outside;
	}

	/**
	* Cuts the rectangle of an element's segment in the poloidal plane
	* and its toroidal extent into pieces that are each inside the same
	* regions all over.
	*
	* The segment is cut where it crosses an edge of any polygon (and,
	* where it runs along an edge, at the ends of that edge), and the
	* extent at the ends of any toroidal range, repeated every turn with
	* periodic. What holds at a piece's middle then holds for the whole
	* piece, exactly, for the prisms the regions are. A segment of zero
	* length is only a point, and a toroidal extent of zero only an angle.
	*
	* @param R0 R of the segment's start (m), or X on a Cartesian zone.
	* @param Z0 Z of the segment's start (m), or Y.
	* @param R1 R of its end.
	* @param Z1 Z of its end.
	* @param phi_lo Start of the toroidal extent (rad), or of the Z
	*        extent (m) on a Cartesian zone. Angles needn't be wrapped.
	* @param phi_hi End of the extent.
	* @param periodic Whether phi is a toroidal angle (false on a
	*        Cartesian zone).
	* @return The pieces' middles and their shares of the rectangle,
	*         which add up to 1.
	*/
	std::vector<Piece> Regions::pieces(const double R0, const double Z0,
		const double R1, const double Z1, double phi_lo, double phi_hi,
		const bool periodic) const
	{
		if (phi_hi < phi_lo) std::swap(phi_lo, phi_hi);

		// Cuts along the segment, as fractions of it
		std::vector<double> s_cuts {0.0, 1.0};
		const double dx {R1 - R0};
		const double dy {Z1 - Z0};
		const double len2 {dx * dx + dy * dy};
		if (len2 > 0.0)
		{
			auto add_s = [&](const double s)
			{
				if (s > 0.0 && s < 1.0) s_cuts.push_back(s);
			};
			for (const Region& r : m_regions)
			{
				const std::size_t n {r.R.size()};
				for (std::size_t i {}; i < n; ++i)
				{
					const std::size_t j {(i + 1) % n};
					const double ex {r.R[j] - r.R[i]};
					const double ey {r.Z[j] - r.Z[i]};
					const double px {r.R[i] - R0};
					const double py {r.Z[i] - Z0};
					const double den {cross(dx, dy, ex, ey)};
					const double scale {std::sqrt(len2 * (ex * ex
						+ ey * ey))};
					if (std::abs(den) > 1e-12 * scale)
					{
						// Where the lines cross, if it's on the edge
						const double t {cross(px, py, dx, dy) / den};
						if (t >= 0.0 && t <= 1.0)
							add_s(cross(px, py, ex, ey) / den);
					}
					else if (std::abs(cross(px, py, dx, dy))
						<= 1e-12 * std::sqrt(len2) * (std::sqrt(px * px
						+ py * py) + std::sqrt(len2)))
					{
						// Along the same line: cut at the edge's ends
						add_s((px * dx + py * dy) / len2);
						add_s(((px + ex) * dx + (py + ey) * dy) / len2);
					}
				}
			}
		}
		std::sort(s_cuts.begin(), s_cuts.end());

		// Cuts across the toroidal extent
		std::vector<double> p_cuts {phi_lo, phi_hi};
		if (phi_hi > phi_lo)
		{
			auto add_p = [&](const double p)
			{
				if (p > phi_lo && p < phi_hi) p_cuts.push_back(p);
			};
			constexpr double turn {2.0 * std::numbers::pi};
			for (const Region& r : m_regions)
			{
				const PhiRange pr {phi_range(r, periodic)};
				if (pr.all) continue;
				if (!periodic)
				{
					add_p(pr.lo);
					add_p(pr.hi);
					continue;
				}
				const double k_lo {std::floor((phi_lo - pr.hi) / turn)};
				const double k_hi {std::ceil((phi_hi - pr.lo) / turn)};
				for (double k {k_lo}; k <= k_hi; k += 1.0)
				{
					add_p(pr.lo + k * turn);
					add_p(pr.hi + k * turn);
				}
			}
		}
		std::sort(p_cuts.begin(), p_cuts.end());

		// The pieces. An extent of zero is one piece of weight 1. A
		// segment of zero length needs no such care: it has no cuts
		// inside, and every point along it is the same.
		auto middles = [](const std::vector<double>& cuts)
		{
			std::vector<std::pair<double, double>> out {};	// middle, weight
			const double total {cuts.back() - cuts.front()};
			if (!(total > 0.0)) return decltype(out) {{cuts.front(), 1.0}};
			for (std::size_t k {}; k + 1 < cuts.size(); ++k)
			{
				const double w {cuts[k + 1] - cuts[k]};
				if (w > 0.0)
					out.emplace_back(0.5 * (cuts[k] + cuts[k + 1]), w / total);
			}
			return out;
		};
		std::vector<Piece> out {};
		for (const auto& [s, ws] : middles(s_cuts))
		for (const auto& [p, wp] : middles(p_cuts))
			out.push_back({R0 + s * dx, Z0 + s * dy, p, ws * wp});
		return out;
	}

	/**
	* The coverage of a surface element: the mean coverage over the
	* rectangle of its segment in the poloidal plane and its toroidal
	* extent, weighted by area. Each of its pieces (see pieces) takes the
	* coverage at its middle (coverage_at). See pieces for the arguments.
	*
	* @return The coverage, 0 to 1.
	*/
	double Regions::coverage(const double R0, const double Z0,
		const double R1, const double Z1, const double phi_lo,
		const double phi_hi, const bool periodic) const
	{
		double sum {};
		for (const Piece& p : pieces(R0, Z0, R1, Z1, phi_lo, phi_hi,
			periodic))
		{
			sum += p.weight * coverage_at(p.R, p.Z, p.phi, periodic);
		}
		return sum;
	}

	/**
	* The share of a surface element inside each region, each on its
	* own: where regions overlap, the element's part there counts for
	* every one of them. Used to find regions that cover none of the
	* wall, and the wall area in each. See pieces for the arguments.
	*
	* @return The share inside each region, in the file's order.
	*/
	std::vector<double> Regions::shares(const double R0, const double Z0,
		const double R1, const double Z1, const double phi_lo,
		const double phi_hi, const bool periodic) const
	{
		std::vector<double> out(m_regions.size());
		for (const Piece& p : pieces(R0, Z0, R1, Z1, phi_lo, phi_hi,
			periodic))
		{
			for (std::size_t r {}; r < m_regions.size(); ++r)
			{
				if (in_region(m_regions[r], p.R, p.Z, p.phi, periodic))
					out[r] += p.weight;
			}
		}
		return out;
	}

	/**
	* @name Accessors
	* The file the regions were read from, the coverage outside every
	* region, and the regions in the file's order.
	*/
	///@{
	const std::string& Regions::path() const {return m_path;}
	double Regions::outside() const {return m_outside;}
	const std::vector<Region>& Regions::regions() const {return m_regions;}
	///@}
}
