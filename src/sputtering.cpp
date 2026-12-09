/**
* @file sputtering.cpp
*
* @brief Sputtering of wall surfaces by the background plasma.
*
* The parts: the sputtering yield, the wall surfaces that get sputtered,
* the sputtered source and its atoms, and where they land again.
*
* Yield (YieldTable)
* ------------------
* The sputtering yield Y (sputtered atoms per incident ion) depends on the
* incident ion's energy E and angle from the surface normal. It is read
* from a table made with RustBCA by python/rustbca_yields.py (see
* data/sputtering/) and bilinearly interpolated, linear in log10(E) and in
* angle.
*
* Wall surfaces (Surface)
* -----------------------
* SOLEDGE3X doesn't fit its mesh to the wall. Its mesh runs past the wall,
* and a mask, chi, marks the cells inside the wall (chi = 1) and in the
* plasma (chi = 0). So the surface the plasma touches is wherever a plasma
* cell sits next to a wall cell. Seen in the poloidal (R, Z) plane, that's
* a staircase of cell faces, while the real wall, which SOLEDGE3X's mesh
* file also has as an outline (a polygon, see Background::WallPolygon),
* runs smoothly through it:
*
*                      chi = 1 (wall)
*              +----+----+----+----+
*              |    |    | \  |    |          \  = wall outline
*              +----+----+--\-+----+          ## = staircase of faces
*              |    |    |   \|    |               between chi = 0 and
*              +----+----##===\====+               chi = 1 cells
*              |    |    #|    \   |
*              +----#====#+-----\--+
*              |    #     |      \ |
*              +----+-----+-------\+
*                      chi = 0 (plasma)
*
* Neither is good enough alone:
*
* - The staircase faces are where particles can actually be: a particle
*   in a chi = 1 cell is absorbed (s3x_chi_absorb), so a sputtered atom
*   has to start in the plasma cell next to the face. The face also tells
*   us which plasma cell's density, temperature, etc. to use. But the
*   faces point along the grid (each is a psi or theta face), not
*   perpendicular to the wall, and there's more of them than there is
*   wall: a staircase is longer than the slope it follows, up to sqrt(2)
*   times for a wall at 45 degrees to the grid.
*
* - The wall outline has the right direction and length, but it cuts
*   through cells, often through chi = 1 cells, so it doesn't say where in
*   the grid to start a particle or which cell's plasma to use.
*
* So each staircase face becomes a surface element (SurfaceElement) that
* keeps the face's position and plasma cell, but takes its direction from
* the wall outline:
*
* 1. Normal. The element's unit normal n_wall is the normal of the wall
*    outline segment nearest to the middle of the face, pointed into the
*    plasma. This is the normal to use for the ion flux onto the wall
*    (which goes as b . n) and for the direction sputtered atoms leave in.
*
* 2. Area. The face's own area A_face is projected onto the wall:
*    A = A_face |n_face . n_wall|, where n_face is the face's own normal.
*    This makes the areas add up to the wall's, not the longer
*    staircase's. Take a stretch of wall of length L at angle a to one
*    grid direction. The steps under it have faces along that direction
*    adding up to L |cos(a)|, whose normals are at angle a to n_wall, and
*    faces along the other direction adding up to L |sin(a)|, whose
*    normals are at 90 - a to it. Projected, they add up to
*    L cos^2(a) + L sin^2(a) = L.
*
* Where the nearest wall segment is far from a face (more than
* max_wall_dist cell widths), the outline doesn't describe that part of
* the wall. That happens, e.g., where chi marks something the outline
* doesn't include. Then the element falls back to the face's own normal
* and area (SurfaceElement::fallback), which is the best that's known
* there. The same happens for every face if the mesh file has no
* outline.
*
* Everything is done per toroidal cell, so each face appears once in
* every toroidal cell of its zone, with that cell's range of phi.
*
* Grids fitted to the targets (HERMES) are simpler. A hypnotoad grid ends
* at the divertor targets, so the targets are the zone faces marked as wall
* faces (Zones::face_wall), there's no wall mask, and the plasma cells
* along a target are the ones whose plasma hits it. Every cell face on a
* wall face is an element with its own normal and area, which are the
* target's, so nothing falls back and no outline is needed. The ion flux
* onto it is then the flow along the field through the target face,
* n u_par b . n, the same as for a staircase face with the true normal.
*
* Sputtered source (Source)
* -------------------------
* For every surface element and background time frame, the rate atoms are
* sputtered off it (atoms/s) is
*
*     S = Gamma x Y_eff x A
*
* using the plasma in the element's plasma cell (no interpolation):
*
* - Gamma is the flux of background ions onto the wall (m^-2 s^-1). Ions
*   move along the field with the parallel flow u_par and across it with
*   the E x B drift v_E, so the velocity into the wall is
*   -(u_par b_hat + v_E) . n_wall (n_wall points into the plasma), and
*   Gamma = n_i max(0, that). The two parts are perpendicular, separate
*   pieces of the motion, so they're kept separately too (flux_par,
*   flux_exb). The background's flow also has the grad-B drift, which
*   isn't used: it's mostly a magnetization flow that doesn't carry
*   particles onto the wall. sput_flux_opt = "parallel" leaves out the
*   E x B part, and sput_bohm_floor = "on" makes the parallel flow onto
*   the wall at least the sound speed.
*
* - Y_eff is the sputtering yield averaged over the energies the ions hit
*   the wall with, at the fixed angle sput_angle_val. Only the ions
*   sputter: electrons are far too light to knock a W atom loose. Te only
*   comes in through the sheath potential, which the electrons set and
*   the ions are accelerated by. An ion falls through
*   the sheath and presheath potential, gaining E_sheath (sheath_energy),
*   on top of its thermal energy. The thermal energy of the ions hitting
*   a wall is that of a Maxwellian weighted by their speed into it, which
*   is a Gamma(2, Ti) distribution, p(eps) = eps / Ti^2 exp(-eps / Ti)
*   (mean 2 Ti). Y_eff = int Y(E_sheath + eps) p(eps) d eps
*   (effective_yield). Averaging matters near threshold, where Y rises
*   steeply: Y at the mean energy can be far from the mean of Y.
*
* - A is the element's area (see Surface).
*
* Starting the sputtered atoms (Source::sample_birth)
* ----------------------------------------------------
* With imp_source_opt = "sputter", every particle is a W atom sputtered off
* the wall:
*
* 1. Which element and when. Over the run, frame t stands for the times
*    nearest to it, a window of length dt_t, so element e sputters
*    S_e(t) dt_t atoms in it. A (frame, element) pair is picked with that
*    weight, and the time uniformly in the frame's window.
* 2. Where. Uniformly along the element's face and its range of phi, just
*    inside the plasma cell (a thousandth of a cell from the face).
* 3. Which ion did it. With impurity ions sputtering too (sput_proj_*),
*    first which projectile and charge (a channel), in proportion to the
*    atoms each sputters at the element; without them it's always the
*    background ions and nothing is drawn. Only the fast ions sputter
*    near threshold, so the energy of the ion is picked from the ions
*    that sputter, whose energies go as Y(E) p(eps), the same integrand
*    as Y_eff (sample_impact_energy), with the projectile's table and its
*    charge's sheath energy (or from its impact samples with the sheath
*    model).
* 4. How fast. The sputtered atom's energy is from the Thompson
*    distribution, f(E) ~ E / (E + E_b)^3, with E_b the target's surface
*    binding energy from the yield table. It's cut off at the most energy
*    the ion can give a target atom in one collision,
*    Lambda E_ion, Lambda = 4 m1 m2 / (m1 + m2)^2 (0.043 for D on W, 0.23
*    for C, 0.29 for O)
*    (sample_thompson).
* 5. Which way. A cosine distribution about the element's normal, which
*    is the most common angular distribution of sputtered atoms
*    (cosine_direction).
*
* The atom starts neutral. Its weight, the atoms/s it stands for, is
* source_rate() / imp_num, where source_rate() is the total rate averaged
* over the frames' windows. Atoms are picked in proportion to where they're
* sputtered, so they all have the same weight.
*
* One artifact: the atom starts at a staircase face, but its direction is
* about the wall outline's normal, which can be tilted from the face's. A
* direction that points back through the face goes into the wall cell and
* is absorbed on its first step (with s3x_chi_absorb = "on"). For a cosine
* distribution, that's 0.8% of atoms where the two normals are 10 degrees
* apart, 7% at 30 degrees and 15% at 45 degrees.
*
* Redeposition (Deposition)
* -------------------------
* An atom that moves into a wall cell (chi = 1) is absorbed by the boundary
* check, which then puts it on the surface element between that wall cell
* and the plasma cell it came from (each element knows its wall cell). An
* atom's weight is the atoms/s it stands for, so adding up the weights
* landing on an element gives the rate atoms are redeposited there, and
* subtracting it from the element's source gives its net erosion. How
* long after being sputtered each atom landed, and its charge then, are
* tallied too. On a grid fitted to the targets, an atom absorbed at a wall
* face is put on the element at the cell of the face it crossed. On a
* SOLEDGE3X background the wall faces (the ends of the zones) are inside
* the material, with no elements on them, so atoms absorbed there are only
* counted in total.
*/

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include "mpi.h"

#include "background.h"
#include "constants.h"
#include "errors.h"
#include "hdf5_utils.h"
#include "indices.h"
#include "openadas.h"
#include "options.h"
#include "output.h"
#include "sheath.h"
#include "sputtering.h"
#include "zones.h"

#ifdef USE_CUDA
#include <cuda_runtime.h>
#endif


namespace Sputtering
{
	namespace
	{
		/**
		* Finds the interval of a sorted grid to interpolate in.
		*
		* @param grid Strictly increasing values, at least two.
		* @param value Value to find. Must be within the grid.
		* @return Index i of the lower end of the interval, so the value is
		*         between grid[i] and grid[i + 1], from 0 to size - 2.
		*/
		std::size_t lower_index(const std::vector<double>& grid,
			const double value)
		{
			const auto upper {std::upper_bound(grid.begin(), grid.end(),
				value)};
			const std::size_t i {static_cast<std::size_t>(
				std::max<std::ptrdiff_t>(upper - grid.begin() - 1, 0))};
			return std::min(i, grid.size() - 2);
		}

		/**
		* Checks that a grid has at least two values and is strictly
		* increasing, stopping the run if not.
		*
		* @param grid Values to check.
		* @param name Name of the grid, for the error message.
		* @param path File the grid is from, for the error message.
		*/
		void check_grid(const std::vector<double>& grid,
			const std::string& name, const std::string& path)
		{
			if (grid.size() < 2)
			{
				Errors::fatal_error("The sputtering yield table " + path
					+ " has " + std::to_string(grid.size()) + " " + name
					+ " value(s). At least 2 are needed to interpolate.");
			}
			for (std::size_t i {1}; i < grid.size(); ++i)
			{
				if (!(grid[i] > grid[i - 1]))
				{
					Errors::fatal_error("The " + name + " values in the "
						"sputtering yield table " + path + " are not "
						"strictly increasing.");
				}
			}
		}
	}

	/**
	* Reads a sputtering yield table.
	*
	* The file is an HDF5 file made by python/rustbca_yields.py, with
	* /energy (eV), /angle (degrees from the surface normal), /yield (atoms
	* per ion, shape (energy, angle)), /projectile/Z, /projectile/mass_amu,
	* /target/Z, /target/mass_amu and /target/Es (eV). Its other datasets
	* and attributes aren't needed. The run stops if a dataset is missing,
	* the yield has the wrong shape, there are fewer than two energies or
	* angles, the energies aren't positive and strictly increasing, the
	* angles aren't strictly increasing between 0 and 90, or a yield is
	* negative or not finite. If the table has /reflection, its reflection
	* is read too (read_reflection).
	*
	* @param path Path to the table.
	*/
	YieldTable::YieldTable(const std::string& path)
		: m_path {path}
	{
		const Hdf5::File file(path);
		const std::string where {"The sputtering yield table " + path};

		const std::vector<double> energy {Hdf5::read_dataset<double>(file,
			"/energy").data};
		m_angle = Hdf5::read_dataset<double>(file, "/angle").data;
		const Hdf5::Dataset<double> yield {Hdf5::read_dataset<double>(file,
			"/yield")};

		check_grid(energy, "energy", path);
		check_grid(m_angle, "angle", path);
		if (energy.front() <= 0.0)
		{
			Errors::fatal_error(where + " has energies <= 0.");
		}
		if (m_angle.front() < 0.0 || m_angle.back() > 90.0)
		{
			Errors::fatal_error(where + " has angles outside 0 to 90 "
				"degrees.");
		}

		const std::vector<hsize_t> shape {energy.size(), m_angle.size()};
		if (yield.shape != shape)
		{
			Errors::fatal_error(where + " has a yield with the wrong shape. "
				"It should be (" + std::to_string(shape[0]) + ", "
				+ std::to_string(shape[1]) + "), the number of energies "
				"and angles.");
		}
		for (const double y : yield.data)
		{
			if (!std::isfinite(y) || y < 0.0)
			{
				Errors::fatal_error(where + " has a negative or non-finite "
					"yield.");
			}
		}
		m_yield = yield.data;

		m_log_energy.reserve(energy.size());
		for (const double e : energy) m_log_energy.push_back(std::log10(e));
		m_energy_min = energy.front();
		m_energy_max = energy.back();

		m_projectile_Z = Hdf5::read_scalar<double>(file, "/projectile/Z");
		m_projectile_mass_amu = Hdf5::read_scalar<double>(file,
			"/projectile/mass_amu");
		m_target_Z = Hdf5::read_scalar<double>(file, "/target/Z");
		m_target_mass_amu = Hdf5::read_scalar<double>(file,
			"/target/mass_amu");
		m_target_Es = Hdf5::read_scalar<double>(file, "/target/Es");

		if (file.exists("/reflection")) read_reflection(file, energy.size());
	}

	/**
	* Reads the reflection of the projectile, made by rustbca_yields.py
	* --reflection: /reflection (R_N, shape (energy, angle)),
	* /num_reflected (int, the same shape) and /reflected (float, shape
	* (energy, angle, nR, 3): E_r / E, cos of the angle from the normal,
	* azimuth in degrees). /reflection_energy and the others are only for
	* reference. The run stops if one of the three is missing or has the
	* wrong shape, if R_N is negative or not finite, if a count is
	* negative or more than nR, if a point has R_N > 0 but no atoms (or
	* atoms but R_N = 0), or if a stored atom isn't a reflected one (E_r /
	* E not in (0, 1.5], cos not in [0, 1], azimuth not in [-180, 180]),
	* since sample_reflected relies on all of these.
	*
	* @param file The table.
	* @param n_energy Number of energies.
	*/
	void YieldTable::read_reflection(const Hdf5::File& file,
		const std::size_t n_energy)
	{
		const std::string where {"The sputtering yield table " + m_path};
		const std::size_t n_angle {m_angle.size()};
		const std::vector<hsize_t> shape {n_energy, n_angle};

		for (const std::string name : {"/num_reflected", "/reflected"})
		{
			if (!file.exists(name))
			{
				Errors::fatal_error(where + " has /reflection but not "
					+ name + ". Make it again with rustbca_yields.py "
					"--reflection.");
			}
		}

		const Hdf5::Dataset<double> reflection {
			Hdf5::read_dataset<double>(file, "/reflection")};
		const Hdf5::Dataset<int> num {Hdf5::read_dataset<int>(file,
			"/num_reflected")};
		const Hdf5::Dataset<float> atoms {Hdf5::read_dataset<float>(file,
			"/reflected")};

		if (reflection.shape != shape || num.shape != shape)
		{
			Errors::fatal_error(where + " has /reflection or "
				"/num_reflected with the wrong shape. Both should be ("
				+ std::to_string(n_energy) + ", " + std::to_string(n_angle)
				+ "), the number of energies and angles.");
		}
		if (atoms.shape.size() != 4 || atoms.shape[0] != n_energy
			|| atoms.shape[1] != n_angle || atoms.shape[2] < 1
			|| atoms.shape[3] != 3)
		{
			Errors::fatal_error(where + " has /reflected with the wrong "
				"shape. It should be (" + std::to_string(n_energy) + ", "
				+ std::to_string(n_angle) + ", nR, 3).");
		}
		const int n_r {static_cast<int>(atoms.shape[2])};

		for (std::size_t p {}; p < reflection.data.size(); ++p)
		{
			const double r {reflection.data[p]};
			const int n {num.data[p]};
			if (!std::isfinite(r) || r < 0.0)
			{
				Errors::fatal_error(where + " has a negative or non-finite "
					"reflection coefficient.");
			}
			if (n < 0 || n > n_r)
			{
				Errors::fatal_error(where + " has a /num_reflected outside "
					"0 to " + std::to_string(n_r) + ".");
			}
			if ((r > 0.0) != (n > 0))
			{
				Errors::fatal_error(where + " has a point with "
					+ (r > 0.0 ? std::string {"R_N > 0 but no reflected "
					"atoms"} : std::string {"reflected atoms but R_N = 0"})
					+ " (energy index " + std::to_string(p / n_angle)
					+ ", angle index " + std::to_string(p % n_angle) + ").");
			}
			for (int k {}; k < n; ++k)
			{
				const float* a {&atoms.data[(p * n_r + k) * 3]};
				if (!(a[0] > 0.0f && a[0] <= 1.5f && a[1] >= 0.0f
					&& a[1] <= 1.0f && a[2] >= -180.0f && a[2] <= 180.0f))
				{
					Errors::fatal_error(where + " has a reflected atom "
						"that isn't one: E_r / E should be in (0, 1.5], "
						"the cosine in [0, 1] and the azimuth in [-180, "
						"180] (energy index " + std::to_string(p / n_angle)
						+ ", angle index " + std::to_string(p % n_angle)
						+ ").");
				}
			}
		}

		m_reflection = reflection.data;
		m_num_reflected = num.data;
		m_reflected = atoms.data;
		m_n_reflected = n_r;
		m_has_reflection = true;
	}

	/**
	* Returns the sputtering yield at an incident energy and angle.
	*
	* The yield is bilinearly interpolated, linear in log10(E) and in
	* angle. Y itself is interpolated, not log(Y), since the yield is 0
	* below threshold. Below the lowest energy in the table the yield is 0,
	* since the table starts below threshold. Above the highest energy, the
	* highest energy is used. The angle is clamped to the table's angles
	* (e.g., 90 uses the largest angle, 89).
	*
	* @param energy Incident energy (eV).
	* @param angle Incident angle from the surface normal (degrees).
	* @return Sputtering yield (atoms per ion).
	*/
	double YieldTable::get_yield(double energy, double angle) const
	{
		return Sputtering::get_yield(view(), energy, angle);
	}

	/**
	* Returns the particle reflection coefficient R_N at an incident
	* energy and angle, interpolated as the yield is (get_yield). 0 if the
	* table has no reflection.
	*
	* @param energy Incident energy (eV).
	* @param angle Incident angle from the surface normal (degrees).
	* @return R_N (reflected atoms per ion).
	*/
	double YieldTable::get_reflection(double energy, double angle) const
	{
		return Sputtering::get_reflection(view(), energy, angle);
	}

	/**
	* Picks a reflected atom for an impact (see Sputtering::sample_reflected
	* for how).
	*
	* @param energy Impact energy (eV).
	* @param angle Impact angle from the normal (degrees).
	* @param u_point Uniform random number in [0, 1) for the grid point.
	* @param u_atom Uniform random number in [0, 1) for the atom.
	* @return The atom, ok false if there's none (no reflection there).
	*/
	ReflectedAtom YieldTable::sample_reflected(double energy, double angle,
		double u_point, double u_atom) const
	{
		return Sputtering::sample_reflected(view(), energy, angle, u_point,
			u_atom);
	}

	/**
	* The table as flat arrays, for the routines shared with the GPU
	* (sputtering_hd.h). The pointers are into this table's own vectors.
	*
	* @return The view.
	*/
	YieldView YieldTable::view() const
	{
		YieldView v {};
		v.n_energy = static_cast<int>(m_log_energy.size());
		v.n_angle = static_cast<int>(m_angle.size());
		v.log_energy = m_log_energy.data();
		v.angle = m_angle.data();
		v.yield = m_yield.data();
		v.energy_min = m_energy_min;
		v.target_Es = m_target_Es;
		if (m_has_reflection)
		{
			v.reflection = m_reflection.data();
			v.n_reflected = m_n_reflected;
			v.num_reflected = m_num_reflected.data();
			v.reflected = m_reflected.data();
		}
		return v;
	}

	/**
	* @name Accessors
	* The file the table was read from, its energy range (eV), the
	* projectile and target it's for: atomic numbers, masses (amu) and the
	* target's surface binding energy (eV), whether it has the reflection
	* of the projectile, and how many reflected atoms it stores per point
	* at most (0 without reflection).
	*/
	///@{
	const std::string& YieldTable::path() const {return m_path;}
	double YieldTable::energy_min() const {return m_energy_min;}
	double YieldTable::energy_max() const {return m_energy_max;}
	double YieldTable::projectile_Z() const {return m_projectile_Z;}
	double YieldTable::projectile_mass_amu() const
		{return m_projectile_mass_amu;}
	double YieldTable::target_Z() const {return m_target_Z;}
	double YieldTable::target_mass_amu() const {return m_target_mass_amu;}
	double YieldTable::target_Es() const {return m_target_Es;}
	bool YieldTable::has_reflection() const {return m_has_reflection;}
	int YieldTable::n_reflected() const {return m_n_reflected;}
	///@}

	namespace
	{
		/// A point or vector in the poloidal (R, Z) plane (m)
		struct RZ
		{
			double R {};
			double Z {};
		};

		RZ operator-(const RZ& a, const RZ& b) {return {a.R - b.R, a.Z - b.Z};}
		RZ operator+(const RZ& a, const RZ& b) {return {a.R + b.R, a.Z + b.Z};}
		RZ operator*(const double s, const RZ& a) {return {s * a.R, s * a.Z};}
		double dot(const RZ& a, const RZ& b) {return a.R * b.R + a.Z * b.Z;}
		double norm(const RZ& a) {return std::hypot(a.R, a.Z);}

		/**
		* Returns a unit vector perpendicular to the line from a to b, which
		* must be different points. Which of the two perpendicular
		* directions comes back is arbitrary; callers point it where they
		* need it with orient_like.
		*/
		RZ unit_normal(const RZ& a, const RZ& b)
		{
			const RZ t {b - a};
			const double len {norm(t)};
			return {t.Z / len, -t.R / len};
		}

		/// Returns n, flipped if needed to point the same way as ref
		RZ orient_like(const RZ& n, const RZ& ref)
		{
			return dot(n, ref) < 0.0 ? -1.0 * n : n;
		}

		/// A straight piece of a wall outline, from a to b
		struct Segment
		{
			RZ a {};
			RZ b {};
		};

		/**
		* Splits the wall outlines into their straight segments, leaving
		* out any of zero length (e.g., a closed outline whose last point
		* repeats its first gives no extra segment).
		*/
		std::vector<Segment> wall_segments(
			const std::vector<Background::WallPolygon>& walls)
		{
			std::vector<Segment> segments {};
			for (const auto& wall : walls)
			{
				for (std::size_t p {1}; p < wall.R.size(); ++p)
				{
					const Segment s {{wall.R[p - 1], wall.Z[p - 1]},
						{wall.R[p], wall.Z[p]}};
					if (norm(s.b - s.a) > 0.0) segments.push_back(s);
				}
			}
			return segments;
		}

		/// Distance from point p to the closest point of segment s
		double distance_to_segment(const RZ& p, const Segment& s)
		{
			const RZ ab {s.b - s.a};
			const double t {std::clamp(dot(p - s.a, ab) / dot(ab, ab), 0.0,
				1.0)};
			return norm(p - (s.a + t * ab));
		}

		/**
		* The plasma cell's neighbor across one of its faces, and the two
		* corners of that face, all as (i, j) index offsets from the cell.
		* Corner (di, dj) of cell (i, j) is grid corner (i + di, j + dj).
		* Only the four faces in the poloidal plane are used: walls are
		* outlines in that plane, so they never lie across a z face.
		*/
		struct FaceStencil
		{
			Zones::Face face {};
			int di {};			///< Neighbor is cell (i + di, j + dj)
			int dj {};
			int c0i {};			///< First corner is (i + c0i, j + c0j)
			int c0j {};
			int c1i {};			///< Second corner is (i + c1i, j + c1j)
			int c1j {};
		};

		constexpr std::array<FaceStencil, 4> stencils {{
			{Zones::xmin, -1, 0, 0, 0, 0, 1},
			{Zones::xmax, 1, 0, 1, 0, 1, 1},
			{Zones::ymin, 0, -1, 0, 0, 1, 0},
			{Zones::ymax, 0, 1, 0, 1, 1, 1}}};
	}

	/**
	* Finds the wall surfaces of a background.
	*
	* A background with a wall mask (SOLEDGE3X) has its mesh run past the
	* wall, so the surface is the staircase of faces between plasma and
	* wall cells (find_staircase). Its wall faces (the ends of the zones)
	* are inside the material and aren't used. A background without one
	* whose grid is fitted to the targets (HERMES) has the targets at the
	* wall faces of its zones (find_wall_faces).
	*
	* A slab background with a wall (slab_wall) is Cartesian, and its wall
	* face is found the same way (find_wall_faces). A Gkeyll background's
	* wall faces are on a curvilinear grid, and their geometry comes from
	* its reader (find_curvilinear_faces).
	*
	* The run stops if none gives any surface, e.g., for a Gkeyll
	* background without "wall" faces, or a slab without a wall.
	*
	* @param bkg The background, with its geometry.
	* @param max_wall_dist How far, in cell widths, the nearest wall
	*        outline segment can be from a staircase face before the
	*        element falls back to the face's own normal and area. Only
	*        used with a wall mask. Defaults to 2.
	*/
	Surface::Surface(const Background::Background& bkg,
		const double max_wall_dist)
	{
		if (!bkg.get_chi().get_data().empty())
			find_staircase(bkg, max_wall_dist);
		else
		{
			find_wall_faces(bkg);
			find_curvilinear_faces(bkg);
		}

		if (m_elements.empty())
		{
			Errors::fatal_error("Sputtering surfaces need a background with "
				"a wall mask (chi), as SOLEDGE3X backgrounds have, with "
				"wall faces on a toroidal grid fitted to the targets, as "
				"HERMES backgrounds have, a Gkeyll background with \"wall\" "
				"faces (*bound_type), or a slab background with a wall "
				"(slab_wall). This background has none of these.");
		}
		build_flat();
	}

	/**
	* Copies the elements into flat arrays, one per field, for
	* ElementsView (the routines shared with the GPU take plain arrays).
	*/
	void Surface::build_flat()
	{
		m_flat = {};
		for (const SurfaceElement& el : m_elements)
		{
			m_flat.zone.push_back(el.zone);
			m_flat.i.push_back(el.i);
			m_flat.j.push_back(el.j);
			m_flat.k.push_back(el.k);
			m_flat.face.push_back(static_cast<int>(el.face));
			m_flat.n_R.push_back(el.n_R);
			m_flat.n_Z.push_back(el.n_Z);
			m_flat.phi_min.push_back(el.phi_min);
			m_flat.phi_max.push_back(el.phi_max);
			m_flat.cartesian.push_back(el.cartesian ? 1 : 0);
			m_flat.curvilinear.push_back(el.curvilinear ? 1 : 0);
			m_flat.n_phi.push_back(el.n_phi);
			m_flat.frame_phi.insert(m_flat.frame_phi.end(),
				el.frame_phi.begin(), el.frame_phi.end());
			m_flat.frame_c.insert(m_flat.frame_c.end(), el.frame_c.begin(),
				el.frame_c.end());
			m_flat.coverage.push_back(el.coverage);
		}
	}

	/**
	* The elements as flat arrays (see build_flat), pointing into this
	* surface's own vectors.
	*
	* @return The view.
	*/
	ElementsView Surface::view() const
	{
		ElementsView v {};
		v.n = m_elements.size();
		v.zone = m_flat.zone.data();
		v.i = m_flat.i.data();
		v.j = m_flat.j.data();
		v.k = m_flat.k.data();
		v.face = m_flat.face.data();
		v.n_R = m_flat.n_R.data();
		v.n_Z = m_flat.n_Z.data();
		v.phi_min = m_flat.phi_min.data();
		v.phi_max = m_flat.phi_max.data();
		v.cartesian = m_flat.cartesian.data();
		v.curvilinear = m_flat.curvilinear.data();
		v.n_phi = m_flat.n_phi.data();
		v.frame_phi = m_flat.frame_phi.data();
		v.frame_c = m_flat.frame_c.data();
		return v;
	}

	/**
	* Finds the wall surfaces of a grid fitted to the targets (HERMES).
	*
	* Hypnotoad grids end at the divertor targets, so the targets are the
	* zone faces with the code Zones::face_wall, and every plasma cell on
	* one has a face that is part of the target. Each becomes a
	* SurfaceElement with that face's own corners, area and normal (pointed
	* into the plasma), exactly as find_staircase works them out before
	* looking for a wall outline: the face is the wall here, so there's
	* nothing to correct and no element falls back. There's no wall cell
	* across the face (wall_zone = -1), so redeposited atoms are put on the
	* element by where they cross the face (Deposition::add_at_wall_face).
	*
	* Only zones whose z is the toroidal angle (Zones::is_toroidal) or that
	* are Cartesian (Zones::is_cartesian, the straight slab) are used,
	* since the area and the normal's direction need to know what z is.
	* Wall faces in z are skipped, as they aren't in the poloidal plane (or
	* the X-Y plane).
	*
	* On a Cartesian zone the face's corners are its cell edges in (X, Y)
	* directly, held in the R and Z fields of the element, and its area is
	* the edge length times the cell's length in z (cartesian = true).
	*
	* @param bkg Background whose zones have wall faces.
	*/
	void Surface::find_wall_faces(const Background::Background& bkg)
	{
		m_wall_faces = true;
		const Zones::Zones& zones {bkg.get_zones()};
		const auto& grid_X {bkg.get_grid_X()};
		const auto& grid_Y {bkg.get_grid_Y()};
		const auto& grid_Z {bkg.get_grid_Z()};
		const auto& X {bkg.get_X()};
		const auto& Y {bkg.get_Y()};
		const auto& Z {bkg.get_Z()};

		for (int zone {}; zone < zones.get_nzones(); ++zone)
		{
			const bool cartesian {zones.is_cartesian(zone)};
			if (!zones.is_toroidal(zone) && !cartesian) continue;
			const int nx {zones.get_nx(zone)};
			const int ny {zones.get_ny(zone)};
			const auto& grid_x {zones.get_grid_x(zone)};
			const auto& grid_y {zones.get_grid_y(zone)};
			const auto& grid_z {zones.get_grid_z(zone)};

			// A cell corner in the poloidal plane, (R, Z), or in the X-Y
			// plane on a Cartesian zone, where x and y are X and Y
			auto corner = [&](int ci, int cj, int k) -> RZ
			{
				if (cartesian) return {grid_x[ci], grid_y[cj]};
				return {std::hypot(grid_X(zone, ci, cj, k),
					grid_Y(zone, ci, cj, k)), grid_Z(zone, ci, cj, k)};
			};
			// A cell's center in the same plane
			auto center_of = [&](int i, int j, int k) -> RZ
			{
				if (cartesian)
				{
					return {0.5 * (grid_x[i] + grid_x[i + 1]),
						0.5 * (grid_y[j] + grid_y[j + 1])};
				}
				return {std::hypot(X(zone, i, j, k), Y(zone, i, j, k)),
					Z(zone, i, j, k)};
			};

			for (const FaceStencil& s : stencils)
			{
				if (zones.get_face(zone, s.face) != Zones::face_wall)
					continue;

				// The cells along the face: one row or column of the zone
				const bool x_face {s.face == Zones::xmin
					|| s.face == Zones::xmax};
				const int i_lo {s.face == Zones::xmax ? nx - 1 : 0};
				const int i_hi {s.face == Zones::xmin ? 1 : nx};
				const int j_lo {s.face == Zones::ymax ? ny - 1 : 0};
				const int j_hi {s.face == Zones::ymin ? 1 : ny};
				for (int i {x_face ? i_lo : 0}; i < (x_face ? i_hi : nx); ++i)
				for (int j {x_face ? 0 : j_lo}; j < (x_face ? ny : j_hi); ++j)
				for (int k {}; k < zones.get_nz(zone); ++k)
				{
					SurfaceElement e {};
					e.zone = zone;
					e.i = i;
					e.j = j;
					e.k = k;
					e.face = s.face;
					e.wall_zone = -1;
					e.wall_i = -1;
					e.wall_j = -1;
					e.phi_min = grid_z[k];
					e.phi_max = grid_z[k + 1];

					const RZ c0 {corner(i + s.c0i, j + s.c0j, k)};
					const RZ c1 {corner(i + s.c1i, j + s.c1j, k)};
					const RZ mid {0.5 * (c0 + c1)};
					e.R0 = c0.R;
					e.Z0 = c0.Z;
					e.R1 = c1.R;
					e.Z1 = c1.Z;
					e.R_mid = mid.R;
					e.Z_mid = mid.Z;
					// Swept around in phi (R dphi), or straight along Z
					e.cartesian = cartesian;
					e.area_face = norm(c1 - c0) * (e.phi_max - e.phi_min)
						* (cartesian ? 1.0 : mid.R);
					e.area = e.area_face;

					const RZ center {center_of(i, j, k)};
					const RZ n_face {orient_like(unit_normal(c0, c1),
						center - mid)};
					e.n_R = n_face.R;
					e.n_Z = n_face.Z;

					m_total_area += e.area;
					m_elements.push_back(e);
				}
			}
		}
	}

	/**
	* Makes the elements of the wall faces of curvilinear zones (Gkeyll),
	* one per cell face, from the geometry the background's reader worked
	* out for each face (Background::get_wall_faces, see
	* Background::WallFace): its corners, middle, unit normal into the
	* plasma in cylindrical components, area, and b . n.
	*
	* The plasma cell of an element is the cell next to the face: the
	* first or last along the face's axis, and cell (i1, i2) of the face
	* along the other two. There's no wall cell across the face
	* (wall_zone = -1), as for HERMES, and the face is the wall itself, so
	* no element falls back.
	*
	* The run stops if a face's cell counts don't match its zone's.
	*
	* @param bkg Background with the wall faces' geometry.
	*/
	void Surface::find_curvilinear_faces(const Background::Background& bkg)
	{
		const Zones::Zones& zones {bkg.get_zones()};
		const bool has_angle {bkg.has_tor_angle()};
		const auto& tor_angle {bkg.get_tor_angle()};
		for (const Background::WallFace& wf : bkg.get_wall_faces())
		{
			m_wall_faces = true;
			const int a {wf.face / 2};
			const int a1 {a == 0 ? 1 : 0};
			const int a2 {a == 2 ? 1 : 2};
			const int layer {(wf.face & 1) == 1
				? zones.get_n(wf.zone, a) - 1 : 0};
			const std::size_t n_cells {static_cast<std::size_t>(wf.n1)
				* wf.n2};
			const std::size_t n_corners {static_cast<std::size_t>(wf.n1 + 1)
				* (wf.n2 + 1)};
			if (wf.n1 != zones.get_n(wf.zone, a1)
				|| wf.n2 != zones.get_n(wf.zone, a2)
				|| wf.area.size() != n_cells
				|| wf.corner_phi.size() != n_corners)
			{
				Errors::fatal_error("The geometry of a wall face doesn't "
					"match its zone's cells.");
			}

			auto corner = [&wf](const int c1, const int c2)
				{return static_cast<std::size_t>(c1) * (wf.n2 + 1) + c2;};
			for (int i1 {}; i1 < wf.n1; ++i1)
			for (int i2 {}; i2 < wf.n2; ++i2)
			{
				const std::size_t n {static_cast<std::size_t>(i1) * wf.n2
					+ i2};
				std::array<int, 3> idx {};
				idx[a] = layer;
				idx[a1] = i1;
				idx[a2] = i2;

				SurfaceElement e {};
				e.zone = wf.zone;
				e.i = idx[0];
				e.j = idx[1];
				e.k = idx[2];
				e.face = static_cast<Zones::Face>(wf.face);
				e.wall_zone = -1;
				e.wall_i = -1;
				e.wall_j = -1;
				e.curvilinear = true;

				const std::size_t c00 {corner(i1, i2)};
				const std::size_t c10 {corner(i1 + 1, i2)};
				e.R0 = wf.corner_R[c00];
				e.Z0 = wf.corner_Z[c00];
				e.R1 = wf.corner_R[c10];
				e.Z1 = wf.corner_Z[c10];
				e.R_mid = wf.R[n];
				e.Z_mid = wf.Z[n];
				e.phi_mid = wf.phi[n];
				e.corner_phi = {wf.corner_phi[c00], wf.corner_phi[c10],
					wf.corner_phi[corner(i1, i2 + 1)],
					wf.corner_phi[corner(i1 + 1, i2 + 1)]};
				e.phi_min = *std::min_element(e.corner_phi.begin(),
					e.corner_phi.end());
				e.phi_max = *std::max_element(e.corner_phi.begin(),
					e.corner_phi.end());

				// Its extent in the poloidal plane (poloidal_trace): the
				// middles of opposite edges, whichever pair is farther
				// apart in (R, Z)
				const std::size_t c01 {corner(i1, i2 + 1)};
				const std::size_t c11 {corner(i1 + 1, i2 + 1)};
				auto mid = [&wf](const std::size_t p, const std::size_t q)
				{
					return std::array<double, 2> {0.5 * (wf.corner_R[p]
						+ wf.corner_R[q]), 0.5 * (wf.corner_Z[p]
						+ wf.corner_Z[q])};
				};
				const std::array<std::array<double, 2>, 4> ends {
					mid(c00, c01), mid(c10, c11),	// along a1
					mid(c00, c10), mid(c01, c11)};	// along a2
				auto dist2 = [](const auto& p, const auto& q)
				{
					return (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1])
						* (q[1] - p[1]);
				};
				const int pair {dist2(ends[0], ends[1]) >= dist2(ends[2],
					ends[3]) ? 0 : 2};
				e.trace = {ends[pair][0], ends[pair][1], ends[pair + 1][0],
					ends[pair + 1][1]};

				// The push's angle at the cell centers about it, in its
				// layer, for its normal at a point (element_angle); a
				// neighbor past the zone's edge takes the cell's own
				// angle and a center one cell width out
				for (int d1 {-1}; d1 <= 1; ++d1)
				for (int d2 {-1}; d2 <= 1; ++d2)
				{
					std::array<int, 3> c {idx};
					c[a1] = std::clamp(i1 + d1, 0, wf.n1 - 1);
					c[a2] = std::clamp(i2 + d2, 0, wf.n2 - 1);
					e.frame_phi[3 * (d1 + 1) + d2 + 1] = has_angle
						? tor_angle(wf.zone, c[0], c[1], c[2]) : wf.phi[n];
				}
				auto centre = [&](const int axis, const int i0, const int d)
				{
					const int ic {i0 + d};
					if (ic >= 0 && ic < zones.get_n(wf.zone, axis))
						return zones.center(wf.zone, axis, ic);
					const auto& g {axis == 0 ? zones.get_grid_x(wf.zone)
						: (axis == 1 ? zones.get_grid_y(wf.zone)
						: zones.get_grid_z(wf.zone))};
					return zones.center(wf.zone, axis, i0) + d * (g[i0 + 1]
						- g[i0]);
				};
				for (int d {-1}; d <= 1; ++d)
				{
					e.frame_c[d + 1] = centre(a1, i1, d);
					e.frame_c[3 + d + 1] = centre(a2, i2, d);
				}

				e.n_R = wf.n_R[n];
				e.n_phi = wf.n_phi[n];
				e.n_Z = wf.n_Z[n];
				e.b_n = wf.b_n[n];
				e.area_face = wf.area[n];
				e.area = wf.area[n];

				m_total_area += e.area;
				m_elements.push_back(e);
			}
		}
	}

	/**
	* Finds the staircase of wall surfaces of a background with a wall
	* mask (SOLEDGE3X).
	*
	* See the top of this file for the idea. For every cell of every zone
	* that is in the plasma (chi < 0.5), each of its four faces in the
	* poloidal plane is checked. If the cell across that face is in the
	* wall (chi >= 0.5), the face becomes a SurfaceElement:
	*
	* 1. Its two corners and middle in (R, Z) come from the background's
	*    cell corners (grid_X, grid_Y, grid_Z), and its range of phi from
	*    the zone's z grid.
	* 2. Its own area is A_face = (edge length) x (mean R of its corners)
	*    x (phi range). That's exact for a face swept around in phi with a
	*    straight edge in (R, Z).
	* 3. Its own unit normal n_face is perpendicular to the edge, pointed
	*    into the plasma, i.e., toward the plasma cell's center.
	* 4. The wall outline segment nearest to the middle of the face is
	*    found. If it's within max_wall_dist cell widths, its normal,
	*    pointed the same way as n_face, is the element's normal, and the
	*    element's area is A_face |n_face . n_wall|. A cell width is taken
	*    as twice the distance from the face to the cell's center.
	*    Otherwise (or if there's no outline) the element falls back to
	*    n_face and A_face.
	*
	* The cell across a face can be in another zone. Its chi then comes
	* from the ghost cells, which hold copies of the neighboring zone's
	* cells. Faces on a zone boundary with nothing across it (absorbing,
	* core or wall faces) are skipped: there's no cell there to be wall.
	* Each face between a plasma and a wall cell is found exactly once,
	* from its plasma side.
	*
	* @param bkg Background with a wall mask (chi), i.e., from SOLEDGE3X.
	*        Its wall outlines (Background::get_walls) give the normals.
	* @param max_wall_dist How far, in cell widths, the nearest wall
	*        segment can be from a face before the element falls back to
	*        the face's own normal and area.
	*/
	void Surface::find_staircase(const Background::Background& bkg,
		const double max_wall_dist)
	{
		const auto& chi {bkg.get_chi()};

		const Zones::Zones& zones {bkg.get_zones()};
		const auto& grid_X {bkg.get_grid_X()};
		const auto& grid_Y {bkg.get_grid_Y()};
		const auto& grid_Z {bkg.get_grid_Z()};
		const auto& X {bkg.get_X()};
		const auto& Y {bkg.get_Y()};
		const auto& Z {bkg.get_Z()};
		const std::vector<Segment> segments {wall_segments(bkg.get_walls())};

		for (int zone {}; zone < zones.get_nzones(); ++zone)
		{
			const int nx {zones.get_nx(zone)};
			const int ny {zones.get_ny(zone)};
			const auto& grid_z {zones.get_grid_z(zone)};

			// (R, Z) of grid corner (ci, cj) in toroidal cell k. R is the
			// distance from the axis of the corner's Cartesian position.
			auto corner = [&](int ci, int cj, int k) -> RZ
			{
				return {std::hypot(grid_X(zone, ci, cj, k),
					grid_Y(zone, ci, cj, k)), grid_Z(zone, ci, cj, k)};
			};

			for (int i {}; i < nx; ++i)
			for (int j {}; j < ny; ++j)
			for (int k {}; k < zones.get_nz(zone); ++k)
			{
				// Only plasma cells have faces on the wall (looking from the
				// wall side would find every face a second time)
				if (chi(zone, i, j, k) >= 0.5) continue;

				for (const FaceStencil& s : stencils)
				{
					// Is the cell across this face in the wall? If the
					// neighbor is past the edge of the zone, it's in
					// another zone only if this face connects to one. Its
					// chi is then in this zone's ghost cells.
					const int ni {i + s.di};
					const int nj {j + s.dj};
					const bool past_edge {ni < 0 || ni >= nx || nj < 0
						|| nj >= ny};
					if (past_edge && zones.get_face(zone, s.face) < 0)
						continue;
					if (chi(zone, ni, nj, k) < 0.5) continue;

					SurfaceElement e {};
					e.zone = zone;
					e.i = i;
					e.j = j;
					e.k = k;
					e.face = s.face;

					// The wall cell, in its own zone if it's across a
					// zone face (resolve_cell finds the cell a ghost index
					// is a copy of)
					e.wall_zone = zone;
					e.wall_i = ni;
					e.wall_j = nj;
					if (past_edge)
					{
						const Zones::Cell wall {zones.resolve_cell(
							Zones::Cell {zone, ni, nj, k}).front()};
						e.wall_zone = wall.zone;
						e.wall_i = wall.i;
						e.wall_j = wall.j;
					}
					e.phi_min = grid_z[k];
					e.phi_max = grid_z[k + 1];

					// 1. The face's corners and middle in (R, Z)
					const RZ c0 {corner(i + s.c0i, j + s.c0j, k)};
					const RZ c1 {corner(i + s.c1i, j + s.c1j, k)};
					const RZ mid {0.5 * (c0 + c1)};
					e.R0 = c0.R;
					e.Z0 = c0.Z;
					e.R1 = c1.R;
					e.Z1 = c1.Z;
					e.R_mid = mid.R;
					e.Z_mid = mid.Z;

					// 2. The face's own area
					e.area_face = norm(c1 - c0) * mid.R
						* (e.phi_max - e.phi_min);

					// 3. The face's own normal, pointed toward the plasma
					// cell's center
					const RZ center {std::hypot(X(zone, i, j, k),
						Y(zone, i, j, k)), Z(zone, i, j, k)};
					const RZ to_plasma {center - mid};
					const RZ n_face {orient_like(unit_normal(c0, c1),
						to_plasma)};

					// 4. The nearest wall segment
					const Segment* nearest {nullptr};
					e.wall_dist = std::numeric_limits<double>::infinity();
					for (const Segment& seg : segments)
					{
						const double d {distance_to_segment(mid, seg)};
						if (d < e.wall_dist)
						{
							e.wall_dist = d;
							nearest = &seg;
						}
					}

					// Use it if it's close enough, otherwise fall back to
					// the face itself
					const double cell_width {2.0 * norm(to_plasma)};
					// n_wall is pointed the same way as n_face, i.e., into
					// the plasma. Where a face is perpendicular to the wall
					// (e.g., a short step that straddles the outline), "the
					// same way" is ambiguous and n_wall can come out
					// pointing along the wall or even into it. That hardly
					// matters, since the area, A_face |n_face . n_wall|, is
					// then small, so the element sputters little.
					if (nearest != nullptr
						&& e.wall_dist <= max_wall_dist * cell_width)
					{
						const RZ n_wall {orient_like(unit_normal(nearest->a,
							nearest->b), n_face)};
						e.n_R = n_wall.R;
						e.n_Z = n_wall.Z;
						e.area = e.area_face * std::abs(dot(n_face, n_wall));
					}
					else
					{
						e.n_R = n_face.R;
						e.n_Z = n_face.Z;
						e.area = e.area_face;
						e.fallback = true;
						++m_num_fallback;
					}

					m_total_area += e.area;
					m_elements.push_back(e);
				}
			}
		}
	}

	/**
	* @name Accessors
	* The surface elements, how many there are, how many fell back to their
	* face's own normal and area, the sum of their areas (m^2), and whether
	* they are the zones' wall faces (targets) rather than a staircase.
	*/
	///@{
	const std::vector<SurfaceElement>& Surface::elements() const
		{return m_elements;}
	std::size_t Surface::size() const {return m_elements.size();}
	int Surface::num_fallback() const {return m_num_fallback;}
	double Surface::total_area() const {return m_total_area;}
	bool Surface::from_wall_faces() const {return m_wall_faces;}
	///@}

	/**
	* @name Coverage
	* The wall area made of the impurity, the sum of the elements' areas
	* times their coverage (m^2); the wall regions it came from, or
	* nullptr if there are none (every element is covered); and the
	* elements' coverages, in the elements' order.
	*/
	///@{
	double Surface::covered_area() const
	{
		double a {};
		for (const SurfaceElement& e : m_elements) a += e.area * e.coverage;
		return a;
	}
	const WallRegions::Regions* Surface::regions() const
		{return m_regions ? &*m_regions : nullptr;}
	const std::vector<double>& Surface::coverage() const
		{return m_flat.coverage;}
	///@}

	/**
	* Sets each element's coverage, the share of it made of the impurity,
	* from the wall regions (sput_wall_regions): the share of its extent
	* in the poloidal plane (SurfaceElement::poloidal_trace) times its
	* toroidal extent inside them (WallRegions::Regions::coverage). The
	* toroidal extent is phi_min to phi_max, Z on a Cartesian zone, where
	* the regions' ranges don't repeat.
	*
	* Stops the run if no element is covered at all, since then nothing
	* could be sputtered: that's nearly always regions in the wrong
	* place or units.
	*
	* @param regions The wall regions.
	*/
	void Surface::set_regions(const WallRegions::Regions& regions)
	{
		m_regions = regions;
		m_region_area.assign(regions.regions().size(), 0.0);
		for (SurfaceElement& e : m_elements)
		{
			const auto [R0, Z0, R1, Z1] {e.poloidal_trace()};
			e.coverage = regions.coverage(R0, Z0, R1, Z1, e.phi_min,
				e.phi_max, !e.cartesian);
			const std::vector<double> share {regions.shares(R0, Z0, R1, Z1,
				e.phi_min, e.phi_max, !e.cartesian)};
			for (std::size_t r {}; r < share.size(); ++r)
				m_region_area[r] += share[r] * e.area;
		}
		build_flat();

		if (!(covered_area() > 0.0))
		{
			Errors::fatal_error("None of the wall is covered by the wall "
				"regions in " + regions.path() + " (sput_wall_regions), so "
				"nothing could be sputtered. Check that the regions are "
				"where the wall is, in m (and X, Y on the slab), and that "
				"their coverages aren't all 0.");
		}
	}

	/**
	* Prints the wall regions' part of the Wall section: the area made of
	* the impurity, and at verbose the wall area in each region. Warns
	* about regions with none of the wall in them, which are usually in
	* the wrong place.
	*/
	void Surface::print_regions() const
	{
		const auto& regions {m_regions->regions()};
		const double covered {covered_area()};
		Output::field("Coverage", Output::num(covered, "m^2") + " of "
			+ Output::num(m_total_area, "m^2") + " ("
			+ Output::percent(covered / m_total_area) + ") made of the "
			"impurity, from " + Output::count(static_cast<std::int64_t>(
			regions.size())) + (regions.size() == 1 ? " region" :
			" regions") + " in " + Output::file_name(m_regions->path()));
		Output::field("", "From " + m_regions->path(),
			Output::Level::verbose);
		std::vector<std::string> empty {};
		for (std::size_t r {}; r < regions.size(); ++r)
		{
			Output::field("", Output::together(regions[r].name) + ": "
				+ Output::num(m_region_area[r], "m^2") + " of wall, coverage "
				+ Output::exact(regions[r].coverage), Output::Level::verbose);
			if (!(m_region_area[r] > 0.0)) empty.push_back(regions[r].name);
		}
		if (!empty.empty())
		{
			std::string names {};
			for (std::size_t k {}; k < empty.size(); ++k)
			{
				names += (k == 0 ? "" : k + 1 == empty.size() ? " and "
					: ", ") + ("\"" + empty[k] + "\"");
			}
			Output::warn((empty.size() == 1 ? "Wall region " : "Wall regions ")
				+ names + (empty.size() == 1 ? " has" : " have") + " none of "
				"the wall in it. Check its vertices against the wall (in m; "
				"X, Y on the slab) and its phi range.");
		}
	}

	/**
	* Prints how many surface elements there are and their area, as a
	* field of the run's Wall section, and how many fell back to their
	* face's own normal and area because no wall outline segment was
	* close. At verbose, the same per zone (numbered from 1), and the area
	* of the cell faces the elements stand in for.
	*/
	void Surface::print_summary() const
	{
		struct Totals
		{
			int n {};
			int fallback {};
			double area {};
			double area_face {};
		};
		std::map<int, Totals> per_zone {};
		Totals all {};
		for (const SurfaceElement& e : m_elements)
		{
			for (Totals* t : {&per_zone[e.zone], &all})
			{
				++t->n;
				t->fallback += e.fallback;
				t->area += e.area;
				t->area_face += e.area_face;
			}
		}

		// Target faces are the wall itself, so there's no outline to fall
		// back from
		std::string text {Output::count(all.n) + " elements, "
			+ Output::num(all.area, "m^2")};
		if (m_wall_faces) text += " (target faces)";
		else
		{
			text += " along the wall outline";
			if (all.fallback > 0)
			{
				text += "; " + Output::count(all.fallback) + " have no "
					"outline nearby and use their cell face";
			}
		}
		Output::field("Surface", text);
		if (!m_wall_faces)
		{
			Output::field("Cell faces", Output::num(all.area_face, "m^2")
				+ " under the elements", Output::Level::verbose);
		}
		if (m_regions) print_regions();

		if (per_zone.size() < 2) return;

		// The header and the rows share their column widths
		constexpr const char* row_format {"    %-12s %10s   %-10s   %s"};
		const auto row = [&](const std::string& name, const std::string& n,
			const std::string& area, const std::string& fallback)
		{
			char buf[128];
			std::snprintf(buf, sizeof(buf), row_format, name.c_str(),
				n.c_str(), area.c_str(), m_wall_faces ? ""
				: fallback.c_str());
			std::string line {buf};
			while (!line.empty() && line.back() == ' ') line.pop_back();
			return line + "\n";
		};
		std::string table {"  Surface by zone" + row("", "elements",
			"area (m^2)", "no outline").substr(16)};
		for (const auto& [zone, t] : per_zone)
		{
			table += row("zone " + std::to_string(zone + 1),
				Output::count(t.n), Output::num(t.area),
				Output::count(t.fallback));
		}
		Output::raw(Output::Level::verbose, table);
	}

	/**
	* Whether a background has wall surfaces a Surface can be made from:
	* a wall mask (chi), the geometry of the wall faces of a curvilinear
	* zone (Gkeyll), or a wall face on the x or y side of a toroidal or
	* Cartesian zone. The Surface constructor stops the run when there are
	* none, so this lets options that are on by default (sheath_model)
	* skip backgrounds without walls instead.
	*
	* @param bkg The background.
	* @return True if Surface(bkg) would find elements to make.
	*/
	bool has_surfaces(const Background::Background& bkg)
	{
		if (!bkg.get_chi().get_data().empty()) return true;
		if (!bkg.get_wall_faces().empty()) return true;
		const Zones::Zones& zones {bkg.get_zones()};
		for (int zone {}; zone < zones.get_nzones(); ++zone)
		{
			if (!zones.is_toroidal(zone) && !zones.is_cartesian(zone))
				continue;
			for (const auto f : {Zones::xmin, Zones::xmax, Zones::ymin,
				Zones::ymax})
			{
				if (zones.get_face(zone, f) == Zones::face_wall) return true;
			}
		}
		return false;
	}

	/**
	* Returns the energy an ion gains falling through the sheath and
	* presheath in front of a floating wall (eV).
	*
	* The sheath potential drop for a floating wall with no secondary
	* electron emission is
	* e dphi_sh = -0.5 Te ln[2 pi (m_e / m_i) (1 + Ti / Te)], which is about
	* 2.84 Te for deuterium at Ti = Te. The presheath adds 0.5 Te. An ion of
	* charge Z gains Z times the total drop. For deuterium at Ti = Te,
	* that's about 3.34 Te, a little more than the 3 Te rule of thumb.
	*
	* @param te Electron temperature (eV), > 0.
	* @param ti Ion temperature (eV), >= 0.
	* @param elec_mass_amu Mass of the electrons (amu).
	* @param ion_mass_amu Mass of the ions (amu).
	* @param charge Charge of the ions (Z).
	* @return Energy gained (eV).
	*/
	double sheath_energy(const double te, const double ti,
		const double elec_mass_amu, const double ion_mass_amu,
		const int charge)
	{
		const double me_mi {elec_mass_amu / ion_mass_amu};
		const double sheath {-0.5 * te * std::log(2.0 * Constants::pi
			* me_mi * (1.0 + ti / te))};
		const double presheath {0.5 * te};
		return charge * (sheath + presheath);
	}

	/**
	* The charge states an impurity projectile (sput_proj_*) hits the wall
	* in, as fractions of its ions.
	*
	* With a fixed charge (sput_proj_charges) all of them are in that
	* state. With "coronal" (charge 0) it's the coronal-equilibrium
	* distribution over the ions at the wall's ne and Te
	* (OpenADAS::coronal_fractions). The source works from this
	* distribution either way, so it doesn't need to know the mode.
	*
	* The run stops if a coronal projectile has no rates, or rates for a
	* different element.
	*
	* @param p The projectile.
	* @param scd Its ionization rates, or nullptr with a fixed charge.
	* @param acd Its recombination rates, or nullptr with a fixed charge.
	* @param ne Electron density at the wall (m^-3).
	* @param te Electron temperature at the wall (eV).
	* @return f_Z for Z = 0 to p.atom_num, summing to 1, with f_0 = 0.
	*/
	std::vector<double> charge_fractions(const Options::SputProjectile& p,
		const OpenADAS::OpenADAS* scd, const OpenADAS::OpenADAS* acd,
		const double ne, const double te)
	{
		if (p.charge > 0)
		{
			std::vector<double> f(p.atom_num + 1, 0.0);
			f[p.charge] = 1.0;
			return f;
		}
		if (scd == nullptr || acd == nullptr)
		{
			Errors::fatal_error("Projectile Z = " + std::to_string(
				p.atom_num) + " has coronal charge states, but no OpenADAS "
				"rates were loaded for it.");
		}
		if (scd->atomic_number() != p.atom_num)
		{
			Errors::fatal_error("Projectile Z = " + std::to_string(
				p.atom_num) + " was given OpenADAS rates for Z = "
				+ std::to_string(scd->atomic_number()) + ".");
		}
		return OpenADAS::coronal_fractions(*scd, *acd, ne, te);
	}

	namespace
	{
		/**
		* Nodes and weights for averaging over the thermal energy
		* distribution of the ions hitting a wall, Gamma(2, Ti).
		*
		* In x = eps / Ti the distribution is x e^-x. The midpoint rule is
		* used on [0, 30] with 300 points, with the weights x e^-x dx
		* normalized to add up to 1. The part beyond x = 30 is about
		* 1e-11. A Gauss-Laguerre rule would need far fewer points for a
		* smooth integrand, but the yield has a kink at threshold (it's 0
		* below), where it converges badly. The midpoint rule doesn't care.
		*
		* @return The nodes x and weights, made the first time it's called.
		*/
		struct QuadratureNodes
		{
			std::vector<double> x {};	///< Energy over Ti
			std::vector<double> w {};	///< Weight
		};

		const QuadratureNodes& thermal_quadrature()
		{
			static const QuadratureNodes nodes {[]
			{
				constexpr int n {300};
				constexpr double x_max {30.0};
				const double dx {x_max / n};
				QuadratureNodes q {};
				double total {};
				for (int i {}; i < n; ++i)
				{
					const double x {(i + 0.5) * dx};
					q.x.push_back(x);
					q.w.push_back(x * std::exp(-x) * dx);
					total += q.w.back();
				}
				for (double& w : q.w) w /= total;
				return q;
			}()};
			return nodes;
		}

		/// The thermal quadrature as a Quadrature view
		Quadrature quadrature_view()
		{
			const QuadratureNodes& q {thermal_quadrature()};
			return {static_cast<int>(q.x.size()), q.x.data(), q.w.data()};
		}
	}

	/**
	* Averages the sputtering yield over the energies ions hit the wall
	* with.
	*
	* The energy is e_sheath plus a thermal energy from Gamma(2, ti), and
	* the average is done with thermal_quadrature.
	*
	* @param table Sputtering yield table.
	* @param e_sheath Energy gained in the sheath and presheath (eV).
	* @param ti Ion temperature (eV), > 0.
	* @param angle Angle of incidence from the surface normal (degrees).
	* @return The averaged yield, and the fraction of the ions whose energy
	*         was above the end of the table (where the yield at the
	*         table's highest energy was used).
	*/
	EffectiveYield effective_yield(const YieldTable& table,
		const double e_sheath, const double ti, const double angle)
	{
		EffectiveYield out {};
		const QuadratureNodes& q {thermal_quadrature()};
		for (std::size_t n {}; n < q.x.size(); ++n)
		{
			const double x {q.x[n]};
			const double w {q.w[n]};
			const double energy {e_sheath + x * ti};
			out.yield += w * table.get_yield(energy, angle);
			if (energy > table.energy_max()) out.frac_above += w;
		}
		return out;
	}

	/**
	* Makes a projectile for a Source from its species and yield table,
	* checking the table is for it.
	*
	* The run stops if the table's target isn't the impurity being
	* followed (imp_atom_num), since that's what the source starts, or
	* its projectile isn't the species' atomic number (1 for the
	* background ions).
	*
	* @param spec The species: atomic number, density over ne, table path
	*        and charge.
	* @param table Its sputtering yield table on the wall.
	* @param opts Simulation options: imp_atom_num.
	* @return The projectile, with Lambda = 4 m1 m2 / (m1 + m2)^2 from the
	*         table's projectile and target masses.
	*/
	Projectile make_projectile(const Options::SputProjectile& spec,
		const YieldTable& table, const Options::Options& opts)
	{
		if (static_cast<int>(std::lround(table.target_Z()))
			!= opts.imp_atom_num())
		{
			Errors::fatal_error("The sputtering yield table " + table.path()
				+ " is for a target with Z = "
				+ std::to_string(table.target_Z()) + ", but the impurity "
				"(imp_atom_num) is " + std::to_string(opts.imp_atom_num())
				+ ".");
		}
		if (std::lround(table.projectile_Z()) != spec.atom_num)
		{
			Errors::fatal_error("The sputtering yield table " + table.path()
				+ " is for a projectile with Z = "
				+ std::to_string(table.projectile_Z()) + ", but "
				+ (spec.atom_num == 1 ? std::string {"the background ions "
				"are singly charged (D+)."} : "it was given for Z = "
				+ std::to_string(spec.atom_num) + " in sput_proj_tables."));
		}
		Projectile out {};
		out.spec = spec;
		out.table = table;
		const double m1 {table.projectile_mass_amu()};
		const double m2 {table.target_mass_amu()};
		out.lambda = 4.0 * m1 * m2 / ((m1 + m2) * (m1 + m2));
		return out;
	}

	/**
	* The impurity ions sputtering the wall besides the background ions,
	* from the sput_proj_* options: each species' yield table, checked by
	* make_projectile, and for coronal charge states its OpenADAS
	* ionization and recombination rates (openadas_root and its year).
	*
	* @param opts Simulation options: the sput_proj_* options,
	*        openadas_root and imp_atom_num.
	* @return The projectiles, in the order given; empty without any.
	*/
	std::vector<Projectile> load_projectiles(const Options::Options& opts)
	{
		std::vector<Projectile> out {};
		for (const Options::SputProjectile& spec : opts.sput_projectiles())
		{
			Projectile p {make_projectile(spec, YieldTable {spec.table},
				opts)};
			if (spec.charge == 0)
			{
				p.scd = std::make_shared<const OpenADAS::OpenADAS>(
					opts.openadas_root(), spec.openadas_year, spec.atom_num,
					"scd");
				p.acd = std::make_shared<const OpenADAS::OpenADAS>(
					opts.openadas_root(), spec.openadas_year, spec.atom_num,
					"acd");
			}
			out.push_back(std::move(p));
		}
		return out;
	}

	/**
	* Calculates the sputtered source on every surface element in every
	* background time frame.
	*
	* See the top of this file for the physics. For element e in frame t,
	* with n_i = ne (a D+ background), b_hat = B / |B| and n_wall the
	* element's normal in Cartesian coordinates at the middle of its phi
	* range, all from the element's plasma cell:
	*
	* 1. u_par = u . b_hat, where u is the background flow. The drifts in u
	*    are perpendicular to B, so this is exactly the parallel flow.
	* 2. The parallel velocity into the wall is -u_par (b_hat . n_wall). With
	*    sput_bohm_floor = "on", it's c_s |b_hat . n_wall| if that's more,
	*    where c_s = sqrt(e (Te + Ti) / m_i).
	* 3. v_E = E x B / B^2, and its velocity into the wall is -v_E . n_wall.
	* 4. flux_par and flux_exb are n_i times those, and are positive into
	*    the wall. The flux is n_i max(0, sum of the two), or
	*    max(0, flux_par) with sput_flux_opt = "parallel".
	* 5. Each projectile's yield (projectile_yield) is effective_yield
	*    with its table at the angle sput_angle_val, averaged over its
	*    charge states q (charge_fractions), each with E_sheath from
	*    sheath_energy with charge q (and the background's electron and
	*    ion masses). The background ions are the first projectile, all
	*    singly charged. With the sheath model, the background ions and
	*    the impurity charge states with more than min_sheath_frac of their
	*    ions get their yields from test ions pushed through the sheath
	*    instead (Sheath::ImpactTable, with Sheath::TestIon for an
	*    impurity), at the energies and angles they hit with. The yield saved (yield()) is the sum of the
	*    projectiles' yields times their densities over ne, i.e. atoms per
	*    background ion. Te and Ti are held at or above min_te and min_ti.
	*    The mean impact energy saved is the background ions',
	*    E_sheath + 2 Ti.
	* 6. The rate is flux x yield x area x coverage, the coverage being
	*    the share of the element made of the impurity (1 unless
	*    sput_wall_regions says otherwise). The yields stay those of a
	*    wall made of it; only what's sputtered is scaled.
	*
	* The run stops if a table's sputtered atoms aren't the impurity
	* being followed (imp_atom_num) or its projectile isn't the species it
	* was given for (make_projectile), or sput_angle_val isn't between 0
	* and 90. A projectile whose mass is more than 5% off the background ion
	* mass, and element-frames where more than 1% of the ions hit with more
	* energy than the table covers, are reported by print_summary.
	*
	* @param surface The surface elements.
	* @param bkg The background plasma, with the time frames, plasma and
	*        fields.
	* @param table The sputtering yield table.
	* @param opts Simulation options: imp_atom_num, sput_flux_opt,
	*        sput_bohm_floor, sput_angle_val, min_te and min_ti.
	* @param impact_model Sheath model the ions' impacts are sampled with
	*        (sput_impact_opt = "sheath"), or off for the formula.
	* @param impurities Impurity ions sputtering the wall besides the
	*        background ions (load_projectiles). Each one's flux is its
	*        density over ne times the background ions' flux: it's taken
	*        to flow into the wall with them.
	*/
	Source::Source(const Surface& surface,
		const Background::Background& bkg, const YieldTable& table,
		const Options::Options& opts, const Sheath::Model impact_model,
		const std::vector<Projectile>& impurities)
		: m_surface {surface},
		m_nframes {static_cast<int>(bkg.get_times().size())},
		m_phi_sign {bkg.get_phi_sign()}
	{
		// The background ions are the first projectile: singly charged,
		// at ne. The table has to be for the impurity being followed,
		// sputtered by them (make_projectile checks).
		Options::SputProjectile bkg_ions {};
		bkg_ions.atom_num = 1;
		bkg_ions.conc = 1.0;
		bkg_ions.table = table.path();
		bkg_ions.charge = 1;
		bkg_ions.openadas_year = -1;
		m_projectiles.push_back(make_projectile(bkg_ions, table, opts));

		// Then the impurity ions (sput_proj_*, from load_projectiles)
		for (const Projectile& p : impurities)
		{
			if (p.spec.atom_num < 2)
			{
				Errors::fatal_error("An impurity projectile has atomic "
					"number " + std::to_string(p.spec.atom_num) + "; the "
					"background ions are already the first projectile.");
			}
			m_projectiles.push_back(p);
		}
		const double angle {opts.sput_angle_val()};
		if (!(angle >= 0.0 && angle <= 90.0))
		{
			Errors::fatal_error("sput_angle_val = " + std::to_string(angle)
				+ ", but it must be between 0 and 90 degrees.");
		}
		const double mi_amu {bkg.get_ion_mass_amu()};
		const double me_amu {bkg.get_elec_mass_amu()};
		if (!(mi_amu > 0.0 && me_amu > 0.0))
		{
			Errors::fatal_error("The sputtered source needs the background's "
				"electron and ion masses, but they aren't set.");
		}
		if (std::abs(table.projectile_mass_amu() / mi_amu - 1.0) > 0.05)
		{
			std::ostringstream msg {};
			msg << "The sputtering yield table's projectile mass ("
				<< table.projectile_mass_amu() << " amu) is more than 5% off "
				"the background ion mass (" << mi_amu << " amu).";
			m_warnings.push_back(msg.str());
		}

		const bool use_exb {opts.sput_flux_opt_int() == 0};
		const bool bohm_floor {opts.sput_bohm_floor_int() == 1};
		const double mi_kg {mi_amu * Constants::amu_to_kg};

		const auto& ne {bkg.get_ne()};
		const auto& te {bkg.get_te()};
		const auto& ti {bkg.get_ti()};
		const auto& uX {bkg.get_uX()};
		const auto& uY {bkg.get_uY()};
		const auto& uZ {bkg.get_uZ()};
		const auto& bX {bkg.get_bX()};
		const auto& bY {bkg.get_bY()};
		const auto& bZ {bkg.get_bZ()};
		const auto& eX {bkg.get_eX()};
		const auto& eY {bkg.get_eY()};
		const auto& eZ {bkg.get_eZ()};

		const std::size_t n_elem {m_surface.size()};
		const std::size_t n_all {n_elem * m_nframes};
		for (auto* v : {&m_flux, &m_flux_par, &m_flux_exb, &m_energy,
			&m_yield, &m_rate, &m_e_sheath, &m_ti, &m_phi_wall, &m_te,
			&m_impact_angle})
		{
			v->assign(n_all, 0.0);
		}
		m_point.assign(n_all, -1);
		m_proj_yield.assign(m_projectiles.size(),
			std::vector<double>(n_all, 0.0));
		m_proj_charge.assign(m_projectiles.size(),
			std::vector<double>(n_all, 0.0));
		m_chan_offset.assign(1, 0);

		// Element-frames with more than 1% of some projectile's ions past
		// its table, counted once however many projectiles are
		std::vector<char> above_table(n_all, 0);

		// For the charge fractions over the whole wall: per projectile,
		// frame and charge, the fractions weighted by the ions onto the
		// wall (flux x area, the same for every projectile up to its
		// density), and per frame the ions. The frames' windows are only
		// known after the loop below.
		std::vector<std::vector<double>> frac_frame(m_projectiles.size());
		for (std::size_t p {}; p < m_projectiles.size(); ++p)
		{
			frac_frame[p].assign(static_cast<std::size_t>(m_nframes)
				* (m_projectiles[p].spec.atom_num + 1), 0.0);
		}
		std::vector<double> ions_frame(m_nframes, 0.0);

		auto add_channel = [&](const int p, const int q, const int point,
			const double frac, const double weight)
		{
			m_chan_proj.push_back(p);
			m_chan_charge.push_back(q);
			m_chan_point.push_back(point);
			m_chan_frac.push_back(frac);
			m_chan_weight.push_back(weight);
		};

		// The yield per background ion: each projectile's yield weighted
		// by its density over ne (1 for the background ions)
		auto weighted_yield = [&](const std::size_t idx)
		{
			double y {};
			for (std::size_t p {}; p < m_projectiles.size(); ++p)
				y += m_projectiles[p].spec.conc * m_proj_yield[p][idx];
			return y;
		};

		// D+ impacts from the sheath model: each element and frame gets a
		// point of the table, sampled once they're all known
		if (impact_model != Sheath::Model::off)
		{
			m_impacts = std::make_shared<Sheath::ImpactTable>(impact_model,
				me_amu, mi_amu, opts.sheath_fd(), opts.sheath_drop());
		}

		// Kept for starting particles
		m_angle = angle;
		m_imp_mass_kg = opts.imp_mass_amu() * Constants::amu_to_kg;
		m_total_rate.assign(m_nframes, 0.0);

		using Vec3 = std::array<double, 3>;
		auto dot3 = [](const Vec3& a, const Vec3& b)
			{return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];};

		for (int t {}; t < m_nframes; ++t)
		for (std::size_t e {}; e < n_elem; ++e)
		{
			const SurfaceElement& el {m_surface.elements()[e]};
			const int z {el.zone};
			const int i {el.i};
			const int j {el.j};
			const int k {el.k};
			const std::size_t idx {t * n_elem + e};

			// The element's normal in Cartesian coordinates, at the angle
			// of its plasma cell's vectors (normal_at_cell). Positions are
			// (R cos phi, phi_sign R sin phi, Z), with the background's
			// phi_sign, so R_hat is (cos phi, phi_sign sin phi, 0).
			const Vec3 n_wall {el.normal_at_cell(m_phi_sign)};

			// Plasma in the element's plasma cell
			const double n_i {std::max(static_cast<double>(
				ne(z, t, i, j, k)), 0.0)};
			const double te_c {std::max(static_cast<double>(
				te(z, t, i, j, k)), opts.min_te())};
			const double ti_c {std::max(static_cast<double>(
				ti(z, t, i, j, k)), opts.min_ti())};
			const Vec3 B {bX(z, t, i, j, k), bY(z, t, i, j, k),
				bZ(z, t, i, j, k)};
			const double B2 {dot3(B, B)};

			// 1-4. Flux onto the wall. Without a field there's no
			// direction for the parallel flow or the drift.
			double flux_par {};
			double flux_exb {};
			double cos_theta {};	// |b . n|, for the sheath
			if (B2 > 0.0)
			{
				const double Bmag {std::sqrt(B2)};
				const Vec3 b_hat {B[0] / Bmag, B[1] / Bmag, B[2] / Bmag};
				// b . n: on a curvilinear (Gkeyll) element its own, on the
				// face (from the flux along the field line); the plasma
				// cell's center can be far up the field line from the face
				// where the angle is different. Elsewhere the cell's b.
				const double b_n {el.curvilinear ? el.b_n
					: dot3(b_hat, n_wall)};
				cos_theta = std::abs(b_n);
				const Vec3 u {uX(z, t, i, j, k), uY(z, t, i, j, k),
					uZ(z, t, i, j, k)};

				double v_par_in {-dot3(u, b_hat) * b_n};
				if (bohm_floor)
				{
					const double c_s {std::sqrt(Constants::ev_to_j
						* (te_c + ti_c) / mi_kg)};
					v_par_in = std::max(v_par_in, c_s * std::abs(b_n));
				}

				const Vec3 E {eX(z, t, i, j, k), eY(z, t, i, j, k),
					eZ(z, t, i, j, k)};
				const Vec3 v_E {(E[1] * B[2] - E[2] * B[1]) / B2,
					(E[2] * B[0] - E[0] * B[2]) / B2,
					(E[0] * B[1] - E[1] * B[0]) / B2};

				flux_par = n_i * v_par_in;
				flux_exb = -n_i * dot3(v_E, n_wall);
			}
			const double flux {std::max(0.0,
				use_exb ? flux_par + flux_exb : flux_par)};

			// 5. Effective yield of each projectile at the fixed angle,
			// averaged over its charge states, each with its own sheath
			// energy. With the sheath model the background ions instead
			// get a point of the impact table, whose yield is found once
			// the table is sampled, below.
			const double e_sheath {sheath_energy(te_c, ti_c, me_amu, mi_amu,
				1)};
			Sheath::Params sheath {};
			const bool use_sheath {m_impacts && B2 > 0.0};
			if (use_sheath)
			{
				sheath = Sheath::make_params(te_c, ti_c, n_i, std::sqrt(B2),
					cos_theta, me_amu, mi_amu, opts.sheath_fd(),
					opts.sheath_drop());
				m_point[idx] = m_impacts->add(sheath);
			}
			m_flux[idx] = flux;
			m_flux_par[idx] = flux_par;
			m_flux_exb[idx] = flux_exb;
			m_e_sheath[idx] = e_sheath;
			m_ti[idx] = ti_c;
			m_te[idx] = te_c;
			// Each (projectile, charge) with something to sputter is a
			// channel, for picking which one sputtered an atom at birth.
			// The impurities' charge states are from their fixed charge or
			// coronal equilibrium at the cell's ne and Te.
			for (std::size_t p {}; p < m_projectiles.size(); ++p)
			{
				const Projectile& proj {m_projectiles[p]};
				const std::vector<double> f {charge_fractions(proj.spec,
					proj.scd.get(), proj.acd.get(), n_i, te_c)};
				double mean_q {};
				const std::size_t nq {static_cast<std::size_t>(
					proj.spec.atom_num + 1)};
				for (int q {1}; q < static_cast<int>(f.size()); ++q)
				{
					mean_q += q * f[q];
					frac_frame[p][t * nq + q] += f[q] * flux * el.area;
				}
				m_proj_charge[p][idx] = mean_q;

				// With the sheath model, the background ions' channel and
				// those of impurity charge states with more than
				// min_sheath_frac of their ions get a point of the impact
				// table: their yields are found once it's sampled, below,
				// and their weights are conc f until then.
				if (p == 0 && m_point[idx] >= 0)
				{
					add_channel(0, 1, m_point[idx], 1.0, 1.0);
					continue;
				}
				double y {};
				double above {};
				for (int q {1}; q < static_cast<int>(f.size()); ++q)
				{
					if (!(f[q] > 0.0)) continue;
					if (p > 0 && use_sheath && f[q] > min_sheath_frac)
					{
						Sheath::TestIon ion {};
						ion.species = proj.spec.atom_num;
						ion.mass_amu = proj.table.projectile_mass_amu();
						ion.charge = q;
						add_channel(static_cast<int>(p), q,
							m_impacts->add(sheath, ion), f[q],
							proj.spec.conc * f[q]);
						continue;
					}
					const EffectiveYield yq {effective_yield(proj.table,
						sheath_energy(te_c, ti_c, me_amu, mi_amu, q), ti_c,
						angle)};
					y += f[q] * yq.yield;
					above += f[q] * yq.frac_above;
					const double w {proj.spec.conc * f[q] * yq.yield};
					if (p == 0 || w > 0.0)
						add_channel(static_cast<int>(p), q, -1, f[q], w);
				}
				m_proj_yield[p][idx] = y;
				if (above > 0.01) above_table[idx] = 1;
			}
			if (m_chan_weight.size() > static_cast<std::size_t>(
				std::numeric_limits<int>::max()))
			{
				Errors::fatal_error("The sputtered source has more "
					"(projectile, charge) channels than an int can count.");
			}
			m_chan_offset.push_back(static_cast<int>(m_chan_weight.size()));
			if (m_point[idx] < 0)
			{
				// The background ions' mean impact energy and angle
				m_energy[idx] = e_sheath + 2.0 * ti_c;
				m_impact_angle[idx] = angle;
			}
			m_yield[idx] = weighted_yield(idx);

			// 6. Rate, from the part of the element made of the impurity
			m_rate[idx] = flux * m_yield[idx] * sputtering_area(e);

			// The floating drop alone (no presheath), as the sheath model
			// has it, or sheath_drop Te. For self-sputtering without the
			// sheath field (SelfSource).
			m_phi_wall[idx] = opts.sheath_drop() > 0.0
				? opts.sheath_drop() * te_c : e_sheath - 0.5 * te_c;
			m_total_rate[t] += m_rate[idx];
			ions_frame[t] += flux * el.area;
		}
		for (const char a : above_table) m_num_above_table += a;

		// Each frame stands for the times nearer to it than to the other
		// frames (the frame a particle uses is the nearest one), from half
		// way to the frame before to half way to the frame after, and to
		// the ends of the background's time range at the first and last.
		const auto& times {bkg.get_times()};
		m_frame_lo.resize(m_nframes);
		m_frame_hi.resize(m_nframes);
		for (int t {}; t < m_nframes; ++t)
		{
			m_frame_lo[t] = t == 0 ? times[0]
				: 0.5 * (times[t - 1] + times[t]);
			m_frame_hi[t] = t == m_nframes - 1 ? times[t]
				: 0.5 * (times[t] + times[t + 1]);
		}

		// With one frame its window has no length, so give it a length of
		// 1 to weight it
		auto window = [&](int t)
		{
			return m_nframes == 1 ? 1.0 : m_frame_hi[t] - m_frame_lo[t];
		};

		// With the sheath model, the yield averaged over the impact
		// samples of each element's point, weighted by their share of the
		// flux, with energies over Te times the element's Te. The energies
		// and angles of the ions hitting the wall, and of those weighted by
		// their yield (the atoms they sputter), are histogrammed at the
		// same time, averaged over the frames' windows like the rates
		// (ions/s and atoms/s in each bin). Each element and frame is
		// independent, so they're split between the threads, each with
		// histograms of its own that are added up at the end.
		if (m_impacts)
		{
			m_impacts->build();
			const YieldTable& bkg_table {m_projectiles.front().table};

			// The samples flattened, for SourceView
			m_sample_offset.assign(1, 0);
			for (std::size_t p {}; p < m_impacts->size(); ++p)
			{
				for (const auto& smp : m_impacts->samples(
					static_cast<int>(p)))
				{
					m_sample_energy.push_back(smp.energy);
					m_sample_angle.push_back(smp.angle);
					m_sample_weight.push_back(smp.weight);
				}
				m_sample_offset.push_back(static_cast<int>(
					m_sample_energy.size()));
			}

			// Energy bins of 20 a decade from 0.01 eV to 100 keV
			constexpr int per_decade {20};
			constexpr double log_lo {-2.0};
			const int n_ebin {per_decade * 7};
			for (int b {}; b <= n_ebin; ++b)
			{
				m_ion_energy_edges.push_back(std::pow(10.0, log_lo
					+ static_cast<double>(b) / per_decade));
			}
			for (auto* v : {&m_ion_energy, &m_sput_ion_energy})
				v->assign(n_ebin, 0.0);
			for (auto* v : {&m_ion_angle, &m_sput_ion_angle})
				v->assign(90, 0.0);
			double total_window {};
			for (int t {}; t < m_nframes; ++t) total_window += window(t);

			const std::size_t n_proj {m_projectiles.size()};
			for (auto* v : {&m_proj_ion_energy, &m_proj_sput_ion_energy})
				v->assign(n_proj, std::vector<double>(n_ebin, 0.0));
			for (auto* v : {&m_proj_ion_angle, &m_proj_sput_ion_angle})
				v->assign(n_proj, std::vector<double>(90, 0.0));

			int num_above {};
			#pragma omp parallel reduction(+:num_above)
			{
				std::vector<double> ion_e(n_ebin, 0.0), sput_e(n_ebin, 0.0);
				std::vector<double> ion_a(90, 0.0), sput_a(90, 0.0);

				// The impurities' histograms (index 0 unused: the
				// background ions' are the ones above)
				std::vector<std::vector<double>> p_ion_e(n_proj,
					std::vector<double>(n_ebin, 0.0)), p_sput_e {p_ion_e};
				std::vector<std::vector<double>> p_ion_a(n_proj,
					std::vector<double>(90, 0.0)), p_sput_a {p_ion_a};

				#pragma omp for schedule(dynamic, 256)
				for (std::size_t idx = 0; idx < n_all; ++idx)
				{
					// The background ions onto the element in its frame's
					// share of the run (ions/s), for the histograms
					const std::size_t e {idx % n_elem};
					const int t {static_cast<int>(idx / n_elem)};
					const double ions {m_flux[idx]
						* m_surface.elements()[e].area * window(t)
						/ total_window};
					// What they sputter comes off the part made of the
					// impurity only
					const double cov {m_surface.elements()[e].coverage};

					// The impurity channels with points: their yields
					// averaged over their samples, energies scaled by Te,
					// and their impacts histogrammed with their share of
					// the ions
					bool any {};
					for (int k {m_chan_offset[idx]}; k < m_chan_offset[idx
						+ 1]; ++k)
					{
						const int pt {m_chan_point[k]};
						if (pt < 0) continue;
						any = true;
						const int p {m_chan_proj[k]};
						if (p == 0) continue;
						const YieldTable& tab {m_projectiles[p].table};
						const double ions_q {ions * m_projectiles[p].spec.conc
							* m_chan_frac[k]};
						double yq {}, above {};
						for (const auto& smp : m_impacts->samples(pt))
						{
							const double en {smp.energy * m_te[idx]};
							const double ys {tab.get_yield(en, smp.angle)};
							yq += smp.weight * ys;
							if (en > tab.energy_max()) above += smp.weight;
							if (!(ions_q > 0.0)) continue;

							const double w {ions_q * smp.weight};
							const int bin {static_cast<int>(std::floor(
								(std::log10(en) - log_lo) * per_decade))};
							if (bin >= 0 && bin < n_ebin)
							{
								p_ion_e[p][bin] += w;
								p_sput_e[p][bin] += w * ys * cov;
							}
							const int abin {std::clamp(static_cast<int>(
								smp.angle), 0, 89)};
							p_ion_a[p][abin] += w;
							p_sput_a[p][abin] += w * ys * cov;
						}
						m_chan_weight[k] *= yq;
						m_proj_yield[p][idx] += m_chan_frac[k] * yq;
						if (above > 0.01 && !above_table[idx])
						{
							above_table[idx] = 1;
							++num_above;
						}
					}
					const int point {m_point[idx]};
					if (point < 0)
					{
						if (any)
						{
							m_yield[idx] = weighted_yield(idx);
							m_rate[idx] = m_flux[idx] * m_yield[idx]
								* sputtering_area(e);
						}
						continue;
					}
					double y {}, energy {}, ang {}, above {};
					for (const auto& smp : m_impacts->samples(point))
					{
						const double en {smp.energy * m_te[idx]};
						const double ys {bkg_table.get_yield(en,
							smp.angle)};
						y += smp.weight * ys;
						energy += smp.weight * en;
						ang += smp.weight * smp.angle;
						if (en > bkg_table.energy_max())
							above += smp.weight;
						if (!(ions > 0.0)) continue;

						const double w {ions * smp.weight};
						const int bin {static_cast<int>(std::floor(
							(std::log10(en) - log_lo) * per_decade))};
						if (bin >= 0 && bin < n_ebin)
						{
							ion_e[bin] += w;
							sput_e[bin] += w * ys * cov;
						}
						const int abin {std::clamp(static_cast<int>(
							smp.angle), 0, 89)};
						ion_a[abin] += w;
						sput_a[abin] += w * ys * cov;
					}
					if (above > 0.01 && !above_table[idx]) ++num_above;
					m_proj_yield[0][idx] = y;
					m_chan_weight[m_chan_offset[idx]] *= y;
					m_yield[idx] = weighted_yield(idx);
					m_energy[idx] = energy;
					m_impact_angle[idx] = ang;
					m_rate[idx] = m_flux[idx] * m_yield[idx]
						* sputtering_area(e);
				}

				#pragma omp critical
				{
					for (int b {}; b < n_ebin; ++b)
					{
						m_ion_energy[b] += ion_e[b];
						m_sput_ion_energy[b] += sput_e[b];
					}
					for (int b {}; b < 90; ++b)
					{
						m_ion_angle[b] += ion_a[b];
						m_sput_ion_angle[b] += sput_a[b];
					}
					for (std::size_t p {1}; p < n_proj; ++p)
					{
						for (int b {}; b < n_ebin; ++b)
						{
							m_proj_ion_energy[p][b] += p_ion_e[p][b];
							m_proj_sput_ion_energy[p][b] += p_sput_e[p][b];
						}
						for (int b {}; b < 90; ++b)
						{
							m_proj_ion_angle[p][b] += p_ion_a[p][b];
							m_proj_sput_ion_angle[p][b] += p_sput_a[p][b];
						}
					}
				}
			}
			m_num_above_table += num_above;
			m_proj_ion_energy[0] = m_ion_energy;
			m_proj_ion_angle[0] = m_ion_angle;
			m_proj_sput_ion_energy[0] = m_sput_ion_energy;
			m_proj_sput_ion_angle[0] = m_sput_ion_angle;

			// Impurity channels that turned out to sputter nothing are
			// dropped, as they are with the formula
			std::size_t kept {};
			std::vector<int> offset(n_all + 1, 0);
			for (std::size_t idx {}; idx < n_all; ++idx)
			{
				for (int k {m_chan_offset[idx]}; k < m_chan_offset[idx + 1];
					++k)
				{
					if (k > m_chan_offset[idx] && !(m_chan_weight[k] > 0.0))
						continue;
					m_chan_proj[kept] = m_chan_proj[k];
					m_chan_charge[kept] = m_chan_charge[k];
					m_chan_point[kept] = m_chan_point[k];
					m_chan_frac[kept] = m_chan_frac[k];
					m_chan_weight[kept] = m_chan_weight[k];
					++kept;
				}
				offset[idx + 1] = static_cast<int>(kept);
			}
			for (auto* v : {&m_chan_proj, &m_chan_charge, &m_chan_point})
				v->resize(kept);
			m_chan_frac.resize(kept);
			m_chan_weight.resize(kept);
			m_chan_offset = std::move(offset);

			std::fill(m_total_rate.begin(), m_total_rate.end(), 0.0);
			for (std::size_t idx {}; idx < n_all; ++idx)
				m_total_rate[idx / n_elem] += m_rate[idx];
		}

		// The projectiles' tables flattened, for starting particles
		for (const Projectile& proj : m_projectiles)
		{
			FlatTables& f {m_flat_tables};
			const YieldView v {proj.table.view()};
			f.n_energy.push_back(v.n_energy);
			f.n_angle.push_back(v.n_angle);
			f.e_off.push_back(static_cast<int>(f.log_energy.size()));
			f.a_off.push_back(static_cast<int>(f.angle.size()));
			f.y_off.push_back(static_cast<int>(f.yield.size()));
			f.log_energy.insert(f.log_energy.end(), v.log_energy,
				v.log_energy + v.n_energy);
			f.angle.insert(f.angle.end(), v.angle, v.angle + v.n_angle);
			f.yield.insert(f.yield.end(), v.yield, v.yield
				+ static_cast<std::size_t>(v.n_energy) * v.n_angle);
			f.energy_min.push_back(v.energy_min);
			f.target_Es.push_back(v.target_Es);
			f.lambda.push_back(proj.lambda);
		}

		// Computational x, y and z edges of each element's plasma cell,
		// for placing atoms on its face
		const Zones::Zones& zones {bkg.get_zones()};
		m_cell_bounds.reserve(n_elem);
		for (const SurfaceElement& el : m_surface.elements())
		{
			const auto& gx {zones.get_grid_x(el.zone)};
			const auto& gy {zones.get_grid_y(el.zone)};
			const auto& gz {zones.get_grid_z(el.zone)};
			m_cell_bounds.push_back({gx[el.i], gx[el.i + 1], gy[el.j],
				gy[el.j + 1], gz[el.k], gz[el.k + 1]});
		}

		// Atoms sputtered off each element in each frame's window, added
		// up in the order the per-element values are stored, for picking
		// births. The time-averaged rate is the total over the windows
		// divided by their total length.
		m_cdf.resize(n_all);
		double cumulative {};
		double total_time {};
		for (int t {}; t < m_nframes; ++t)
		{
			for (std::size_t e {}; e < n_elem; ++e)
			{
				cumulative += m_rate[t * n_elem + e] * window(t);
				m_cdf[t * n_elem + e] = cumulative;
			}
			total_time += window(t);
		}
		m_source_rate = total_time > 0.0 ? cumulative / total_time : 0.0;

		// Each element's rate averaged the same way, to compare with how
		// much is redeposited on it (see Deposition)
		m_mean_rate.assign(n_elem, 0.0);
		for (int t {}; t < m_nframes; ++t)
		for (std::size_t e {}; e < n_elem; ++e)
		{
			m_mean_rate[e] += m_rate[t * n_elem + e] * window(t)
				/ total_time;
		}

		// Per projectile over the whole run: its sputtered rate, the mean
		// charge of its ions weighted by what they sputter (from the
		// channels, whose weights are the atoms sputtered per background
		// ion), and its charge fractions weighted by its ions' flux. The
		// first two count the ions onto the part of each element made of
		// the impurity, the last all of them.
		const std::size_t n_proj {m_projectiles.size()};
		m_proj_source_rate.assign(n_proj, 0.0);
		m_proj_sput_charge.assign(n_proj, 0.0);
		std::vector<double> sput_weight(n_proj, 0.0);
		for (std::size_t idx {}; idx < n_all; ++idx)
		{
			const int t {static_cast<int>(idx / n_elem)};
			const double ions {m_flux[idx] * sputtering_area(idx % n_elem)
				* window(t)};
			for (int k {m_chan_offset[idx]}; k < m_chan_offset[idx + 1]; ++k)
			{
				const double w {m_chan_weight[k] * ions};
				sput_weight[m_chan_proj[k]] += w;
				m_proj_sput_charge[m_chan_proj[k]] += m_chan_charge[k] * w;
			}
			for (std::size_t p {}; p < n_proj; ++p)
			{
				m_proj_source_rate[p] += m_projectiles[p].spec.conc
					* m_proj_yield[p][idx] * ions;
			}
		}
		double total_ions {};
		for (int t {}; t < m_nframes; ++t)
			total_ions += ions_frame[t] * window(t);
		m_proj_fracs.resize(n_proj);
		for (std::size_t p {}; p < n_proj; ++p)
		{
			if (total_time > 0.0) m_proj_source_rate[p] /= total_time;
			if (sput_weight[p] > 0.0) m_proj_sput_charge[p] /= sput_weight[p];
			const std::size_t nq {static_cast<std::size_t>(
				m_projectiles[p].spec.atom_num + 1)};
			m_proj_fracs[p].assign(nq, 0.0);
			if (!(total_ions > 0.0)) continue;
			for (int t {}; t < m_nframes; ++t)
			for (std::size_t q {}; q < nq; ++q)
			{
				m_proj_fracs[p][q] += frac_frame[p][t * nq + q] * window(t)
					/ total_ions;
			}
		}
	}

	/**
	* @name Accessors
	* The surface elements, how many there are, the number of time frames,
	* and the per-element values in every frame (index t * size() + e):
	* the ion flux onto the wall and its parallel and E x B parts (m^-2
	* s^-1, positive into the wall), the mean impact energy (eV), the
	* effective yield and the sputtered rate (atoms/s). Also the total rate
	* in each frame, its mean over the frames, and how many element-frames
	* had more than 1% of their ions above the end of the yield table.
	* source_rate is the total rate averaged over the frames' windows
	* (see sample_birth), mean_rate is each element's rate averaged the
	* same way, and frame_lo and frame_hi are the windows.
	*/
	///@{
	const Surface& Source::surface() const {return m_surface;}
	std::size_t Source::size() const {return m_surface.size();}
	int Source::nframes() const {return m_nframes;}
	const std::vector<double>& Source::flux() const {return m_flux;}
	const std::vector<double>& Source::flux_par() const {return m_flux_par;}
	const std::vector<double>& Source::flux_exb() const {return m_flux_exb;}
	const std::vector<double>& Source::energy() const {return m_energy;}
	const std::vector<double>& Source::yield() const {return m_yield;}
	const std::vector<double>& Source::rate() const {return m_rate;}
	const std::vector<double>& Source::total_rate() const
		{return m_total_rate;}
	int Source::num_above_table() const {return m_num_above_table;}
	double Source::source_rate() const {return m_source_rate;}
	const std::vector<double>& Source::mean_rate() const {return m_mean_rate;}
	const std::vector<double>& Source::frame_lo() const {return m_frame_lo;}
	const std::vector<double>& Source::frame_hi() const {return m_frame_hi;}

	/**
	* The D+ yield table the source was made with.
	*/
	const YieldTable& Source::table() const
		{return m_projectiles.front().table;}

	/**
	* The species sputtering the wall, the background ions first, and one
	* species' effective yield per idx (frame * size() + element),
	* averaged over its charge states. yield() is these weighted by the
	* species' densities over ne.
	*
	* @param p Index of the species in projectiles().
	* @return Its yields.
	*/
	const std::vector<Projectile>& Source::projectiles() const
		{return m_projectiles;}
	const std::vector<double>& Source::projectile_yield(const std::size_t p)
		const {return m_proj_yield.at(p);}

	/**
	* The area of an element that sputters: its area times its coverage,
	* the share of it made of the impurity (sput_wall_regions; 1 without
	* wall regions). The rates sputtered off it are its ion flux times
	* the yield times this.
	*
	* @param e Index of the element.
	* @return The area (m^2).
	*/
	double Source::sputtering_area(const std::size_t e) const
	{
		const SurfaceElement& el {m_surface.elements()[e]};
		return el.area * el.coverage;
	}

	/**
	* @name Projectiles over the run
	* For one projectile (an index into projectiles()): the rate its ions
	* sputter atoms off each element in each frame (atoms/s, per idx; these
	* add up to rate() over the projectiles), that rate over the whole wall
	* averaged over the frames' windows (they add up to source_rate()), its
	* ions' charge fractions over the whole wall weighted by their flux and
	* averaged the same way (index the charge, 0 to the projectile's Z),
	* and the mean charge of its ions weighted by the atoms they sputter.
	* With the sheath model, also its ions' impact energy and angle
	* histograms, as ion_energy() and the others are for the background
	* ions (which are projectile 0's); only charge states with impact table
	* points (more than min_sheath_frac of the ions) are in them. They're
	* empty with the formula.
	*/
	///@{
	std::vector<double> Source::projectile_rate(const std::size_t p) const
	{
		const std::vector<double>& y {m_proj_yield.at(p)};
		const double conc {m_projectiles[p].spec.conc};
		const std::size_t n {size()};
		std::vector<double> r(y.size());
		for (std::size_t idx {}; idx < y.size(); ++idx)
		{
			r[idx] = m_flux[idx] * conc * y[idx] * sputtering_area(idx % n);
		}
		return r;
	}
	double Source::projectile_source_rate(const std::size_t p) const
		{return m_proj_source_rate.at(p);}
	const std::vector<double>& Source::projectile_fractions(
		const std::size_t p) const {return m_proj_fracs.at(p);}
	double Source::projectile_sputtering_charge(const std::size_t p) const
		{return m_proj_sput_charge.at(p);}
	const std::vector<double>& Source::projectile_ion_energy(
		const std::size_t p) const
	{
		static const std::vector<double> none {};
		return m_proj_ion_energy.empty() ? none : m_proj_ion_energy.at(p);
	}
	const std::vector<double>& Source::projectile_ion_angle(
		const std::size_t p) const
	{
		static const std::vector<double> none {};
		return m_proj_ion_angle.empty() ? none : m_proj_ion_angle.at(p);
	}
	const std::vector<double>& Source::projectile_sputtering_ion_energy(
		const std::size_t p) const
	{
		static const std::vector<double> none {};
		return m_proj_sput_ion_energy.empty() ? none
			: m_proj_sput_ion_energy.at(p);
	}
	const std::vector<double>& Source::projectile_sputtering_ion_angle(
		const std::size_t p) const
	{
		static const std::vector<double> none {};
		return m_proj_sput_ion_angle.empty() ? none
			: m_proj_sput_ion_angle.at(p);
	}
	///@}

	/**
	* @name Projectile charges and channels
	* A projectile's mean charge at the wall per idx, and the channels:
	* the (projectile, charge) pairs sputtering at each idx, those of idx
	* from channel_offset()[idx] to channel_offset()[idx + 1], with the
	* atoms each sputters per background ion (density over ne x the
	* charge's share x its yield), the impact table point its energies and
	* angles come from (-1 for the formula) and the charge's share of the
	* projectile's ions. The background ions' channel comes first at every
	* idx; an impurity's only where it sputters anything. The weights at an
	* idx add up to yield() there.
	*/
	///@{
	const std::vector<double>& Source::projectile_charge(const std::size_t p)
		const {return m_proj_charge.at(p);}
	const std::vector<int>& Source::channel_offset() const
		{return m_chan_offset;}
	const std::vector<int>& Source::channel_projectile() const
		{return m_chan_proj;}
	const std::vector<int>& Source::channel_charge() const
		{return m_chan_charge;}
	const std::vector<double>& Source::channel_weight() const
		{return m_chan_weight;}
	const std::vector<int>& Source::channel_point() const
		{return m_chan_point;}
	const std::vector<double>& Source::channel_fraction() const
		{return m_chan_frac;}
	///@}

	/**
	* Computational x and y edges of each element's plasma cell,
	* {x_lo, x_hi, y_lo, y_hi}, one per element.
	*/
	const std::vector<std::array<double, n_cell_bounds>>&
		Source::cell_bounds() const
		{return m_cell_bounds;}

	/**
	* The floating sheath drop in front of each element (V), without the
	* presheath's 0.5 Te: what the sheath model's field holds, or
	* sheath_drop Te if that's set. Per frame and element, like rate().
	*/
	const std::vector<double>& Source::phi_wall() const {return m_phi_wall;}

	/**
	* The background's toroidal handedness, for the elements' normals
	* (SurfaceElement::normal_xyz).
	*/
	double Source::phi_sign() const {return m_phi_sign;}

	/**
	* Mean angle from the normal the ions hit each element at (degrees),
	* weighted by their share of the flux: from the sheath model's
	* samples with sput_impact_opt = "sheath", or sput_angle_val. Per
	* frame and element, like rate().
	*/
	const std::vector<double>& Source::impact_angle() const
	{
		return m_impact_angle;
	}

	/// The D+ impact table, or nullptr without the sheath model
	const Sheath::ImpactTable* Source::impacts() const
	{
		return m_impacts.get();
	}

	/**
	* @name Ion impact histograms
	* With the sheath model only (empty otherwise): the edges of the
	* energy bins (eV, 20 a decade from 0.01 eV to 100 keV), and the rate
	* ions hit the whole wall in each energy bin and each 1 degree bin of
	* angle from the normal (ions/s), and the same weighted by their
	* yield, the rate the ions in each bin sputter atoms (atoms/s). All
	* averaged over the frames' windows, like source_rate.
	*/
	///@{
	const std::vector<double>& Source::ion_energy_edges() const
		{return m_ion_energy_edges;}
	const std::vector<double>& Source::ion_energy() const
		{return m_ion_energy;}
	const std::vector<double>& Source::ion_angle() const
		{return m_ion_angle;}
	const std::vector<double>& Source::sputtering_ion_energy() const
		{return m_sput_ion_energy;}
	const std::vector<double>& Source::sputtering_ion_angle() const
		{return m_sput_ion_angle;}
	///@}

	double Source::mean_total_rate() const
	{
		if (m_total_rate.empty()) return 0.0;
		double sum {};
		for (const double r : m_total_rate) sum += r;
		return sum / m_total_rate.size();
	}
	///@}

	/**
	* Prints the source as fields of the run's Sputtered source section:
	* the ions onto the wall, their mean impact energy, angle and yield
	* (weighted by the flux; the yield by the flux onto the part of the
	* wall made of the impurity), where the impacts came from, and the
	* source, averaged over the frames (with its range if it changes).
	* With impurity projectiles, a table of each one's rate, share of the
	* source, yield per ion of its own and mean charge onto the wall and of
	* the ions that sputter. Then any warnings from the calculation.
	*/
	void Source::print_summary() const
	{
		double sum_flux_area {};
		double sum_par {};
		double sum_exb {};
		double sum_energy {};
		double sum_yield {};
		double sum_angle {};
		double sum_flux_cov {};		// Onto the part made of the impurity
		const std::size_t n {size()};
		for (int t {}; t < m_nframes; ++t)
		for (std::size_t e {}; e < n; ++e)
		{
			const std::size_t idx {t * n + e};
			const double a {m_surface.elements()[e].area};
			sum_flux_area += m_flux[idx] * a;
			sum_par += m_flux_par[idx] * a;
			sum_exb += m_flux_exb[idx] * a;
			sum_energy += m_energy[idx] * m_flux[idx] * a;
			sum_angle += m_impact_angle[idx] * m_flux[idx] * a;

			// The yield is the mean over the ions onto the part of the
			// wall made of the impurity, so that the source is those ions
			// times the yield
			const double a_cov {sputtering_area(e)};
			sum_yield += m_yield[idx] * m_flux[idx] * a_cov;
			sum_flux_cov += m_flux[idx] * a_cov;
		}

		using Output::field;
		using Output::num;
		if (sum_flux_area > 0.0)
		{
			field("Ions", num(sum_flux_area / m_nframes, "ions/s")
				+ " onto the wall");
			field("Net flux", "parallel " + num(sum_par / m_nframes,
				"ions/s") + ", E x B " + num(sum_exb / m_nframes, "ions/s"),
				Output::Level::verbose);
			field("Impacts", num(sum_energy / sum_flux_area, "eV") + " and "
				+ num(sum_angle / sum_flux_area, "degrees") + " from the "
				"normal on average");
		}
		if (m_impacts)
		{
			const std::string model {m_impacts->model()
				== Sheath::Model::brooks ? "brooks" : "borodkina"};
			const std::size_t npoints {m_impacts->size()};
			std::string text {Output::count(m_impacts->num_ions())
				+ " per point at " + Output::count(static_cast<std::int64_t>(
				npoints)) + (npoints == 1 ? " point" : " points")
				+ ", through the " + model + " sheath"};
			if (m_impacts->lost() > 0)
				text += "; " + Output::count(m_impacts->lost()) + " lost";
			field("Test ions", text);
			field("Energy error", "at most " + num(m_impacts
				->max_energy_error()) + " of the drop",
				Output::Level::verbose);
		}
		if (sum_flux_cov > 0.0)
		{
			field("Yield", num(sum_yield / sum_flux_cov) + " per ion "
				"(weighted by the flux" + (m_surface.regions() != nullptr
				? " onto the impurity)" : ")"));
		}

		std::string rate {num(mean_total_rate(), "atoms/s")};
		if (!m_total_rate.empty())
		{
			const auto [lo, hi] {std::minmax_element(m_total_rate.begin(),
				m_total_rate.end())};
			if (num(*lo) != num(*hi))
			{
				rate += " on average, " + Output::range(*lo, *hi) + " over "
					+ Output::count(m_nframes) + " frames";
			}
		}
		field("Source", rate);

		if (m_projectiles.size() > 1)
		{
			// One row per projectile: rate, share, yield per ion of its
			// own, and mean charge onto the wall (of those that sputter)
			// The header and the rows share their column widths
			constexpr const char* row_format {"    %-14s %7s  %5s  %-8s  "
				"%s\n"};
			char head[160];
			std::snprintf(head, sizeof(head), row_format, "", "atoms/s",
				"share", "yield", "charge");
			std::string table {"  By projectile" + std::string(head).substr(
				15)};
			std::vector<std::string> coronal {};
			for (std::size_t p {}; p < m_projectiles.size(); ++p)
			{
				double y {};
				for (int t {}; t < m_nframes; ++t)
				for (std::size_t e {}; e < n; ++e)
				{
					const std::size_t idx {t * n + e};
					y += m_proj_yield[p][idx] * m_flux[idx]
						* sputtering_area(e);
				}
				double q {};
				for (std::size_t c {}; c < m_proj_fracs[p].size(); ++c)
					q += c * m_proj_fracs[p][c];
				const auto& spec {m_projectiles[p].spec};
				std::string name {"plasma ions"};
				if (p > 0)
				{
					const std::string el {Output::element(spec.atom_num)};
					name = el + (spec.charge > 0 ? std::to_string(
						spec.charge) + "+" : "") + " at " + Output::exact(
						spec.conc) + " ne";
					if (spec.charge == 0) coronal.push_back(el);
				}
				const std::string share {m_source_rate > 0.0
					? Output::percent(m_proj_source_rate[p] / m_source_rate)
					: "0%"};
				char buf[160];
				const std::string charge {num(q) + " (" + num(
					m_proj_sput_charge[p]) + ")"};
				std::snprintf(buf, sizeof(buf), row_format, name.c_str(),
					num(m_proj_source_rate[p]).c_str(), share.c_str(),
					num(sum_flux_cov > 0.0 ? y / sum_flux_cov : 0.0)
					.c_str(), charge.c_str());
				table += buf;
			}
			table += "  Charge: the mean onto the wall (and of the ions "
				"that sputter).\n";
			if (!coronal.empty())
			{
				std::string list {};
				for (std::size_t c {}; c < coronal.size(); ++c)
				{
					list += (c == 0 ? "" : c + 1 == coronal.size()
						? " and " : ", ") + coronal[c];
				}
				table += "  " + list + (coronal.size() == 1 ? " is" : " are")
					+ " in coronal equilibrium with the plasma.\n";
			}
			Output::raw(Output::Level::normal, table);

			for (const Projectile& p : m_projectiles)
			{
				if (!p.scd || !p.acd) continue;
				field(Output::element(p.spec.atom_num) + " rates",
					"OpenADAS year " + std::to_string(p.spec.openadas_year)
					+ ", " + Output::file_name(p.scd->path()) + " and "
					+ Output::file_name(p.acd->path()),
					Output::Level::verbose);
			}
		}

		if (m_num_above_table > 0)
		{
			Output::warn(Output::count(m_num_above_table) + " element-frames "
				"had more than 1% of their ions above the yield table's "
				"highest energy; the yield at that energy was used for "
				"them.");
		}
		for (const auto& w : m_warnings) Output::warn(w);
	}

	/**
	* Picks the energy of an ion that sputtered an atom.
	*
	* The ions hitting the wall have energies E_sheath + eps, with eps from
	* Gamma(2, ti). The ones that sputter an atom are weighted by the
	* yield, so their energies go as Y(E) p(eps). Near threshold that's
	* only the fast tail. The energy is picked from the same points as
	* effective_yield, weighted by w_i Y(E_i), so it's one of those points.
	*
	* @param table Sputtering yield table.
	* @param e_sheath Energy gained in the sheath and presheath (eV).
	* @param ti Ion temperature (eV), > 0.
	* @param angle Angle of incidence from the surface normal (degrees).
	* @param u Uniform random number in [0, 1).
	* @return Energy of the ion (eV), or the mean energy e_sheath + 2 ti if
	*         no energy sputters anything.
	*/
	double sample_impact_energy(const YieldTable& table, const double e_sheath,
		const double ti, const double angle, const double u)
	{
		return Sputtering::sample_impact_energy(table.view(),
			quadrature_view(), e_sheath, ti, angle, u);
	}

	// sample_thompson is in sputtering_hd.h, shared with the GPU

	/**
	* Picks a direction from a cosine distribution about a unit normal.
	*
	* The number of atoms leaving at angle theta from the normal goes as
	* cos(theta) sin(theta), so cos^2(theta) is uniform: cos(theta) =
	* sqrt(u1). The azimuth is 2 pi u2. The direction is put together from
	* the normal and two unit vectors perpendicular to it.
	*
	* @param n Unit normal, which the direction is on the same side of.
	* @param u1 Uniform random number in [0, 1), for the polar angle.
	* @param u2 Uniform random number in [0, 1), for the azimuth.
	* @return Unit direction.
	*/
	std::array<double, 3> cosine_direction(const std::array<double, 3>& n,
		const double u1, const double u2)
	{
		std::array<double, 3> d {};
		Sputtering::cosine_direction(n.data(), u1, u2, d.data());
		return d;
	}

	/**
	* Picks where, when and how fast a new sputtered atom starts.
	*
	* See the top of this file for the steps. The atom starts on its
	* element's face, moved a thousandth of a cell into the plasma cell so
	* it isn't on the edge of the wall cell, at a uniformly random place
	* along the face and in the element's range of phi. Its direction is
	* from the element's normal at its own phi.
	*
	* @param rng Random number generator of the calling thread.
	* @return The new atom. Its charge (0) and weight are set by the caller.
	*/
	Birth Source::sample_birth(pcg32& rng) const
	{
		if (m_cdf.empty() || !(m_cdf.back() > 0.0))
		{
			Errors::fatal_error("Can't start sputtered atoms, since nothing "
				"is sputtered (the source is 0 everywhere).");
		}
		return Sputtering::sample_birth(view(), rng);
	}

	/**
	* What sample_birth needs, as flat arrays pointing into this source's
	* own vectors (and its surface's and yield table's), for the routine
	* shared with the GPU.
	*
	* @return The view.
	*/
	SourceView Source::view() const
	{
		SourceView v {};
		v.el = m_surface.view();
		v.table = m_projectiles.front().table.view();
		v.quad = quadrature_view();
		v.n_idx = m_cdf.size();
		v.cdf = m_cdf.data();
		v.frame_lo = m_frame_lo.data();
		v.frame_hi = m_frame_hi.data();
		static_assert(sizeof(std::array<double, 4>) == 4 * sizeof(double));
		v.cell_bounds = m_cell_bounds.empty() ? nullptr
			: m_cell_bounds.front().data();
		v.e_sheath = m_e_sheath.data();
		v.ti = m_ti.data();
		v.te = m_te.data();
		v.energy = m_energy.data();
		v.impact_angle = m_impact_angle.data();
		v.point = m_point.data();
		v.sample_offset = m_sample_offset.data();
		v.sample_energy = m_sample_energy.data();
		v.sample_angle = m_sample_angle.data();
		v.sample_weight = m_sample_weight.data();
		v.angle = m_angle;
		v.lambda = m_projectiles.front().lambda;
		v.imp_mass_kg = m_imp_mass_kg;
		v.phi_sign = m_phi_sign;

		v.n_proj = static_cast<int>(m_projectiles.size());
		const FlatTables& f {m_flat_tables};
		v.proj.n_energy = f.n_energy.data();
		v.proj.n_angle = f.n_angle.data();
		v.proj.e_off = f.e_off.data();
		v.proj.a_off = f.a_off.data();
		v.proj.y_off = f.y_off.data();
		v.proj.log_energy = f.log_energy.data();
		v.proj.angle = f.angle.data();
		v.proj.yield = f.yield.data();
		v.proj.energy_min = f.energy_min.data();
		v.proj.target_Es = f.target_Es.data();
		v.proj.lambda = f.lambda.data();
		v.chan_offset = m_chan_offset.data();
		v.chan_proj = m_chan_proj.data();
		v.chan_charge = m_chan_charge.data();
		v.chan_point = m_chan_point.data();
		v.chan_weight = m_chan_weight.data();
		return v;
	}

	namespace
	{
		/// Adds to a CPU tally from inside OpenMP loops, for the routines
		/// shared with the GPU (which add with atomicAdd)
		struct OmpAdd
		{
			void operator()(double* p, const double value) const
			{
				#pragma omp atomic
				*p += value;
			}
		};
	}

	/**
	* Sets up empty tallies for a surface.
	*
	* Each wall cell that borders the plasma gets a list of the surface
	* elements on it (usually one, or two at a corner of the staircase), so
	* an atom absorbed in that wall cell can be put on one of them. Each
	* element on a wall face of its zone (a target) is found instead by its
	* zone, face, cell along the face and toroidal cell, so an atom
	* absorbed at that face can be put on it (add_at_wall_face). Both are
	* kept as sorted keys (cell_key, wall_face_key) searched by bisection,
	* which works the same on the GPU. The time since birth is binned in 10
	* bins per decade from 1e-10 s to 1e-1 s (shorter and longer times go
	* in the first and last bins), and the charge from 0 to the atomic
	* number.
	*
	* @param surface The surface elements. It has to outlive this object.
	* @param atomic_number Atomic number of the impurity.
	* @param phi_sign Handedness of (R, phi, Z), for the impact angles.
	*/
	Deposition::Deposition(const Surface& surface, const int atomic_number,
		const double phi_sign)
		: m_surface {&surface},
		m_redeposited(surface.size(), 0.0),
		m_charge(atomic_number + 1, 0.0),
		m_prompt(surface.size(), 0.0),
		m_prompt_charge(atomic_number + 1, 0.0),
		m_phi_sign {phi_sign},
		m_angle(90, 0.0),
		m_element_energy(surface.size(), 0.0)
	{
		// (key, element) pairs, sorted by key and then element, so each
		// wall cell's elements stay in element order (the first is the
		// default pick, as before)
		std::vector<std::pair<std::uint64_t, int>> cells {};
		std::vector<std::pair<std::uint64_t, int>> faces {};
		for (std::size_t e {}; e < surface.size(); ++e)
		{
			const SurfaceElement& el {surface.elements()[e]};
			const int ie {static_cast<int>(e)};
			if (el.on_wall_face())
			{
				faces.emplace_back(wall_face_key(el.zone,
					static_cast<int>(el.face), el.i, el.j, el.k), ie);
				continue;
			}
			cells.emplace_back(cell_key(el.wall_zone, el.wall_i, el.wall_j,
				el.k), ie);
		}
		std::sort(cells.begin(), cells.end());
		std::sort(faces.begin(), faces.end());

		for (const auto& [key, e] : cells)
		{
			if (m_wall_cell_keys.empty() || m_wall_cell_keys.back() != key)
			{
				m_wall_cell_keys.push_back(key);
				m_wall_cell_start.push_back(static_cast<int>(
					m_wall_cell_elems.size()));
			}
			m_wall_cell_elems.push_back(e);
		}
		m_wall_cell_start.push_back(static_cast<int>(
			m_wall_cell_elems.size()));

		// One element per wall face cell; a later one with the same key
		// replaced the earlier in the map this used to be, so keep the last
		for (const auto& [key, e] : faces)
		{
			if (!m_wall_face_keys.empty() && m_wall_face_keys.back() == key)
			{
				m_wall_face_elems.back() = e;
				continue;
			}
			m_wall_face_keys.push_back(key);
			m_wall_face_elems.push_back(e);
		}

		constexpr int per_decade {10};
		constexpr int decades {9};
		for (int b {}; b <= per_decade * decades; ++b)
		{
			m_lifetime_edges.push_back(std::pow(10.0,
				-10.0 + static_cast<double>(b) / per_decade));
		}
		m_lifetime.assign(m_lifetime_edges.size() - 1, 0.0);

		// Impact energies from 0.01 eV to 100 keV, 20 bins a decade
		for (int b {}; b <= 20 * 7; ++b)
			m_energy_edges.push_back(std::pow(10.0, -2.0 + b / 20.0));
		m_energy.assign(m_energy_edges.size() - 1, 0.0);
	}

	/**
	* The lookups and tallies as flat arrays, pointing into this object's
	* own vectors, for the routines shared with the GPU
	* (sputtering_hd.h). Adding through the view adds to this object.
	*
	* @return The view.
	*/
	DepositionView Deposition::view()
	{
		DepositionView d {};
		d.el = m_surface->view();
		d.phi_sign = m_phi_sign;
		d.n_wall_cells = m_wall_cell_keys.size();
		d.wall_cell_keys = m_wall_cell_keys.data();
		d.wall_cell_start = m_wall_cell_start.data();
		d.wall_cell_elems = m_wall_cell_elems.data();
		d.n_wall_faces = m_wall_face_keys.size();
		d.wall_face_keys = m_wall_face_keys.data();
		d.wall_face_elems = m_wall_face_elems.data();
		d.n_lifetime = static_cast<int>(m_lifetime.size());
		d.lifetime_edges = m_lifetime_edges.data();
		d.n_energy = static_cast<int>(m_energy.size());
		d.energy_edges = m_energy_edges.data();
		d.n_angle = static_cast<int>(m_angle.size());
		d.n_charge = static_cast<int>(m_charge.size());
		d.redeposited = m_redeposited.data();
		d.prompt = m_prompt.data();
		d.element_energy = m_element_energy.data();
		d.lifetime = m_lifetime.data();
		d.charge = m_charge.data();
		d.prompt_charge = m_prompt_charge.data();
		d.energy = m_energy.data();
		d.angle = m_angle.data();
		d.scalars = m_scalars.data();
		return d;
	}

	/**
	* Adds tallies kept elsewhere (a GPU's, copied back to the host) to
	* these. They must be for the same surface and impurity, so the arrays
	* have the same sizes.
	*
	* @param other The tallies to add (only the tally arrays are read).
	*/
	void Deposition::add_tallies(const DepositionView& other)
	{
		auto add = [](std::vector<double>& to, const double* from)
		{
			for (std::size_t n {}; n < to.size(); ++n) to[n] += from[n];
		};
		add(m_redeposited, other.redeposited);
		add(m_prompt, other.prompt);
		add(m_element_energy, other.element_energy);
		add(m_lifetime, other.lifetime);
		add(m_charge, other.charge);
		add(m_prompt_charge, other.prompt_charge);
		add(m_energy, other.energy);
		add(m_angle, other.angle);
		for (int n {}; n < num_dep_scalars; ++n)
			m_scalars[n] += other.scalars[n];
	}

	/**
	* Adds an atom absorbed after moving into a wall cell (chi = 1).
	*
	* The atom is put on a surface element bordering that wall cell: the one
	* whose plasma cell it just came from if there is one, otherwise the
	* first. If no element borders the wall cell (the atom went more than a
	* cell into the wall in one step), it's counted as unassigned. Its time
	* since birth and charge are tallied, and its impact energy and angle if
	* given. The work is done by the routine shared with the GPU
	* (Sputtering::add_into_wall_cell in sputtering_hd.h). Called from
	* inside OpenMP loops, so the adds are atomic.
	*
	* @param zone Zone of the wall cell.
	* @param i x index of the wall cell.
	* @param j y index of the wall cell.
	* @param k z index of the wall cell.
	* @param prev_zone Zone of the cell the atom was in before.
	* @param prev_i x index of the cell it was in before.
	* @param prev_j y index of the cell it was in before.
	* @param pt Time since the atom was born (s).
	* @param q Its charge.
	* @param weight Its weight (atoms/s).
	* @param prompt_by The time since birth up to which its return is
	*        prompt (Slots::Slots::prompt_by). Below 0 (the default) it
	*        isn't.
	* @param impact Its velocity and mass, for the impact tallies, or
	*        nullptr.
	* @return Index of the element it was put on, or -1 if none.
	*/
	long Deposition::add_into_wall_cell(const int zone, const int i,
		const int j, const int k, const int prev_zone, const int prev_i,
		const int prev_j, const double pt, const int q, const double weight,
		const double prompt_by, const Impact* impact)
	{
		return Sputtering::add_into_wall_cell(view(), zone, i, j, k,
			prev_zone, prev_i, prev_j, pt, q, weight, prompt_by,
			impact != nullptr ? impact->v.data() : nullptr,
			impact != nullptr ? impact->mass : 0.0, OmpAdd {});
	}

	/**
	* Adds an atom absorbed at a wall face (e.g., a divertor target at the
	* end of a zone).
	*
	* If the surface has elements on wall faces (a grid fitted to the
	* targets), the atom is put on the one at the cell of the face it
	* crossed: its position along the face and in z picks the cell. z is
	* wrapped first if the zone is periodic in z, since the z faces are
	* checked after the y faces, so z can still be just past the zone's
	* end. Otherwise (SOLEDGE3X, whose wall faces are inside the material,
	* or a face with no element) it's only counted in wall_face. The work
	* is done by the routine shared with the GPU
	* (Sputtering::add_at_wall_face in sputtering_hd.h). Called from inside
	* OpenMP loops, so the adds are atomic.
	*
	* @param zones The background's zones.
	* @param zone Zone whose face the atom crossed.
	* @param face The face it crossed.
	* @param pos Its computational position (x, y, z) in that zone, past
	*        the face.
	* @param pt Time since the atom was born (s).
	* @param q Its charge.
	* @param weight Its weight (atoms/s).
	* @param prompt_by The time since birth up to which its return is
	*        prompt (Slots::Slots::prompt_by). Below 0 (the default) it
	*        isn't.
	* @param impact Its velocity and mass, for the impact tallies, or
	*        nullptr.
	* @return Index of the element it was put on, or -1 if none.
	*/
	long Deposition::add_at_wall_face(const Zones::Zones& zones,
		const int zone, const Zones::Face face,
		const std::array<double, 3>& pos, const double pt, const int q,
		const double weight, const double prompt_by, const Impact* impact)
	{
		return Sputtering::add_at_wall_face(view(), zones.view(), zone,
			static_cast<int>(face), pos.data(), pt, q, weight, prompt_by,
			impact != nullptr ? impact->v.data() : nullptr,
			impact != nullptr ? impact->mass : 0.0, OmpAdd {});
	}

	/**
	* Turns on self-sputtering: the boundary check then passes each atom
	* put on an element to it (SelfSource::rebirth).
	*
	* @param self The self-sputtering source, which has to outlive this
	*        object, or nullptr to turn it off.
	*/
	void Deposition::set_self(SelfSource* self)
	{
		m_self = self;
		if (self != nullptr) self->set_deposition(this);
	}

	/**
	* The self-sputtering source, or nullptr if self-sputtering is off.
	*/
	SelfSource* Deposition::self() const {return m_self;}

	/**
	* Adds up the tallies of every MPI rank onto one of them. Must be
	* called by every rank. The other ranks' tallies are left as they were.
	*
	* @param root Rank to add them up on.
	*/
	void Deposition::reduce(const int root)
	{
		int rank {};
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
		auto sum = [&](std::vector<double>& v)
		{
			std::vector<double> total(v.size(), 0.0);
			MPI_Reduce(v.data(), total.data(), static_cast<int>(v.size()),
				MPI_DOUBLE, MPI_SUM, root, MPI_COMM_WORLD);
			if (rank == root) v = total;
		};
		std::vector<double> scalars(m_scalars.begin(), m_scalars.end());
		sum(scalars);
		std::copy(scalars.begin(), scalars.end(), m_scalars.begin());
		sum(m_energy);
		sum(m_angle);
		sum(m_element_energy);
		sum(m_redeposited);
		sum(m_lifetime);
		sum(m_charge);
		sum(m_prompt);
		sum(m_prompt_charge);
	}

	/**
	* @name Accessors
	* The rate atoms are redeposited on each surface element, into wall
	* cells with no element (unassigned) and at wall faces, and their total
	* (atoms/s). Also the edges of the time since birth bins (s), the rate
	* in each bin, and the rate at each charge state, for every redeposited
	* atom. The prompt returns onto each element and at each charge state,
	* and their total (every prompt return, including those that land with
	* no element under them). The mean time since birth of the redeposited
	* atoms (s). The impact energy bin edges (eV), and the rate in each
	* energy bin and each 1 degree bin of the angle from the element's
	* normal, their means (eV, degrees), and the sum of weight * energy on
	* each element (eV atoms/s), for the particles added with an Impact.
	*/
	///@{
	const std::vector<double>& Deposition::energy_edges() const
		{return m_energy_edges;}
	const std::vector<double>& Deposition::impact_energy() const
		{return m_energy;}
	const std::vector<double>& Deposition::impact_angle() const
		{return m_angle;}
	const std::vector<double>& Deposition::element_energy() const
		{return m_element_energy;}
	double Deposition::mean_lifetime() const
	{
		const double tot {total()};
		return tot > 0.0 ? m_scalars[dep_lifetime_sum] / tot : 0.0;
	}
	double Deposition::mean_energy() const
	{
		return m_scalars[dep_energy_weight] > 0.0 ? m_scalars[dep_energy_sum] / m_scalars[dep_energy_weight] : 0.0;
	}
	double Deposition::mean_angle() const
	{
		return m_scalars[dep_angle_weight] > 0.0 ? m_scalars[dep_angle_sum] / m_scalars[dep_angle_weight] : 0.0;
	}
	const std::vector<double>& Deposition::redeposited() const
		{return m_redeposited;}
	double Deposition::unassigned() const {return m_scalars[dep_unassigned];}
	double Deposition::wall_face() const {return m_scalars[dep_wall_face];}
	double Deposition::total() const
	{
		double sum {m_scalars[dep_unassigned] + m_scalars[dep_wall_face]};
		for (const double r : m_redeposited) sum += r;
		return sum;
	}
	const std::vector<double>& Deposition::lifetime_edges() const
		{return m_lifetime_edges;}
	const std::vector<double>& Deposition::lifetime() const
		{return m_lifetime;}
	const std::vector<double>& Deposition::charge() const {return m_charge;}
	const std::vector<double>& Deposition::prompt() const {return m_prompt;}
	const std::vector<double>& Deposition::prompt_charge() const
		{return m_prompt_charge;}
	double Deposition::prompt_total() const
	{
		double sum {};
		for (const double r : m_prompt_charge) sum += r;
		return sum;
	}
	///@}

	/**
	* Prints how much of the sputtered source comes back to the wall, how
	* quickly, in what charge state and how it hits, as fields of the
	* Results section:
	*
	*   Redeposition  1.77e12 atoms/s, 79% of the source
	*                 47% within 1 us, 99% within 10 us, 100% within 100 us
	*                 mean charge 1.24, 2.01 us after birth
	*                 57.6 eV, 18.7 degrees from the normal on impact
	*   Prompt        1.74e12 atoms/s, 78% of the source
	*
	* The prompt ones are back within one singly charged gyroperiod of
	* first ionizing.
	*
	* @param source_rate The sputtered source (atoms/s), to compare with.
	*/
	void Deposition::print_summary(const double source_rate) const
	{
		using Output::field;
		using Output::num;
		using Output::together;
		const auto of_source = [source_rate](const double rate)
		{
			return source_rate > 0.0 ? ", " + Output::percent(rate
				/ source_rate) + " of the source" : std::string {};
		};

		const double tot {total()};
		if (!(tot > 0.0))
		{
			field("Redeposition", "none");
			return;
		}
		field("Redeposition", num(tot, "atoms/s") + of_source(tot));

		// Share back within 1 us, 10 us, ..., up to the first that has
		// them all. The bin edges are powers of 10^0.1, so these are bin
		// edges.
		std::string within {};
		for (const double t : {1e-6, 1e-5, 1e-4, 1e-3})
		{
			double back {};
			for (std::size_t b {}; b < m_lifetime.size(); ++b)
			{
				if (m_lifetime_edges[b + 1] <= t * (1.0 + 1e-9))
					back += m_lifetime[b];
			}
			const std::string share {Output::percent(back / tot)};
			within += (within.empty() ? "" : ", ") + together(share
				+ " within " + Output::exact(t * 1e6, "us"));
			if (share == "100%") break;
		}
		field("", within);

		double mean_q {};
		for (std::size_t q {}; q < m_charge.size(); ++q)
			mean_q += q * m_charge[q] / tot;
		std::string charge {together("mean charge " + num(mean_q))};
		if (m_charge[0] > 0.0)
		{
			charge += " (" + together(Output::percent(m_charge[0] / tot)
				+ " as neutrals)") + ")";
		}
		field("", charge + ", " + together(num(mean_lifetime() * 1e6, "us")
			+ " after birth"));

		std::string impact {};
		if (m_scalars[dep_energy_weight] > 0.0)
			impact = num(mean_energy(), "eV");
		if (m_scalars[dep_angle_weight] > 0.0)
		{
			impact += (impact.empty() ? "" : ", ") + num(mean_angle(),
				"degrees") + " from the normal";
		}
		if (!impact.empty()) field("", impact + " on impact");

		// Atoms that landed in wall cells with no surface element can't
		// sputter, which says the surface misses part of the wall
		if (m_scalars[dep_unassigned] > 0.0)
		{
			field("", Output::percent(m_scalars[dep_unassigned] / tot)
				+ " into wall cells with no surface element");
		}
		if (m_scalars[dep_wall_face] > 0.0)
		{
			field("", Output::percent(m_scalars[dep_wall_face] / tot)
				+ " at wall faces", Output::Level::verbose);
		}

		const double prompt {prompt_total()};
		field("Prompt", num(prompt, "atoms/s") + of_source(prompt));
	}
	/**
	* Works out the energy and angle an impurity hits a wall element with,
	* for the self-sputtering yield.
	*
	* With the sheath field in the push (phi_wall = 0 here), the particle
	* has already been accelerated through the sheath, so both come from
	* its velocity. Without it, an ion of charge q still falls through the
	* sheath before it hits, gaining q phi_wall, the same assumption as for
	* the D+ ions of the source. That energy is added to its motion along
	* the normal, v_n' = sqrt(v_n^2 + 2 q e phi_wall / m), since the
	* sheath's field is along the normal, and the angle is from there. A
	* particle moving away from the wall when it was absorbed (possible
	* when the staircase's face and the element's normal differ) is taken
	* to hit it with its speed along the normal.
	*
	* @param v Cartesian velocity (m/s).
	* @param mass Mass (kg).
	* @param n The element's unit normal, into the plasma.
	* @param q Charge.
	* @param phi_wall Sheath drop to add (V), 0 with the sheath field on.
	* @return Impact energy (eV) and angle from the normal (degrees).
	*/
	SelfImpact self_impact(const std::array<double, 3>& v, const double mass,
		const std::array<double, 3>& n, const int q, const double phi_wall)
	{
		return self_impact(v.data(), mass, n.data(), q, phi_wall);
	}

	// roulette is in sputtering_hd.h, shared with the GPU

	/**
	* Sets up self-sputtering off the source's surface elements.
	*
	* The table has to be for the impurity on the wall material: its
	* projectile the impurity (atomic number imp_atom_num, mass within 5%
	* of imp_mass_amu) and its target the D+ table's. The largest fraction
	* of its energy the impurity can give a wall atom in one collision is
	* Lambda = 4 m1 m2 / (m1 + m2)^2, 1 for W on W. Roulette is played
	* below sput_self_min_weight times the source particles' weight,
	* source_rate / imp_num.
	*
	* It's made when sput_self or sput_reflect is on. Self-sputtering is on
	* unless sput_reflect is on without sput_self, when the yield is taken
	* as 0 (so a SelfSource made only for self-sputtering needn't set
	* sput_self). With sput_reflect on the table has to have the
	* reflection (rustbca_yields.py --reflection), and the deposition
	* tallies it takes reflected atoms back off are set by
	* Deposition::set_self.
	*
	* @param source The sputtered source: its elements, their plasma cells,
	*        and the sheath drop in front of them. It has to outlive this
	*        object.
	* @param table Yield table of the impurity on the wall material.
	* @param opts Options (imp_atom_num, imp_mass_amu, imp_num, sput_self,
	*        sput_self_min_weight, sput_self_max_gen, sput_reflect,
	*        sput_reflect_max).
	* @param sheath_on Whether the push has the sheath field. If not, an
	*        ion's impact energy gets the sheath drop added (self_impact).
	*/
	SelfSource::SelfSource(const Source& source, const YieldTable& table,
		const Options::Options& opts, const bool sheath_on)
		: m_table {table},
		m_source {&source},
		m_sheath_on {sheath_on},
		m_imp_mass_kg {opts.imp_mass_amu() * Constants::amu_to_kg},
		m_max_gen {opts.sput_self_max_gen()},
		m_self_on {opts.sput_reflect() != "on" || opts.sput_self() == "on"},
		m_reflect_on {opts.sput_reflect() == "on"},
		m_max_reflect {opts.sput_reflect_max()},
		m_self(source.size(), 0.0),
		m_reflected(source.size(), 0.0),
		m_gen_weight(opts.sput_self_max_gen() + 1, 0.0),
		m_gen_landed(opts.sput_self_max_gen() + 1, 0.0),
		m_refl_weight(opts.sput_reflect() == "on"
			? opts.sput_reflect_max() + 1 : 0, 0.0),
		m_refl_landed(m_refl_weight.size(), 0.0)
	{
		if (std::lround(table.projectile_Z()) != opts.imp_atom_num())
		{
			Errors::fatal_error("The self-sputtering table "
				+ table.path() + " is for a projectile of atomic number "
				+ std::to_string(table.projectile_Z()) + ", but the impurity "
				"(imp_atom_num) is " + std::to_string(opts.imp_atom_num())
				+ ".");
		}
		if (std::abs(table.projectile_mass_amu() / opts.imp_mass_amu() - 1.0)
			> 0.05)
		{
			Errors::fatal_error("The projectile mass in the self-sputtering "
				"table " + table.path() + " (" + std::to_string(
				table.projectile_mass_amu()) + " amu) is more than 5% off "
				"the impurity's (imp_mass_amu, " + std::to_string(
				opts.imp_mass_amu()) + " amu).");
		}
		if (std::lround(table.target_Z()) != std::lround(
			source.table().target_Z()))
		{
			Errors::fatal_error("The self-sputtering table " + table.path()
				+ " is for a target of atomic number " + std::to_string(
				table.target_Z()) + ", but the sputtering table "
				+ source.table().path() + " is for " + std::to_string(
				source.table().target_Z()) + ". They need the same wall.");
		}

		if (m_reflect_on && !table.has_reflection())
		{
			Errors::fatal_error("sput_reflect = \"on\" needs the reflection "
				"of the impurity in " + table.path() + " (sput_self_table_file), "
				"which it doesn't have. Make the table with "
				"python/rustbca_yields.py --reflection.");
		}

		const double m1 {table.projectile_mass_amu()};
		const double m2 {table.target_mass_amu()};
		m_lambda = 4.0 * m1 * m2 / ((m1 + m2) * (m1 + m2));
		m_min_weight = opts.sput_self_min_weight() * source.source_rate()
			/ opts.imp_num();
		m_phi_sign = source.phi_sign();
	}

	/**
	* What a particle that landed on element e does next: carries on as a
	* reflected atom or one of the atoms it sputtered, or ends.
	*
	* 1. Its impact energy and angle (self_impact), with the sheath drop
	*    added if the push has no sheath field, from the element's plasma
	*    cell at the particle's frame.
	* 2. The yield Y and the reflection coefficient R_N at those from the
	*    table (Y = 0 with self-sputtering off, R_N = 0 with reflection
	*    off), Y times the element's coverage, the share of it made of
	*    the impurity (sput_wall_regions; 1 without wall regions). The
	*    self-sputtered rate off the element goes up by w Y and
	*    the reflected rate by w R_N, their expected values. What's
	*    reflected doesn't stick, so w R_N is taken back off the
	*    element's redeposited rate, and its prompt rate if the particle
	*    came back promptly (the deposition tallies added all of w).
	* 3. Its new weight w (R_N + Y), through roulette (roulette). It
	*    carries on as a reflected atom with probability R_N / (R_N + Y),
	*    and as a sputtered one otherwise, so both expected rates are
	*    kept.
	* 4. If it carries on, it's a neutral atom at the place it hit, moved
	*    a thousandth of a cell back into the element's plasma cell.
	*    - A sputtered atom has a Thompson energy cut off at Lambda E
	*      (sample_thompson) and a cosine direction about the element's
	*      normal (cosine_direction), as for the D+ source, and is one
	*      generation further on. If that would be generation
	*      sput_self_max_gen + 1, it ends instead and avalanche is set:
	*      the chain should have ended long before (see
	*      SelfSource::print_summary).
	*    - A reflected atom is one of the table's (sample_reflected): its
	*      energy that atom's share of the impact energy, its direction
	*      from that atom's angle from the normal and azimuth about it,
	*      measured from the impact velocity's part along the wall
	*      (reflected_direction). Its generation stays the same and its
	*      reflection count goes up by one; past sput_reflect_max it ends
	*      instead and reflect_limit is set.
	*
	* Called from inside OpenMP loops, so the adds are atomic.
	*
	* @param e Index of the element it landed on.
	* @param frame Its background frame (Slots::Slots::tidx).
	* @param pos Its computational position (x, y, z) when absorbed, z
	*        already wrapped into its zone if periodic.
	* @param impact Its velocity and mass.
	* @param q Its charge.
	* @param weight Its weight (atoms/s).
	* @param generation How many times it was self-sputtered before.
	* @param rng Random number generator of the calling thread.
	* @param reflections How many times it was reflected before.
	* @param pt Its time since birth (s).
	* @param prompt_by Its prompt window (Slots::prompt_by), below 0 for
	*        none.
	* @return What it does next.
	*/
	Rebirth SelfSource::rebirth(const std::size_t e, const int frame,
		const std::array<double, 3>& pos, const Impact& impact, const int q,
		const double weight, const int generation, pcg32& rng,
		const int reflections, const double pt, const double prompt_by)
	{
		return Sputtering::rebirth(view(), e, frame, pos.data(),
			impact.v.data(), impact.mass, q, weight, generation,
			reflections, pt, prompt_by, rng, OmpAdd {});
	}

	/**
	* Sets the deposition tallies that reflection takes reflected atoms
	* back off (Deposition::set_self calls it). With reflection on, it has
	* to be set before rebirth is called.
	*
	* @param deposition The tallies. They have to outlive this object.
	*/
	void SelfSource::set_deposition(Deposition* deposition)
		{m_deposition = deposition;}

	/**
	* Self-sputtering as flat arrays, pointing into this object's and the
	* source's own data, for the routine shared with the GPU (rebirth in
	* sputtering_hd.h).
	*
	* @return The view.
	*/
	SelfView SelfSource::view()
	{
		const SourceView src {m_source->view()};
		SelfView v {};
		v.el = src.el;
		v.cell_bounds = src.cell_bounds;
		v.phi_wall = m_source->phi_wall().data();
		v.nframes = m_source->nframes();
		v.coverage = m_source->surface().coverage().data();
		v.table = m_table.view();
		v.energy_max = m_table.energy_max();
		v.lambda = m_lambda;
		v.imp_mass_kg = m_imp_mass_kg;
		v.phi_sign = m_phi_sign;
		v.min_weight = m_min_weight;
		v.max_gen = m_max_gen;
		v.sheath_on = m_sheath_on;
		v.self_on = m_self_on;
		v.reflect_on = m_reflect_on;
		v.max_reflect = m_max_reflect;
		v.reflected = m_reflected.data();
		if (m_reflect_on)
		{
			if (m_deposition == nullptr)
			{
				Errors::fatal_error("Reflection needs the deposition "
					"tallies (Deposition::set_self) before particles land.");
			}
			const DepositionView d {m_deposition->view()};
			v.redeposited = d.redeposited;
			v.prompt = d.prompt;
		}
		v.self = m_self.data();
		v.gen_weight = m_gen_weight.data();
		v.gen_landed = m_gen_landed.data();
		v.refl_weight = m_refl_weight.data();
		v.refl_landed = m_refl_landed.data();
		v.scalars = m_scalars.data();
		return v;
	}

	/**
	* Adds up the tallies of every MPI rank onto one of them. Must be
	* called by every rank. The other ranks' tallies are left as they were.
	*
	* @param root Rank to add them up on.
	*/
	void SelfSource::reduce(const int root)
	{
		int rank {};
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
		auto sum = [&](std::vector<double>& v)
		{
			std::vector<double> total(v.size(), 0.0);
			MPI_Reduce(v.data(), total.data(), static_cast<int>(v.size()),
				MPI_DOUBLE, MPI_SUM, root, MPI_COMM_WORLD);
			if (rank == root) v = total;
		};
		sum(m_self);
		sum(m_reflected);
		sum(m_gen_weight);
		sum(m_gen_landed);
		sum(m_refl_weight);
		sum(m_refl_landed);
		std::vector<double> scalars(m_scalars.begin(), m_scalars.end());
		sum(scalars);
		if (rank != root) return;
		std::copy(scalars.begin(), scalars.end(), m_scalars.begin());
	}

	/**
	* @name Accessors
	* The table, the roulette weight (atoms/s) and the generation limit;
	* the self-sputtered rate off each element and in total (sum of w Y
	* over the landings, atoms/s); the weight carried on into each
	* generation (index g, 1 to sput_self_max_gen; 0 is left for the
	* source) and the weight landing on elements from each generation
	* (0 to sput_self_max_gen); the rate landing on elements and the weight-averaged yield,
	* impact energy (eV) and angle (degrees) of those landings; the rate
	* ended by roulette (its expected weight, w Y); and how many landings
	* were below the threshold or past the table's highest energy.
	*/
	///@{
	const YieldTable& SelfSource::table() const {return m_table;}
	double SelfSource::min_weight() const {return m_min_weight;}
	int SelfSource::max_gen() const {return m_max_gen;}
	const std::vector<double>& SelfSource::self_sputtered() const
		{return m_self;}
	const std::vector<double>& SelfSource::generation_weight() const
		{return m_gen_weight;}
	const std::vector<double>& SelfSource::generation_landed() const
		{return m_gen_landed;}
	double SelfSource::self_total() const
		{return m_scalars[Sputtering::self_total];}
	double SelfSource::landed() const {return m_scalars[self_landed];}
	double SelfSource::mean_yield() const
	{
		return landed() > 0.0 ? m_scalars[Sputtering::self_total] / landed()
			: 0.0;
	}
	double SelfSource::mean_energy() const
	{
		return landed() > 0.0 ? m_scalars[self_energy_sum] / landed() : 0.0;
	}
	double SelfSource::mean_angle() const
	{
		return landed() > 0.0 ? m_scalars[self_angle_sum] / landed() : 0.0;
	}
	double SelfSource::roulette_lost() const
		{return m_scalars[self_roulette_lost];}
	long long SelfSource::num_below_threshold() const
		{return std::llround(m_scalars[self_num_below]);}
	long long SelfSource::num_above_table() const
		{return std::llround(m_scalars[self_num_above]);}
	///@}

	/**
	* @name Reflection accessors
	* Whether self-sputtering and reflection are on, the reflection limit;
	* the reflected rate off each element and in total (sum of w R_N over
	* the landings, atoms/s); the weight carried on as atoms reflected k
	* times (index k, 1 to sput_reflect_max; 0 is left empty) and the
	* weight landing from atoms reflected k times (0 to sput_reflect_max),
	* both empty with reflection off, as the reflection count is what
	* generation_weight and generation_landed are to the generation; the
	* weight-averaged R_N of the landings; and
	* the weight carried on as reflected atoms, with its weight-averaged
	* energy (eV) and angle from the normal (degrees) as they leave.
	*/
	///@{
	bool SelfSource::self_on() const {return m_self_on;}
	bool SelfSource::reflect_on() const {return m_reflect_on;}
	int SelfSource::max_reflect() const {return m_max_reflect;}
	const std::vector<double>& SelfSource::reflected() const
		{return m_reflected;}
	const std::vector<double>& SelfSource::reflection_weight() const
		{return m_refl_weight;}
	const std::vector<double>& SelfSource::reflection_landed() const
		{return m_refl_landed;}
	double SelfSource::reflected_total() const
		{return m_scalars[refl_total];}
	double SelfSource::mean_reflection() const
		{return landed() > 0.0 ? m_scalars[refl_total] / landed() : 0.0;}
	double SelfSource::reflected_carried() const
		{return m_scalars[refl_carried];}
	double SelfSource::reflected_mean_energy() const
	{
		return reflected_carried() > 0.0 ? m_scalars[refl_energy_sum]
			/ reflected_carried() : 0.0;
	}
	double SelfSource::reflected_mean_angle() const
	{
		return reflected_carried() > 0.0 ? m_scalars[refl_angle_sum]
			/ reflected_carried() : 0.0;
	}
	///@}

	/**
	* The self-sputtering multiplication measured along the chains: the
	* weight carried into generations 2 and up over that into 1 and up.
	* If every generation comes back and sputters the same way, the weight
	* in generation g is S M^g and this is M. It doesn't need the source
	* rate, so it also works on one rank mid-run (for the avalanche
	* message).
	*
	* @return The multiplication, 0 if nothing was self-sputtered.
	*/
	double SelfSource::chain_multiplication() const
	{
		return Sputtering::chain_multiplication(m_gen_weight);
	}

	/**
	* The multiplication along the chains from the weight carried into
	* each generation (see SelfSource::chain_multiplication).
	*
	* @param gen_weight Weight carried into each generation, 0 to
	*        sput_self_max_gen.
	* @return The multiplication, 0 if nothing was self-sputtered.
	*/
	double chain_multiplication(const std::vector<double>& gen_weight)
	{
		double from1 {};
		for (std::size_t g {1}; g < gen_weight.size(); ++g)
			from1 += gen_weight[g];
		if (!(from1 > 0.0)) return 0.0;
		return (from1 - gen_weight[1]) / from1;
	}

	/**
	* Prints the self-sputtered rate and the multiplication, the reflected
	* rate with the mean reflection coefficient and the reflected atoms'
	* mean energy and angle, and the mean yield, energy and angle of the
	* impurities landing on the wall, as fields of the Results section.
	*
	* The multiplication M (the self-sputtered atoms per atom sputtered,
	* from any source, that are followed) is T / (S + T), with S the D+
	* source and T the self-sputtered rate, since T = S M / (1 - M) for a
	* chain that sputters the same way each generation. It is printed with
	* the chain estimate (chain_multiplication).
	*
	* @param source_rate The D+ sputtered source (atoms/s).
	*/
	void SelfSource::print_summary(const double source_rate) const
	{
		using Output::field;
		using Output::num;
		using Output::together;
		const double total {self_total()};
		if (m_self_on)
		{
			std::string text {num(total, "atoms/s")};
			if (source_rate > 0.0)
			{
				text += ", " + together(num(total / source_rate)
					+ " times the D+ source");
			}
			field("Self-sputter", text);
			if (source_rate > 0.0)
			{
				field("", together("multiplication " + num(total
					/ (source_rate + total))) + " (" + together(num(
					chain_multiplication()) + " along the chains") + ")");
			}
		}
		if (m_reflect_on)
		{
			field("Reflection", num(reflected_total(), "atoms/s") + ", "
				+ together("mean coefficient " + num(mean_reflection())));
			field("", together("carried on " + num(reflected_carried(),
				"atoms/s")) + ", leaving at " + num(reflected_mean_energy(),
				"eV") + " and " + num(reflected_mean_angle(), "degrees")
				+ " from the normal");
		}
		// The impact energy and angle are the redeposited atoms' (in the
		// Redeposition field) unless the sheath drop is added here
		field("Landing", num(landed(), "atoms/s") + " on elements, "
			+ together("mean yield " + num(mean_yield())));
		field("", num(mean_energy(), "eV") + ", " + num(mean_angle(),
			"degrees") + " from the normal on impact" + (m_sheath_on ? ""
			: " (with the sheath drop added)"), m_sheath_on
			? Output::Level::verbose : Output::Level::normal);

		double carried {};
		int deepest {};
		for (std::size_t g {1}; g < m_gen_weight.size(); ++g)
		{
			carried += m_gen_weight[g];
			if (m_gen_weight[g] > 0.0) deepest = static_cast<int>(g);
		}
		field("Chains", num(carried, "atoms/s") + " carried on, "
			+ together("to generation " + std::to_string(deepest)));
		if (roulette_lost() > 0.0)
			field("", num(roulette_lost(), "atoms/s") + " ended by roulette");

		if (num_above_table() > 0)
		{
			Output::warn(Output::count(num_above_table()) + " landings were "
				"past the self-sputtering table's highest energy ("
				+ num(m_table.energy_max(), "eV") + "), where the yield "
				"there was used.");
		}
	}

	// -----------------------------------------------------------------
	// Copies for the GPU
	// -----------------------------------------------------------------

#ifdef USE_CUDA
	namespace
	{
		/// Copies n values to the current GPU, nullptr for none
		template <typename T>
		T* copy_to_gpu(const T* src, const std::size_t n, const char* name)
		{
			if (n == 0 || src == nullptr) return nullptr;
			T* dst {};
			Errors::check_cuda(cudaMalloc(&dst, n * sizeof(T)), name);
			Errors::check_cuda(cudaMemcpy(dst, src, n * sizeof(T),
				cudaMemcpyHostToDevice), name);
			return dst;
		}

		/// n zeros on the current GPU, nullptr for none
		double* zeros_on_gpu(const std::size_t n, const char* name)
		{
			if (n == 0) return nullptr;
			double* dst {};
			Errors::check_cuda(cudaMalloc(&dst, n * sizeof(double)), name);
			Errors::check_cuda(cudaMemset(dst, 0, n * sizeof(double)), name);
			return dst;
		}

		/// Copies n values from a GPU (zeros for none)
		std::vector<double> copy_from_gpu(const double* src,
			const std::size_t n, const char* name)
		{
			std::vector<double> out(n, 0.0);
			if (n == 0 || src == nullptr) return out;
			Errors::check_cuda(cudaMemcpy(out.data(), src, n * sizeof(double),
				cudaMemcpyDeviceToHost), name);
			return out;
		}

		/// Frees a device array a view points to (views hold const
		/// pointers, but these were allocated by copy_to_gpu)
		template <typename T>
		void free_gpu(T*& p)
		{
			cudaFree(const_cast<std::remove_const_t<T>*>(p));
			p = nullptr;
		}
	}

	/**
	* Copies surface elements to the current GPU (the sources, the
	* deposition, self-sputtering and the sheath each hold a copy).
	*
	* @param h The elements on the host.
	* @return The copy, to free with free_elements.
	*/
	ElementsView elements_to_gpu(const ElementsView& h)
	{
		ElementsView d {};
		d.n = h.n;
		d.zone = copy_to_gpu(h.zone, h.n, "elements");
		d.i = copy_to_gpu(h.i, h.n, "elements");
		d.j = copy_to_gpu(h.j, h.n, "elements");
		d.k = copy_to_gpu(h.k, h.n, "elements");
		d.face = copy_to_gpu(h.face, h.n, "elements");
		d.n_R = copy_to_gpu(h.n_R, h.n, "elements");
		d.n_Z = copy_to_gpu(h.n_Z, h.n, "elements");
		d.phi_min = copy_to_gpu(h.phi_min, h.n, "elements");
		d.phi_max = copy_to_gpu(h.phi_max, h.n, "elements");
		d.cartesian = copy_to_gpu(h.cartesian, h.n, "elements");
		d.curvilinear = copy_to_gpu(h.curvilinear, h.n, "elements");
		d.n_phi = copy_to_gpu(h.n_phi, h.n, "elements");
		d.frame_phi = copy_to_gpu(h.frame_phi, n_frame_phi * h.n,
			"elements");
		d.frame_c = copy_to_gpu(h.frame_c, n_frame_c * h.n, "elements");
		return d;
	}

	/// Frees elements copied by elements_to_gpu
	void free_elements(ElementsView& d)
	{
		free_gpu(d.zone);
		free_gpu(d.i);
		free_gpu(d.j);
		free_gpu(d.k);
		free_gpu(d.face);
		free_gpu(d.n_R);
		free_gpu(d.n_Z);
		free_gpu(d.phi_min);
		free_gpu(d.phi_max);
		free_gpu(d.cartesian);
		free_gpu(d.curvilinear);
		free_gpu(d.n_phi);
		free_gpu(d.frame_phi);
		free_gpu(d.frame_c);
		d.n = 0;
	}
#endif

	/**
	* Copies the source to a GPU, for starting sputtered atoms there with
	* the same routine as the CPU (sample_birth in sputtering_hd.h).
	*
	* @param device_id GPU to copy to.
	* @param imp_num Number of particles, so each stands for
	*        source_rate / imp_num atoms/s, as on the CPU.
	* @return The copy, to free with free_source. Without CUDA, an empty
	*         one.
	*/
	SourceDevice Source::to_device(const int device_id, const int imp_num)
		const
	{
		SourceDevice out {};
#ifdef USE_CUDA
		if (m_cdf.empty() || !(m_cdf.back() > 0.0))
		{
			Errors::fatal_error("Can't start sputtered atoms, since nothing "
				"is sputtered (the source is 0 everywhere).");
		}
		Errors::check_cuda(cudaSetDevice(device_id), "Source::to_device");
		const SourceView h {view()};
		SourceView& d {out.view};
		d = h;
		d.el = elements_to_gpu(h.el);
		d.table.log_energy = copy_to_gpu(h.table.log_energy,
			h.table.n_energy, "yield table");
		d.table.angle = copy_to_gpu(h.table.angle, h.table.n_angle,
			"yield table");
		d.table.yield = copy_to_gpu(h.table.yield, static_cast<std::size_t>(
			h.table.n_energy) * h.table.n_angle, "yield table");
		d.quad.x = copy_to_gpu(h.quad.x, h.quad.n, "quadrature");
		d.quad.w = copy_to_gpu(h.quad.w, h.quad.n, "quadrature");
		d.cdf = copy_to_gpu(h.cdf, h.n_idx, "source cdf");
		d.frame_lo = copy_to_gpu(h.frame_lo, m_frame_lo.size(), "frames");
		d.frame_hi = copy_to_gpu(h.frame_hi, m_frame_hi.size(), "frames");
		d.cell_bounds = copy_to_gpu(h.cell_bounds, n_cell_bounds * h.el.n,
			"cell bounds");
		d.e_sheath = copy_to_gpu(h.e_sheath, h.n_idx, "source");
		d.ti = copy_to_gpu(h.ti, h.n_idx, "source");
		d.te = copy_to_gpu(h.te, h.n_idx, "source");
		d.energy = copy_to_gpu(h.energy, h.n_idx, "source");
		d.impact_angle = copy_to_gpu(h.impact_angle, h.n_idx, "source");
		d.point = copy_to_gpu(h.point, h.n_idx, "source");
		d.sample_offset = copy_to_gpu(h.sample_offset,
			m_sample_offset.size(), "impact samples");
		d.sample_energy = copy_to_gpu(h.sample_energy,
			m_sample_energy.size(), "impact samples");
		d.sample_angle = copy_to_gpu(h.sample_angle,
			m_sample_angle.size(), "impact samples");
		d.sample_weight = copy_to_gpu(h.sample_weight,
			m_sample_weight.size(), "impact samples");

		// Impurity projectiles: their flattened tables and the channels.
		// With the background ions alone sample_birth doesn't read them,
		// so nothing is copied and the view's host pointers aren't kept.
		d.proj = {};
		d.chan_offset = nullptr;
		d.chan_proj = nullptr;
		d.chan_charge = nullptr;
		d.chan_point = nullptr;
		d.chan_weight = nullptr;
		if (h.n_proj > 1)
		{
			const FlatTables& f {m_flat_tables};
			const std::size_t np {f.n_energy.size()};
			d.proj.n_energy = copy_to_gpu(h.proj.n_energy, np, "projectiles");
			d.proj.n_angle = copy_to_gpu(h.proj.n_angle, np, "projectiles");
			d.proj.e_off = copy_to_gpu(h.proj.e_off, np, "projectiles");
			d.proj.a_off = copy_to_gpu(h.proj.a_off, np, "projectiles");
			d.proj.y_off = copy_to_gpu(h.proj.y_off, np, "projectiles");
			d.proj.log_energy = copy_to_gpu(h.proj.log_energy,
				f.log_energy.size(), "projectiles");
			d.proj.angle = copy_to_gpu(h.proj.angle, f.angle.size(),
				"projectiles");
			d.proj.yield = copy_to_gpu(h.proj.yield, f.yield.size(),
				"projectiles");
			d.proj.energy_min = copy_to_gpu(h.proj.energy_min, np,
				"projectiles");
			d.proj.target_Es = copy_to_gpu(h.proj.target_Es, np,
				"projectiles");
			d.proj.lambda = copy_to_gpu(h.proj.lambda, np, "projectiles");
			d.chan_offset = copy_to_gpu(h.chan_offset, m_chan_offset.size(),
				"channels");
			d.chan_proj = copy_to_gpu(h.chan_proj, m_chan_proj.size(),
				"channels");
			d.chan_charge = copy_to_gpu(h.chan_charge, m_chan_charge.size(),
				"channels");
			d.chan_point = copy_to_gpu(h.chan_point, m_chan_point.size(),
				"channels");
			d.chan_weight = copy_to_gpu(h.chan_weight, m_chan_weight.size(),
				"channels");
		}
		out.device_id = device_id;
		out.weight = m_source_rate / imp_num;
#else
		(void)device_id;
		(void)imp_num;
#endif
		return out;
	}

	/**
	* Frees a source copied to a GPU (Source::to_device).
	*
	* @param source_d The copy. Left empty.
	*/
	void free_source(SourceDevice& source_d)
	{
#ifdef USE_CUDA
		if (source_d.device_id < 0) return;
		cudaSetDevice(source_d.device_id);
		SourceView& d {source_d.view};
		free_elements(d.el);
		free_gpu(d.table.log_energy);
		free_gpu(d.table.angle);
		free_gpu(d.table.yield);
		free_gpu(d.quad.x);
		free_gpu(d.quad.w);
		free_gpu(d.cdf);
		free_gpu(d.frame_lo);
		free_gpu(d.frame_hi);
		free_gpu(d.cell_bounds);
		free_gpu(d.e_sheath);
		free_gpu(d.ti);
		free_gpu(d.te);
		free_gpu(d.energy);
		free_gpu(d.impact_angle);
		free_gpu(d.point);
		free_gpu(d.sample_offset);
		free_gpu(d.sample_energy);
		free_gpu(d.sample_angle);
		free_gpu(d.sample_weight);
		free_gpu(d.proj.n_energy);
		free_gpu(d.proj.n_angle);
		free_gpu(d.proj.e_off);
		free_gpu(d.proj.a_off);
		free_gpu(d.proj.y_off);
		free_gpu(d.proj.log_energy);
		free_gpu(d.proj.angle);
		free_gpu(d.proj.yield);
		free_gpu(d.proj.energy_min);
		free_gpu(d.proj.target_Es);
		free_gpu(d.proj.lambda);
		free_gpu(d.chan_offset);
		free_gpu(d.chan_proj);
		free_gpu(d.chan_charge);
		free_gpu(d.chan_point);
		free_gpu(d.chan_weight);
#endif
		source_d = {};
	}

	/**
	* Makes empty tallies on a GPU with this object's lookups and bins, for
	* the boundary kernel to add landings to with the same routines as the
	* CPU (add_at_wall_face and add_into_wall_cell in sputtering_hd.h).
	*
	* @param device_id GPU to put them on.
	* @return The tallies, to add back with add_from_device and free with
	*         free_deposition. Without CUDA, an empty one.
	*/
	DepositionDevice Deposition::to_device(const int device_id)
	{
		DepositionDevice out {};
#ifdef USE_CUDA
		Errors::check_cuda(cudaSetDevice(device_id), "Deposition::to_device");
		const DepositionView h {view()};
		DepositionView& d {out.view};
		d = h;
		d.el = elements_to_gpu(h.el);
		d.wall_cell_keys = copy_to_gpu(h.wall_cell_keys, h.n_wall_cells,
			"wall cells");
		d.wall_cell_start = copy_to_gpu(h.wall_cell_start,
			m_wall_cell_start.size(), "wall cells");
		d.wall_cell_elems = copy_to_gpu(h.wall_cell_elems,
			m_wall_cell_elems.size(), "wall cells");
		d.wall_face_keys = copy_to_gpu(h.wall_face_keys, h.n_wall_faces,
			"wall faces");
		d.wall_face_elems = copy_to_gpu(h.wall_face_elems, h.n_wall_faces,
			"wall faces");
		d.lifetime_edges = copy_to_gpu(h.lifetime_edges,
			static_cast<std::size_t>(h.n_lifetime) + 1, "lifetime bins");
		d.energy_edges = copy_to_gpu(h.energy_edges,
			static_cast<std::size_t>(h.n_energy) + 1, "energy bins");
		d.redeposited = zeros_on_gpu(m_redeposited.size(), "deposition");
		d.prompt = zeros_on_gpu(m_prompt.size(), "deposition");
		d.element_energy = zeros_on_gpu(m_element_energy.size(),
			"deposition");
		d.lifetime = zeros_on_gpu(m_lifetime.size(), "deposition");
		d.charge = zeros_on_gpu(m_charge.size(), "deposition");
		d.prompt_charge = zeros_on_gpu(m_prompt_charge.size(), "deposition");
		d.energy = zeros_on_gpu(m_energy.size(), "deposition");
		d.angle = zeros_on_gpu(m_angle.size(), "deposition");
		d.scalars = zeros_on_gpu(num_dep_scalars, "deposition");
		out.device_id = device_id;
#else
		(void)device_id;
#endif
		return out;
	}

	/**
	* Adds a GPU's tallies (Deposition::to_device, added to by the
	* boundary kernel) to these. Blocks until the GPU's kernels are done.
	*
	* @param dep_d The GPU's tallies.
	*/
	void Deposition::add_from_device(const DepositionDevice& dep_d)
	{
#ifdef USE_CUDA
		if (dep_d.device_id < 0) return;
		Errors::check_cuda(cudaSetDevice(dep_d.device_id),
			"Deposition::add_from_device");
		const DepositionView& d {dep_d.view};
		auto from = [](const double* p, const std::size_t n)
			{return copy_from_gpu(p, n, "Deposition::add_from_device");};
		std::vector<double> redeposited {from(d.redeposited,
			m_redeposited.size())};
		std::vector<double> prompt {from(d.prompt, m_prompt.size())};
		std::vector<double> element_energy {from(d.element_energy,
			m_element_energy.size())};
		std::vector<double> lifetime {from(d.lifetime, m_lifetime.size())};
		std::vector<double> charge {from(d.charge, m_charge.size())};
		std::vector<double> prompt_charge {from(d.prompt_charge,
			m_prompt_charge.size())};
		std::vector<double> energy {from(d.energy, m_energy.size())};
		std::vector<double> angle {from(d.angle, m_angle.size())};
		std::vector<double> scalars {from(d.scalars, num_dep_scalars)};
		DepositionView h {};
		h.redeposited = redeposited.data();
		h.prompt = prompt.data();
		h.element_energy = element_energy.data();
		h.lifetime = lifetime.data();
		h.charge = charge.data();
		h.prompt_charge = prompt_charge.data();
		h.energy = energy.data();
		h.angle = angle.data();
		h.scalars = scalars.data();
		add_tallies(h);
#else
		(void)dep_d;
#endif
	}

	/**
	* Frees tallies on a GPU (Deposition::to_device).
	*
	* @param dep_d The tallies. Left empty.
	*/
	void free_deposition(DepositionDevice& dep_d)
	{
#ifdef USE_CUDA
		if (dep_d.device_id < 0) return;
		cudaSetDevice(dep_d.device_id);
		DepositionView& d {dep_d.view};
		free_elements(d.el);
		free_gpu(d.wall_cell_keys);
		free_gpu(d.wall_cell_start);
		free_gpu(d.wall_cell_elems);
		free_gpu(d.wall_face_keys);
		free_gpu(d.wall_face_elems);
		free_gpu(d.lifetime_edges);
		free_gpu(d.energy_edges);
		free_gpu(d.redeposited);
		free_gpu(d.prompt);
		free_gpu(d.element_energy);
		free_gpu(d.lifetime);
		free_gpu(d.charge);
		free_gpu(d.prompt_charge);
		free_gpu(d.energy);
		free_gpu(d.angle);
		free_gpu(d.scalars);
#endif
		dep_d = {};
	}

	/**
	* Copies self-sputtering and reflection to a GPU, with empty tallies,
	* for the boundary kernel to use the same routine as the CPU (rebirth
	* in sputtering_hd.h). With reflection on, the table's reflection is
	* copied too, and the view takes reflected atoms back off that GPU's
	* deposition tallies, as the host's does off the host's.
	*
	* @param device_id GPU to put it on.
	* @param dep_d The deposition tallies on that GPU
	*        (Deposition::to_device). Needed with reflection on.
	* @return The copy, to add back with add_from_device and free with
	*         free_self. Without CUDA, an empty one.
	*/
	SelfDevice SelfSource::to_device(const int device_id,
		const DepositionDevice* dep_d)
	{
		SelfDevice out {};
#ifdef USE_CUDA
		if (m_reflect_on && (dep_d == nullptr || dep_d->device_id
			!= device_id))
		{
			Errors::fatal_error("Reflection on the GPU needs that GPU's "
				"deposition tallies (Deposition::to_device), which it takes "
				"reflected atoms back off.");
		}
		Errors::check_cuda(cudaSetDevice(device_id),
			"SelfSource::to_device");
		// Only the lookups and settings are copied; the tallies start at 0
		const SelfView h {view()};
		const std::size_t n_elem {h.el.n};
		SelfView& d {out.view};
		d = h;
		d.el = elements_to_gpu(h.el);
		d.cell_bounds = copy_to_gpu(h.cell_bounds, n_cell_bounds * n_elem,
			"self-sputtering");
		d.phi_wall = copy_to_gpu(h.phi_wall, m_source->phi_wall().size(),
			"self-sputtering");
		d.coverage = copy_to_gpu(h.coverage, n_elem, "self-sputtering");
		d.table.log_energy = copy_to_gpu(h.table.log_energy,
			h.table.n_energy, "self-sputtering table");
		d.table.angle = copy_to_gpu(h.table.angle, h.table.n_angle,
			"self-sputtering table");
		d.table.yield = copy_to_gpu(h.table.yield, static_cast<std::size_t>(
			h.table.n_energy) * h.table.n_angle, "self-sputtering table");
		// The reflection, only with it on (the view's are host pointers
		// otherwise, which the GPU mustn't see)
		const std::size_t points {static_cast<std::size_t>(h.table.n_energy)
			* h.table.n_angle};
		d.table.reflection = nullptr;
		d.table.num_reflected = nullptr;
		d.table.reflected = nullptr;
		d.reflected = nullptr;
		d.redeposited = nullptr;
		d.prompt = nullptr;
		if (m_reflect_on)
		{
			d.table.reflection = copy_to_gpu(h.table.reflection, points,
				"reflection table");
			d.table.num_reflected = copy_to_gpu(h.table.num_reflected,
				points, "reflection table");
			d.table.reflected = copy_to_gpu(h.table.reflected, points
				* static_cast<std::size_t>(h.table.n_reflected) * 3,
				"reflection table");
			d.reflected = zeros_on_gpu(m_reflected.size(), "reflection");
			d.redeposited = dep_d->view.redeposited;
			d.prompt = dep_d->view.prompt;
		}
		else
		{
			d.table.n_reflected = 0;
		}
		d.self = zeros_on_gpu(m_self.size(), "self-sputtering");
		d.gen_weight = zeros_on_gpu(m_gen_weight.size(), "self-sputtering");
		d.gen_landed = zeros_on_gpu(m_gen_landed.size(), "self-sputtering");
		d.refl_weight = zeros_on_gpu(m_refl_weight.size(), "reflection");
		d.refl_landed = zeros_on_gpu(m_refl_landed.size(), "reflection");
		d.scalars = zeros_on_gpu(num_self_scalars, "self-sputtering");
		Errors::check_cuda(cudaMalloc(&out.avalanche, sizeof(int)),
			"SelfSource::to_device");
		Errors::check_cuda(cudaMemset(out.avalanche, 0, sizeof(int)),
			"SelfSource::to_device");
		out.device_id = device_id;
#else
		(void)device_id;
#endif
		return out;
	}

	/**
	* Adds a GPU's tallies (SelfSource::to_device, added to by the boundary
	* kernel) to these. Blocks until the GPU's kernels are done.
	*
	* @param self_d The GPU's copy.
	*/
	void SelfSource::add_from_device(const SelfDevice& self_d)
	{
#ifdef USE_CUDA
		if (self_d.device_id < 0) return;
		Errors::check_cuda(cudaSetDevice(self_d.device_id),
			"SelfSource::add_from_device");
		const SelfView& d {self_d.view};
		auto add = [](std::vector<double>& to, const double* from)
		{
			const std::vector<double> v {copy_from_gpu(from, to.size(),
				"SelfSource::add_from_device")};
			for (std::size_t n {}; n < to.size(); ++n) to[n] += v[n];
		};
		add(m_self, d.self);
		if (d.reflected != nullptr) add(m_reflected, d.reflected);
		add(m_gen_weight, d.gen_weight);
		add(m_gen_landed, d.gen_landed);
		if (d.refl_weight != nullptr) add(m_refl_weight, d.refl_weight);
		if (d.refl_landed != nullptr) add(m_refl_landed, d.refl_landed);
		const std::vector<double> scalars {copy_from_gpu(d.scalars,
			num_self_scalars, "SelfSource::add_from_device")};
		for (std::size_t n {}; n < num_self_scalars; ++n)
			m_scalars[n] += scalars[n];
#else
		(void)self_d;
#endif
	}

	/**
	* Frees self-sputtering on a GPU (SelfSource::to_device).
	*
	* @param self_d The copy. Left empty.
	*/
	void free_self(SelfDevice& self_d)
	{
#ifdef USE_CUDA
		if (self_d.device_id < 0) return;
		cudaSetDevice(self_d.device_id);
		SelfView& d {self_d.view};
		free_elements(d.el);
		free_gpu(d.cell_bounds);
		free_gpu(d.phi_wall);
		free_gpu(d.coverage);
		free_gpu(d.table.log_energy);
		free_gpu(d.table.angle);
		free_gpu(d.table.yield);
		// Only allocated with reflection on (nullptr otherwise); the
		// redeposited and prompt pointers are the deposition's
		free_gpu(d.table.reflection);
		free_gpu(d.table.num_reflected);
		free_gpu(d.table.reflected);
		free_gpu(d.reflected);
		free_gpu(d.self);
		free_gpu(d.gen_weight);
		free_gpu(d.gen_landed);
		free_gpu(d.refl_weight);
		free_gpu(d.refl_landed);
		free_gpu(d.scalars);
		cudaFree(self_d.avalanche);
#endif
		self_d = {};
	}

	/**
	* The multiplication along the chains, mean yield and mean impact
	* energy of a GPU's self-sputtering so far, for the avalanche message.
	* Blocks until the GPU's kernels are done.
	*
	* @param self_d Self-sputtering on the GPU.
	* @return Those, as SelfSource's accessors would give them.
	*/
	SelfStats self_stats_from_device(const SelfDevice& self_d)
	{
		SelfStats out {};
#ifdef USE_CUDA
		if (self_d.device_id < 0) return out;
		Errors::check_cuda(cudaSetDevice(self_d.device_id),
			"Sputtering::self_stats_from_device");
		const SelfView& d {self_d.view};
		const std::vector<double> gen {copy_from_gpu(d.gen_weight,
			static_cast<std::size_t>(d.max_gen) + 1,
			"Sputtering::self_stats_from_device")};
		const std::vector<double> sc {copy_from_gpu(d.scalars,
			num_self_scalars, "Sputtering::self_stats_from_device")};
		out.chain_multiplication = chain_multiplication(gen);
		if (sc[self_landed] > 0.0)
		{
			out.mean_yield = sc[self_total] / sc[self_landed];
			out.mean_energy = sc[self_energy_sum] / sc[self_landed];
			out.mean_reflection = sc[refl_total] / sc[self_landed];
		}
#else
		(void)self_d;
#endif
		return out;
	}

	namespace
	{
		/// The boundary kernel's flags (SelfDevice::avalanche), 0 for none
		int self_flags(const SelfDevice& self_d)
		{
			int flag {};
#ifdef USE_CUDA
			if (self_d.device_id < 0 || self_d.avalanche == nullptr)
				return 0;
			Errors::check_cuda(cudaMemcpy(&flag, self_d.avalanche,
				sizeof(int), cudaMemcpyDeviceToHost),
				"Sputtering::self_flags");
#else
			(void)self_d;
#endif
			return flag;
		}
	}

	/**
	* Whether a chain on a GPU reached sput_self_max_gen (the boundary
	* kernel sets the flag). Read after each boundary step, as the CPU
	* checks after its own, so the run stops at the same point. Blocks
	* until the GPU's kernels are done.
	*
	* @param self_d Self-sputtering on the GPU.
	* @return True if there was an avalanche.
	*/
	bool avalanche_on_device(const SelfDevice& self_d)
		{return (self_flags(self_d) & self_avalanche) != 0;}

	/**
	* Whether a particle on a GPU was reflected sput_reflect_max times
	* (the boundary kernel sets the flag), read as avalanche_on_device is.
	*
	* @param self_d Self-sputtering and reflection on the GPU.
	* @return True if one was.
	*/
	bool reflect_limit_on_device(const SelfDevice& self_d)
		{return (self_flags(self_d) & self_reflect_limit) != 0;}
}
