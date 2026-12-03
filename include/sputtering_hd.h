#pragma once
/**
* @file sputtering_hd.h
*
* @brief Starting sputtered atoms and tallying where they land, shared by
*        the CPU and the GPU (see host_device.h).
*
* Sputtering::Source::sample_birth, Sputtering::Deposition's
* add_into_wall_cell and add_at_wall_face, and SelfSource::rebirth
* (sputtering.cpp) call these on views of their own data; the GPU calls
* them on device copies of the same data (SourceDevice, DepositionDevice,
* SelfDevice). So a GPU run starts atoms, tallies their landings and
* self-sputters the same way as a CPU run.
*
* Views hold plain pointers and sizes, never std::vector, so they can be
* copied to a kernel as they are. The tallies are added to with an adder
* given as a template parameter: the CPU's adds with omp atomic, the GPU's
* with atomicAdd. (An inline function containing an omp pragma would be
* compiled differently by nvcc and the host compiler, and the linker could
* keep either.)
*/

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "constants.h"
#include "host_device.h"
#include "pcg32.h"
#include "zones_hd.h"


namespace Sputtering
{
	/**
	* The surface elements as flat arrays, one value per element (see
	* SurfaceElement for what each is).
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
	};

	/**
	* Unit normal of an element into the plasma, in Cartesian (X, Y, Z),
	* at toroidal angle z (SurfaceElement::normal_xyz).
	*
	* @param el The elements.
	* @param e Index of the element.
	* @param z Toroidal angle (rad), unused on a Cartesian zone.
	* @param phi_sign Handedness of (R, phi, Z), +1 or -1.
	* @param[out] n The normal, 3 values.
	*/
	FLAN_HD inline void element_normal(const ElementsView& el,
		const std::size_t e, const double z, const double phi_sign, double* n)
	{
		if (el.cartesian[e])
		{
			n[0] = el.n_R[e];
			n[1] = el.n_Z[e];
			n[2] = 0.0;
			return;
		}
		n[0] = el.n_R[e] * std::cos(z);
		n[1] = el.n_R[e] * phi_sign * std::sin(z);
		n[2] = el.n_Z[e];
	}

	/**
	* Lower index of the interval of a grid that holds a value: one less
	* than the first grid value greater than it (std::upper_bound), held to
	* 0 to n - 2.
	*
	* @param grid Strictly increasing values, at least two.
	* @param n Number of values.
	* @param value Value to find.
	* @return Index i, with value between grid[i] and grid[i + 1] if it's
	*         inside the grid.
	*/
	FLAN_HD inline int lower_index(const double* grid, const int n,
		const double value)
	{
		int left {0};
		int right {n};
		while (left < right)
		{
			const int mid {(left + right) >> 1};
			if (grid[mid] <= value) left = mid + 1;
			else right = mid;
		}
		const int i {left - 1 > 0 ? left - 1 : 0};
		return i < n - 2 ? i : n - 2;
	}

	/**
	* A sputtering yield table as flat arrays (see YieldTable), with the
	* reflection of the projectile if the table has it (reflection is
	* nullptr if not).
	*
	* Double on the GPU too, though its arithmetic is float (gpu_real.h):
	* it's shared with the CPU and read once per birth or landing, so float
	* would save little; the reflected atoms are float already.
	*/
	struct YieldView
	{
		int n_energy {};				///< Number of energies
		int n_angle {};					///< Number of angles
		const double* log_energy {};	///< log10(energy [eV])
		const double* angle {};			///< Angle from the normal (deg)
		const double* yield {};			///< (energy, angle), row major
		double energy_min {};			///< Lowest energy (eV)
		double target_Es {};			///< Surface binding energy (eV)

		const double* reflection {};	///< R_N, (energy, angle), or
										///< nullptr without reflection
		int n_reflected {};				///< Reflected atoms stored per
										///< point at most (nR)
		const int* num_reflected {};	///< How many are stored per point
		const float* reflected {};		///< (energy, angle, nR, 3): E_r / E,
										///< cos of the angle from the
										///< normal, azimuth (deg)
	};

	/**
	* Where an energy and angle fall in a table's grid: the lower corner
	* (i, j) of the cell and the fractions fe and fa across it, linear in
	* log10(energy) and angle. below is set under the table's lowest
	* energy, where the yield and reflection are 0 (the table starts
	* below threshold). Above the highest energy the highest is used, and
	* the angle is held to the table's.
	*/
	struct Bilinear
	{
		bool below {};	///< Below the lowest energy
		int i {};		///< Energy index of the lower corner
		int j {};		///< Angle index of the lower corner
		double fe {};	///< Fraction across the cell in log10(energy)
		double fa {};	///< Fraction across the cell in angle
	};

	/**
	* Finds the cell of a table that an energy and angle fall in (see
	* Bilinear).
	*
	* @param y The table.
	* @param energy Energy of the projectile (eV).
	* @param angle Angle from the normal (degrees).
	* @return The cell and the fractions across it.
	*/
	FLAN_HD inline Bilinear bilinear_cell(const YieldView& y,
		const double energy, double angle)
	{
		Bilinear b {};
		if (!(energy >= y.energy_min))
		{
			b.below = true;
			return b;
		}

		const double log_energy {std::fmin(std::log10(energy),
			y.log_energy[y.n_energy - 1])};
		angle = std::fmin(std::fmax(angle, y.angle[0]),
			y.angle[y.n_angle - 1]);

		b.i = lower_index(y.log_energy, y.n_energy, log_energy);
		b.j = lower_index(y.angle, y.n_angle, angle);
		b.fe = (log_energy - y.log_energy[b.i])
			/ (y.log_energy[b.i + 1] - y.log_energy[b.i]);
		b.fa = (angle - y.angle[b.j]) / (y.angle[b.j + 1] - y.angle[b.j]);
		return b;
	}

	/**
	* Bilinear interpolation of a (energy, angle) array in a cell.
	*
	* @param b The cell (not below the table).
	* @param values The array, row major.
	* @param n_angle Number of angles.
	* @return The interpolated value.
	*/
	FLAN_HD inline double interpolate(const Bilinear& b,
		const double* values, const int n_angle)
	{
		const double v00 {values[b.i * n_angle + b.j]};
		const double v01 {values[b.i * n_angle + b.j + 1]};
		const double v10 {values[(b.i + 1) * n_angle + b.j]};
		const double v11 {values[(b.i + 1) * n_angle + b.j + 1]};
		return (1.0 - b.fe) * ((1.0 - b.fa) * v00 + b.fa * v01)
			+ b.fe * ((1.0 - b.fa) * v10 + b.fa * v11);
	}

	/**
	* Yield at an energy and angle (YieldTable::get_yield): bilinear in
	* log10(energy) and angle, 0 below the table's lowest energy, the
	* highest energy's yield above it, and the angle held to the table.
	*
	* @param y The table.
	* @param energy Energy of the projectile (eV).
	* @param angle Angle from the normal (degrees).
	* @return The yield.
	*/
	FLAN_HD inline double get_yield(const YieldView& y, const double energy,
		const double angle)
	{
		const Bilinear b {bilinear_cell(y, energy, angle)};
		if (b.below) return 0.0;
		return interpolate(b, y.yield, y.n_angle);
	}

	/**
	* Particle reflection coefficient R_N at an energy and angle
	* (YieldTable::get_reflection), interpolated as the yield is. 0 if the
	* table has no reflection.
	*
	* @param y The table.
	* @param energy Energy of the projectile (eV).
	* @param angle Angle from the normal (degrees).
	* @return R_N.
	*/
	FLAN_HD inline double get_reflection(const YieldView& y,
		const double energy, const double angle)
	{
		if (y.reflection == nullptr) return 0.0;
		const Bilinear b {bilinear_cell(y, energy, angle)};
		if (b.below) return 0.0;
		return interpolate(b, y.reflection, y.n_angle);
	}

	/**
	* One reflected atom from a table: its energy as a share of the
	* impact energy, the cosine of its angle from the normal, and its
	* azimuth about the normal from the impact direction's part along the
	* wall. ok is false if there was none to pick (R_N = 0 there).
	*/
	struct ReflectedAtom
	{
		bool ok {};				///< An atom was picked
		double energy_share {};	///< E_r / E
		double cos_polar {};	///< Cosine of the angle from the normal
		double azimuth {};		///< Azimuth (degrees), 0 forward
	};

	/**
	* Picks a reflected atom for an impact at an energy and angle.
	*
	* One of the four grid points around it is picked with probability
	* proportional to its bilinear weight times its R_N, then one of that
	* point's stored atoms, each equally likely. So the atoms come from
	* the bilinear mix of R_N times each point's distribution, which is
	* what the interpolated R_N reflects, and a point with R_N = 0 (no
	* atoms) is never picked. A point with R_N > 0 but no atoms stored
	* (not made by rustbca_yields.py) is skipped too.
	*
	* @param y The table, with reflection.
	* @param energy Impact energy (eV).
	* @param angle Impact angle from the normal (degrees).
	* @param u_point Uniform random number in [0, 1) for the point.
	* @param u_atom Uniform random number in [0, 1) for the atom.
	* @return The atom, ok false if none could be picked.
	*/
	FLAN_HD inline ReflectedAtom sample_reflected(const YieldView& y,
		const double energy, const double angle, const double u_point,
		const double u_atom)
	{
		ReflectedAtom a {};
		if (y.reflection == nullptr) return a;
		const Bilinear b {bilinear_cell(y, energy, angle)};
		if (b.below) return a;

		// The four corners, (i, j), (i, j + 1), (i + 1, j), (i + 1, j + 1),
		// weighted by bilinear weight times R_N
		const int na {y.n_angle};
		int point[4];
		double weight[4];
		double total {};
		for (int c {}; c < 4; ++c)
		{
			const int di {c >> 1};
			const int dj {c & 1};
			point[c] = (b.i + di) * na + b.j + dj;
			const double w {(di ? b.fe : 1.0 - b.fe)
				* (dj ? b.fa : 1.0 - b.fa)};
			weight[c] = y.num_reflected[point[c]] > 0
				? w * y.reflection[point[c]] : 0.0;
			total += weight[c];
		}
		if (!(total > 0.0)) return a;

		// The corner: the first whose running sum passes u_point * total,
		// and the last with weight if rounding leaves none
		const double target {u_point * total};
		int pick {-1};
		double sum {};
		for (int c {}; c < 4; ++c)
		{
			if (!(weight[c] > 0.0)) continue;
			pick = c;
			sum += weight[c];
			if (target < sum) break;
		}

		// The atom
		const int n {y.num_reflected[point[pick]]};
		int k {static_cast<int>(u_atom * n)};
		k = k < n - 1 ? k : n - 1;
		const float* atom {y.reflected + (static_cast<std::size_t>(
			point[pick]) * y.n_reflected + k) * 3};
		a.ok = true;
		a.energy_share = atom[0];
		a.cos_polar = atom[1];
		a.azimuth = atom[2];
		return a;
	}

	/**
	* Nodes x and weights w for averaging over the thermal energies of
	* the ions hitting a wall (see thermal_quadrature in sputtering.cpp).
	*/
	struct Quadrature
	{
		int n {};				///< Number of nodes
		const double* x {};		///< Energy over Ti
		const double* w {};		///< Weight, summing to 1
	};

	/**
	* Samples the energy of the ion that sputtered an atom, for the
	* formula: e_sheath plus a thermal energy from Gamma(2, ti), weighted
	* by the yield at each energy (see sample_impact_energy in
	* sputtering.cpp). The quadrature node is picked by its share of
	* w Y, the first whose running sum is above u times the total.
	*
	* The running sum is formed twice, the same way, rather than stored,
	* so nothing is allocated (the GPU can't).
	*
	* @param y The yield table.
	* @param q The thermal quadrature.
	* @param e_sheath Energy gained in the sheath and presheath (eV).
	* @param ti Ion temperature (eV).
	* @param angle Angle of incidence (degrees).
	* @param u Uniform random number in [0, 1).
	* @return The ion's energy (eV). e_sheath + 2 ti (the mean) if
	*         nothing is sputtered at any energy.
	*/
	FLAN_HD inline double sample_impact_energy(const YieldView& y,
		const Quadrature& q, const double e_sheath, const double ti,
		const double angle, const double u)
	{
		double total {};
		for (int n {}; n < q.n; ++n)
			total += q.w[n] * get_yield(y, e_sheath + q.x[n] * ti, angle);
		if (!(total > 0.0)) return e_sheath + 2.0 * ti;

		const double target {u * total};
		double running {};
		int pick {q.n - 1};
		for (int n {}; n < q.n; ++n)
		{
			running += q.w[n] * get_yield(y, e_sheath + q.x[n] * ti, angle);
			if (running > target)
			{
				pick = n;
				break;
			}
		}
		return e_sheath + q.x[pick] * ti;
	}

	/**
	* Picks the energy of a sputtered atom from the Thompson distribution,
	* cut off at e_max.
	*
	* The Thompson distribution is f(E) ~ E / (E + e_b)^3, with e_b the
	* surface binding energy. Its cumulative distribution is
	* F(E) = E^2 / (E + e_b)^2, so with u' = u F(e_max), solving F(E) = u'
	* gives E = e_b sqrt(u') / (1 - sqrt(u')), which is exactly distributed
	* as f(E) between 0 and e_max.
	*
	* @param e_b Surface binding energy (eV), > 0.
	* @param e_max Largest energy (eV). If it isn't > 0, e_b is returned.
	* @param u Uniform random number in [0, 1).
	* @return Energy of the sputtered atom (eV).
	*/
	FLAN_HD inline double sample_thompson(const double e_b,
		const double e_max, const double u)
	{
		if (!(e_max > 0.0)) return e_b;
		const double f_max {e_max * e_max / ((e_max + e_b) * (e_max + e_b))};
		const double s {std::sqrt(u * f_max)};
		return e_b * s / (1.0 - s);
	}

	/**
	* A direction from a cosine distribution about a unit normal (see
	* cosine_direction in sputtering.cpp).
	*
	* @param n The unit normal, 3 values.
	* @param u1 Uniform random number for the polar angle.
	* @param u2 Uniform random number for the azimuth.
	* @param[out] d The unit direction, 3 values.
	*/
	FLAN_HD inline void cosine_direction(const double* n, const double u1,
		const double u2, double* d)
	{
		// A perpendicular to n: cross it with the axis it's least along
		double axis[3] {0.0, 0.0, 0.0};
		const int least {std::fabs(n[0]) <= std::fabs(n[1])
			? (std::fabs(n[0]) <= std::fabs(n[2]) ? 0 : 2)
			: (std::fabs(n[1]) <= std::fabs(n[2]) ? 1 : 2)};
		axis[least] = 1.0;
		double t1[3] {n[1] * axis[2] - n[2] * axis[1],
			n[2] * axis[0] - n[0] * axis[2], n[0] * axis[1] - n[1] * axis[0]};
		const double len {std::sqrt(t1[0] * t1[0] + t1[1] * t1[1]
			+ t1[2] * t1[2])};
		for (int c {}; c < 3; ++c) t1[c] /= len;
		const double t2[3] {n[1] * t1[2] - n[2] * t1[1],
			n[2] * t1[0] - n[0] * t1[2], n[0] * t1[1] - n[1] * t1[0]};

		const double cos_th {std::sqrt(u1)};
		const double sin_th {std::sqrt(1.0 - u1)};
		const double az {2.0 * Constants::pi * u2};
		for (int c {}; c < 3; ++c)
		{
			d[c] = cos_th * n[c] + sin_th * (std::cos(az) * t1[c]
				+ std::sin(az) * t2[c]);
		}
	}

	/**
	* Where, when and how a sputtered atom starts (Source::sample_birth).
	*/
	struct Birth
	{
		int zone {};			///< Zone it starts in
		double t {};			///< Time (s)
		double x {};			///< Computational x
		double y {};			///< Computational y
		double z {};			///< Computational z (phi for SOLEDGE3X)
		double vX {};			///< Cartesian velocity (m/s)
		double vY {};
		double vZ {};
		int frame {};			///< Time frame it was picked from
		std::size_t element {};	///< Surface element it was picked from
		double e_impact {};		///< Energy of the sputtering ion (eV)
		double a_impact {};		///< Its angle from the normal (degrees)
		double e_atom {};		///< Energy of the sputtered atom (eV)
		int projectile {};		///< Which projectile the ion was (0 for
								///< the background ions)
		int charge {1};			///< Its charge
	};

	/**
	* The yield tables and Lambdas of a source's projectiles, flattened:
	* projectile p's energies are log_energy[e_off[p]] onward (n_energy[p]
	* of them), its angles angle[a_off[p]] onward and its yields
	* yield[y_off[p]] onward. Index 0 is the background ions.
	*/
	struct ProjTablesView
	{
		const int* n_energy {};
		const int* n_angle {};
		const int* e_off {};
		const int* a_off {};
		const int* y_off {};
		const double* log_energy {};
		const double* angle {};
		const double* yield {};
		const double* energy_min {};
		const double* target_Es {};
		const double* lambda {};	///< Largest energy fraction it can give
									///< a wall atom
	};

	/**
	* Projectile p's yield table, as a YieldView into the flat arrays
	* (without reflection, which the sputtered source doesn't use).
	*
	* @param t The flattened tables.
	* @param p The projectile.
	* @return Its table.
	*/
	FLAN_HD inline YieldView projectile_table(const ProjTablesView& t,
		const int p)
	{
		YieldView v {};
		v.n_energy = t.n_energy[p];
		v.n_angle = t.n_angle[p];
		v.log_energy = t.log_energy + t.e_off[p];
		v.angle = t.angle + t.a_off[p];
		v.yield = t.yield + t.y_off[p];
		v.energy_min = t.energy_min[p];
		v.target_Es = t.target_Es[p];
		return v;
	}

	/**
	* What sample_birth needs from a Source, as flat arrays. idx is
	* frame * (number of elements) + element.
	*/
	struct SourceView
	{
		ElementsView el {};				///< The surface elements
		YieldView table {};				///< The yield table
		Quadrature quad {};				///< Thermal quadrature
		std::size_t n_idx {};			///< nframes * elements
		const double* cdf {};			///< Cumulative atoms/s per idx
		const double* frame_lo {};		///< Start of each frame's window
		const double* frame_hi {};		///< End of each frame's window
		const double* cell_bounds {};	///< x_lo, x_hi, y_lo, y_hi per
										///< element
		const double* e_sheath {};		///< Sheath energy (eV) per idx
		const double* ti {};			///< Ion temperature (eV) per idx
		const double* te {};			///< Electron temperature per idx
		const double* energy {};		///< Mean impact energy per idx
		const double* impact_angle {};	///< Mean impact angle per idx
		const int* point {};			///< Impact table point per idx, -1
										///< for the formula
		const int* sample_offset {};	///< First sample of each point
										///< (points + 1 values)
		const double* sample_energy {};	///< Each sample's energy / Te
		const double* sample_angle {};	///< Its angle (degrees)
		const double* sample_weight {};	///< Its share of the flux
		double angle {};				///< sput_angle_val (degrees)
		double lambda {};				///< Largest energy fraction an ion
										///< can give a target atom
		double imp_mass_kg {};			///< Mass of the sputtered atoms
		double phi_sign {1.0};			///< Handedness of (R, phi, Z)

		// Impurity projectiles. table and lambda above are the background
		// ions' (projectile 0); with n_proj = 1 nothing below is read, and
		// no channel is drawn.
		int n_proj {1};					///< Projectiles, the background
										///< ions included
		ProjTablesView proj {};			///< Their tables and Lambdas
		const int* chan_offset {};		///< First channel of each idx
										///< (n_idx + 1 values)
		const int* chan_proj {};		///< Each channel's projectile
		const int* chan_charge {};		///< Its charge
		const int* chan_point {};		///< Its impact table point, -1 for
										///< the formula
		const double* chan_weight {};	///< Atoms it sputters per
										///< background ion
	};

	/**
	* Starts a sputtered atom (see Source::sample_birth for the steps):
	* the frame and element in proportion to the atoms they sputter, the
	* time in the frame's window, the place along the face just inside the
	* plasma cell, which projectile and charge sputtered it (only with
	* impurity projectiles, so a source of the background ions alone draws
	* the same numbers as before they were added), the energy and angle of
	* that ion, the atom's Thompson energy with that projectile's Lambda
	* and a cosine direction about the normal. The random numbers are
	* drawn in the same order on the CPU and the GPU.
	*
	* The source must sputter something (cdf[n_idx - 1] > 0); the CPU
	* checks this before calling.
	*
	* @param s The source.
	* @param rng Random number generator for this particle or thread.
	* @return The birth.
	*/
	FLAN_HD inline Birth sample_birth(const SourceView& s, pcg32& rng)
	{
		// 1. Frame and element, in proportion to the atoms they sputter:
		// the first idx whose cumulative rate is above r (upper_bound)
		const double r {rng.next_double() * s.cdf[s.n_idx - 1]};
		std::size_t left {0};
		std::size_t right {s.n_idx};
		while (left < right)
		{
			const std::size_t mid {(left + right) >> 1};
			if (s.cdf[mid] <= r) left = mid + 1;
			else right = mid;
		}
		const std::size_t idx {left < s.n_idx - 1 ? left : s.n_idx - 1};
		const std::size_t n_elem {s.el.n};
		Birth b {};
		b.frame = static_cast<int>(idx / n_elem);
		b.element = idx % n_elem;
		const std::size_t e {b.element};
		b.zone = s.el.zone[e];

		// Time, uniform in the frame's window
		b.t = s.frame_lo[b.frame] + rng.next_double()
			* (s.frame_hi[b.frame] - s.frame_lo[b.frame]);

		// 2. Place: uniform along the face, just inside the plasma cell
		constexpr double inset {1e-3};
		const double x_lo {s.cell_bounds[4 * e]};
		const double x_hi {s.cell_bounds[4 * e + 1]};
		const double y_lo {s.cell_bounds[4 * e + 2]};
		const double y_hi {s.cell_bounds[4 * e + 3]};
		const double ux {rng.next_double()};
		switch (s.el.face[e])
		{
			case Zones::xmin:
				b.x = x_lo + inset * (x_hi - x_lo);
				b.y = y_lo + ux * (y_hi - y_lo);
				break;
			case Zones::xmax:
				b.x = x_hi - inset * (x_hi - x_lo);
				b.y = y_lo + ux * (y_hi - y_lo);
				break;
			case Zones::ymin:
				b.x = x_lo + ux * (x_hi - x_lo);
				b.y = y_lo + inset * (y_hi - y_lo);
				break;
			default:	// ymax
				b.x = x_lo + ux * (x_hi - x_lo);
				b.y = y_hi - inset * (y_hi - y_lo);
				break;
		}
		b.z = s.el.phi_min[e] + rng.next_double()
			* (s.el.phi_max[e] - s.el.phi_min[e]);

		// 3. Which ion sputtered it: with impurity projectiles, a channel
		// (projectile, charge) in proportion to the atoms it sputters
		// there. Without them it's the background ions, and nothing is
		// drawn.
		int point {s.point[idx]};
		YieldView table {s.table};
		double lambda {s.lambda};
		if (s.n_proj > 1)
		{
			const int c0 {s.chan_offset[idx]};
			const int c1 {s.chan_offset[idx + 1]};
			double total {};
			for (int c {c0}; c < c1; ++c) total += s.chan_weight[c];
			const double target {rng.next_double() * total};
			double running {};
			int pick {c0};
			for (int c {c0}; c < c1; ++c)
			{
				running += s.chan_weight[c];
				if (s.chan_weight[c] > 0.0) pick = c;
				if (running > target) break;
			}
			b.projectile = s.chan_proj[pick];
			b.charge = s.chan_charge[pick];
			point = s.chan_point[pick];
			if (b.projectile > 0)
			{
				table = projectile_table(s.proj, b.projectile);
				lambda = s.proj.lambda[b.projectile];
			}
		}

		// Its energy (and angle): from the impact samples of the channel's
		// point, weighted by their share of the flux times their yield,
		// or from the formula at sput_angle_val with its charge's sheath
		// energy. The running sum over the samples is formed twice, as in
		// sample_impact_energy.
		if (point >= 0)
		{
			const int k0 {s.sample_offset[point]};
			const int k1 {s.sample_offset[point + 1]};
			auto share = [&](const int k)
			{
				return s.sample_weight[k] * get_yield(table,
					s.sample_energy[k] * s.te[idx], s.sample_angle[k]);
			};
			double total {};
			for (int k {k0}; k < k1; ++k) total += share(k);
			if (total > 0.0)
			{
				const double target {rng.next_double() * total};
				double running {};
				int pick {k1 - 1};
				for (int k {k0}; k < k1; ++k)
				{
					running += share(k);
					if (running > target)
					{
						pick = k;
						break;
					}
				}
				b.e_impact = s.sample_energy[pick] * s.te[idx];
				b.a_impact = s.sample_angle[pick];
			}
			else
			{
				b.e_impact = s.energy[idx];
				b.a_impact = s.impact_angle[idx];
			}
		}
		else
		{
			// The sheath energy is in proportion to the charge
			// (sheath_energy)
			b.e_impact = sample_impact_energy(table, s.quad,
				b.charge * s.e_sheath[idx], s.ti[idx], s.angle,
				rng.next_double());
			b.a_impact = s.angle;
		}

		// 4. Energy of the atom, Thompson cut off at Lambda E_ion, with
		// the projectile's Lambda
		b.e_atom = sample_thompson(table.target_Es,
			lambda * b.e_impact, rng.next_double());
		const double speed {std::sqrt(2.0 * b.e_atom * Constants::ev_to_j
			/ s.imp_mass_kg)};

		// 5. Direction: cosine about the normal at the atom's phi
		double n[3];
		element_normal(s.el, e, b.z, s.phi_sign, n);
		const double u1 {rng.next_double()};
		const double u2 {rng.next_double()};
		double d[3];
		cosine_direction(n, u1, u2, d);
		b.vX = speed * d[0];
		b.vY = speed * d[1];
		b.vZ = speed * d[2];
		return b;
	}

	/**
	* Packs a cell's zone and indices into one key (each is far less than
	* 2^16), for finding the elements on a wall cell.
	*/
	FLAN_HD inline std::uint64_t cell_key(const int zone, const int i,
		const int j, const int k)
	{
		auto u = [](const int v)
			{return static_cast<std::uint64_t>(v) & 0xffff;};
		return (u(zone) << 48) | (u(i) << 32) | (u(j) << 16) | u(k);
	}

	/**
	* Packs the cell of a zone's wall face an element is on into one key:
	* the zone, the face, the cell's index along the face (j for an x
	* face, i for a y face) and its toroidal cell. It has its own lookup,
	* so it can't clash with cell_key.
	*/
	FLAN_HD inline std::uint64_t wall_face_key(const int zone, const int face,
		const int i, const int j, const int k)
	{
		const bool x_face {face == Zones::xmin || face == Zones::xmax};
		return cell_key(zone, face, x_face ? j : i, k);
	}

	/**
	* Position of a key in a sorted array of keys, or -1 if it isn't
	* there.
	*/
	FLAN_HD inline long find_key(const std::uint64_t* keys,
		const std::size_t n, const std::uint64_t key)
	{
		std::size_t left {0};
		std::size_t right {n};
		while (left < right)
		{
			const std::size_t mid {(left + right) >> 1};
			if (keys[mid] < key) left = mid + 1;
			else right = mid;
		}
		return left < n && keys[left] == key ? static_cast<long>(left) : -1;
	}

	/// Indices of Deposition's scalar tallies in DepositionView::scalars
	enum DepositionScalar
	{
		dep_unassigned,		///< Into wall cells with no element
		dep_wall_face,		///< At wall faces with no element
		dep_lifetime_sum,	///< Sum of weight * time since birth
		dep_energy_sum,		///< Sum of weight * impact energy
		dep_energy_weight,	///< Rate with an impact energy
		dep_angle_sum,		///< Sum of weight * impact angle
		dep_angle_weight,	///< Rate with an impact angle
		num_dep_scalars
	};

	/**
	* Deposition's lookups and tallies as flat arrays. The tallies are
	* rates (atoms/s), added to as atoms land.
	*/
	struct DepositionView
	{
		ElementsView el {};				///< The surface elements
		double phi_sign {1.0};			///< Handedness of (R, phi, Z)

		/// Wall cells bordering the plasma, sorted by cell_key, and the
		/// elements on each (wall_cell_start[c] to wall_cell_start[c + 1]
		/// in wall_cell_elems, in element order)
		std::size_t n_wall_cells {};
		const std::uint64_t* wall_cell_keys {};
		const int* wall_cell_start {};
		const int* wall_cell_elems {};

		/// Cells of zone wall faces with an element, sorted by
		/// wall_face_key, and the element on each
		std::size_t n_wall_faces {};
		const std::uint64_t* wall_face_keys {};
		const int* wall_face_elems {};

		int n_lifetime {};				///< Time since birth bins
		const double* lifetime_edges {};	///< n_lifetime + 1 edges (s)
		int n_energy {};				///< Impact energy bins
		const double* energy_edges {};	///< n_energy + 1 edges (eV)
		int n_angle {};					///< 1 degree angle bins
		int n_charge {};				///< Charge states, 0 to Z

		double* redeposited {};		///< Rate onto each element
		double* prompt {};			///< Prompt rate onto each element
		double* element_energy {};	///< Sum of weight * impact energy on
									///< each element
		double* lifetime {};		///< Rate in each time bin
		double* charge {};			///< Rate at each charge state
		double* prompt_charge {};	///< Prompt rate at each charge state
		double* energy {};			///< Rate in each energy bin
		double* angle {};			///< Rate in each angle bin
		double* scalars {};			///< num_dep_scalars values
	};

	/**
	* Bin of a value in n bins with n + 1 increasing edges (upper_bound
	* minus 1), with values outside them in the first or last bin.
	*/
	FLAN_HD inline int edge_bin(const double* edges, const int n,
		const double value)
	{
		int left {0};
		int right {n + 1};
		while (left < right)
		{
			const int mid {(left + right) >> 1};
			if (edges[mid] <= value) left = mid + 1;
			else right = mid;
		}
		if (left == 0) return 0;
		return left - 1 < n - 1 ? left - 1 : n - 1;
	}

	/**
	* Adds an absorbed particle's impact energy and angle to the tallies
	* (see Deposition::add_impact): the energy always, the angle from the
	* element's normal at toroidal angle z if it landed on element e.
	*
	* @param d The tallies.
	* @param v Its velocity (vX, vY, vZ) (m/s), or nullptr to add nothing.
	* @param mass Its mass (kg).
	* @param e Element it landed on, or -1.
	* @param z Its toroidal angle, for the normal.
	* @param weight Its weight (atoms/s).
	* @param add Adder, add(double* p, double value).
	*/
	template <typename Add>
	FLAN_HD inline void add_impact(const DepositionView& d, const double* v,
		const double mass, const long e, const double z, const double weight,
		const Add& add)
	{
		if (v == nullptr) return;
		const double v2 {v[0] * v[0] + v[1] * v[1] + v[2] * v[2]};
		const double energy {0.5 * mass * v2 / Constants::ev_to_j};
		add(&d.energy[edge_bin(d.energy_edges, d.n_energy, energy)], weight);
		add(&d.scalars[dep_energy_sum], weight * energy);
		add(&d.scalars[dep_energy_weight], weight);

		if (e < 0 || !(v2 > 0.0)) return;
		add(&d.element_energy[e], weight * energy);

		// The normal points into the plasma, the velocity into the wall
		double n[3];
		element_normal(d.el, static_cast<std::size_t>(e), z, d.phi_sign, n);
		const double c {std::fmin(1.0, std::fmax(-1.0, -(v[0] * n[0]
			+ v[1] * n[1] + v[2] * n[2]) / std::sqrt(v2)))};
		const double angle {std::acos(std::fabs(c)) * 180.0
			/ Constants::pi};
		int abin {static_cast<int>(angle)};
		abin = abin < 0 ? 0 : (abin > d.n_angle - 1 ? d.n_angle - 1 : abin);
		add(&d.angle[abin], weight);
		add(&d.scalars[dep_angle_sum], weight * angle);
		add(&d.scalars[dep_angle_weight], weight);
	}

	/**
	* Whether a return to the wall is prompt: within the particle's prompt
	* window (Slots::prompt_by), if it has one yet. Shared by the
	* deposition tallies and rebirth, which takes reflected atoms back off
	* them, so both decide the same way.
	*
	* @param pt Time since the particle was born (s).
	* @param prompt_by Its prompt window, below 0 for none.
	* @return True if prompt.
	*/
	FLAN_HD inline bool is_prompt(const double pt, const double prompt_by)
	{
		return prompt_by >= 0.0 && pt <= prompt_by;
	}

	/**
	* Adds an absorbed atom to the time since birth and charge tallies,
	* and to the prompt charge tally if it came back promptly (see
	* Deposition::add_lifetime_and_charge).
	*
	* @return True if the return was prompt.
	*/
	template <typename Add>
	FLAN_HD inline bool add_lifetime_and_charge(const DepositionView& d,
		const double pt, const int q, const double weight,
		const double prompt_by, const Add& add)
	{
		add(&d.lifetime[edge_bin(d.lifetime_edges, d.n_lifetime, pt)],
			weight);
		add(&d.scalars[dep_lifetime_sum], weight * pt);
		const int charge {q < 0 ? 0 : (q > d.n_charge - 1 ? d.n_charge - 1
			: q)};
		add(&d.charge[charge], weight);
		const bool prompt {is_prompt(pt, prompt_by)};
		if (prompt) add(&d.prompt_charge[charge], weight);
		return prompt;
	}

	/**
	* Adds an atom absorbed after moving into a wall cell (chi = 1); see
	* Deposition::add_into_wall_cell. It goes on the element bordering
	* that wall cell whose plasma cell it came from, or the first, or is
	* unassigned if no element borders it.
	*
	* @param d The tallies.
	* @param zone Zone of the wall cell.
	* @param i x index of the wall cell.
	* @param j y index of the wall cell.
	* @param k z index of the wall cell.
	* @param prev_zone Zone of the cell the atom was in before.
	* @param prev_i x index of that cell.
	* @param prev_j y index of that cell.
	* @param pt Time since the atom was born (s).
	* @param q Its charge.
	* @param weight Its weight (atoms/s).
	* @param prompt_by Prompt window (Slots::prompt_by), below 0 for none.
	* @param v Its velocity, for the impact tallies, or nullptr.
	* @param mass Its mass (kg).
	* @param add Adder.
	* @return Index of the element it was put on, or -1.
	*/
	template <typename Add>
	FLAN_HD inline long add_into_wall_cell(const DepositionView& d,
		const int zone, const int i, const int j, const int k,
		const int prev_zone, const int prev_i, const int prev_j,
		const double pt, const int q, const double weight,
		const double prompt_by, const double* v, const double mass,
		const Add& add)
	{
		const bool prompt {add_lifetime_and_charge(d, pt, q, weight,
			prompt_by, add)};

		const long c {find_key(d.wall_cell_keys, d.n_wall_cells,
			cell_key(zone, i, j, k))};
		if (c < 0)
		{
			add_impact(d, v, mass, -1, 0.0, weight, add);
			add(&d.scalars[dep_unassigned], weight);
			return -1;
		}

		const int first {d.wall_cell_start[c]};
		const int last {d.wall_cell_start[c + 1]};
		long pick {d.wall_cell_elems[first]};
		for (int m {first}; m < last; ++m)
		{
			const int e {d.wall_cell_elems[m]};
			if (d.el.zone[e] == prev_zone && d.el.i[e] == prev_i
				&& d.el.j[e] == prev_j)
			{
				pick = e;
				break;
			}
		}
		add(&d.redeposited[pick], weight);
		if (prompt) add(&d.prompt[pick], weight);

		// The staircase element's normal, at the middle of its phi range
		add_impact(d, v, mass, pick, 0.5 * (d.el.phi_min[pick]
			+ d.el.phi_max[pick]), weight, add);
		return pick;
	}

	/**
	* Adds an atom absorbed at a wall face (see
	* Deposition::add_at_wall_face): on the element at the cell of the
	* face it crossed if there is one, otherwise only counted at the wall
	* faces. z is wrapped first if the zone is periodic in z.
	*
	* @param d The tallies.
	* @param zones The background's zones.
	* @param zone Zone whose face the atom crossed.
	* @param face The face (Zones::Face).
	* @param pos Its computational position past the face, 3 values.
	* @param pt Time since the atom was born (s).
	* @param q Its charge.
	* @param weight Its weight (atoms/s).
	* @param prompt_by Prompt window, below 0 for none.
	* @param v Its velocity, for the impact tallies, or nullptr.
	* @param mass Its mass (kg).
	* @param add Adder.
	* @return Index of the element it was put on, or -1.
	*/
	template <typename Add>
	FLAN_HD inline long add_at_wall_face(const DepositionView& d,
		const Zones::ZonesView& zones, const int zone, const int face,
		const double* pos, const double pt, const int q, const double weight,
		const double prompt_by, const double* v, const double mass,
		const Add& add)
	{
		const bool prompt {add_lifetime_and_charge(d, pt, q, weight,
			prompt_by, add)};

		if (d.n_wall_faces > 0)
		{
			// Cell along the face and toroidal cell
			const bool x_face {face == Zones::xmin || face == Zones::xmax};
			const int along {x_face ? Zones::cell_index(zones, zone, 1, pos[1])
				: Zones::cell_index(zones, zone, 0, pos[0])};
			const double z {Zones::face(zones, zone, Zones::zmin) == zone
				? Zones::wrap_z(zones, zone, pos[2]) : pos[2]};
			const int k {Zones::cell_index(zones, zone, 2, z)};
			const long c {find_key(d.wall_face_keys, d.n_wall_faces,
				wall_face_key(zone, face, along, along, k))};
			if (c >= 0)
			{
				const long e {d.wall_face_elems[c]};
				add(&d.redeposited[e], weight);
				if (prompt) add(&d.prompt[e], weight);
				add_impact(d, v, mass, e, z, weight, add);
				return e;
			}
		}

		add_impact(d, v, mass, -1, 0.0, weight, add);
		add(&d.scalars[dep_wall_face], weight);
		return -1;
	}

	// -----------------------------------------------------------------
	// Self-sputtering
	// -----------------------------------------------------------------

	/**
	* The energy and angle an impurity hits the wall with, for the
	* self-sputtering yield (see self_impact).
	*/
	struct SelfImpact
	{
		double energy {};	///< Impact energy (eV)
		double angle {};	///< Angle from the element's normal (degrees)
	};

	/**
	* The energy and angle an impurity hits a wall element with, for the
	* self-sputtering yield.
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
	* @param v Cartesian velocity (m/s), 3 values.
	* @param mass Mass (kg).
	* @param n The element's unit normal, into the plasma, 3 values.
	* @param q Charge.
	* @param phi_wall Sheath drop to add (V), 0 with the sheath field on.
	* @return Impact energy (eV) and angle from the normal (degrees).
	*/
	FLAN_HD inline SelfImpact self_impact(const double* v, const double mass,
		const double* n, const int q, const double phi_wall)
	{
		const double v2 {v[0] * v[0] + v[1] * v[1] + v[2] * v[2]};
		const double v_n {std::fabs(v[0] * n[0] + v[1] * n[1] + v[2] * n[2])};
		const double v_t2 {std::fmax(v2 - v_n * v_n, 0.0)};
		double v_n2 {v_n * v_n};
		if (q > 0 && phi_wall > 0.0)
			v_n2 += 2.0 * q * Constants::ev_to_j * phi_wall / mass;

		SelfImpact out {};
		out.energy = 0.5 * mass * (v_t2 + v_n2) / Constants::ev_to_j;
		out.angle = std::atan2(std::sqrt(v_t2), std::sqrt(v_n2)) * 180.0
			/ Constants::pi;
		return out;
	}

	/**
	* Russian roulette on a weight.
	*
	* A weight at or above min_weight is kept. Below it, the particle
	* carries on with min_weight with probability weight / min_weight and
	* ends otherwise, so the expected weight is unchanged while particles
	* of little weight are followed less often.
	*
	* @param weight The weight (atoms/s).
	* @param min_weight Weight below which roulette is played. 0 or less
	*        turns it off.
	* @param u Uniform random number in [0, 1).
	* @return The new weight, 0 if the particle ends.
	*/
	FLAN_HD inline double roulette(const double weight,
		const double min_weight, const double u)
	{
		if (!(weight > 0.0)) return 0.0;
		if (!(min_weight > 0.0) || weight >= min_weight) return weight;
		return u * min_weight < weight ? min_weight : 0.0;
	}

	/**
	* A particle that landed on the wall and carries on as one of the atoms
	* it sputtered or a reflected one (rebirth). If alive is false it ends
	* there, redeposited, and nothing else is set.
	*/
	struct Rebirth
	{
		bool alive {};			///< Carries on as a sputtered or reflected
								///< atom
		bool reflected {};		///< Carries on as a reflected atom
		bool avalanche {};		///< Ended at sput_self_max_gen
		bool reflect_limit {};	///< Ended at sput_reflect_max
		int zone {};			///< Zone it starts in
		double x {};			///< Computational x
		double y {};			///< Computational y
		double z {};			///< Computational z
		int i {};				///< x index of its cell
		int j {};				///< y index of its cell
		int k {};				///< z index of its cell
		double vX {};			///< Cartesian velocity (m/s)
		double vY {};
		double vZ {};
		double weight {};		///< New weight (atoms/s)
	};

	/// Indices of SelfSource's scalar tallies in SelfView::scalars. The
	/// counts are kept as doubles too, so the GPU can add to them with
	/// atomicAdd like the rest (exact up to 2^53).
	enum SelfScalar
	{
		self_landed,		///< Rate landing on elements
		self_total,			///< Self-sputtered rate, sum of w Y
		self_energy_sum,	///< Sum of w E over the landings
		self_angle_sum,		///< Sum of w angle
		self_roulette_lost,	///< Rate ended by roulette
		self_num_below,		///< Landings below the yield's threshold
		self_num_above,		///< Landings past the table's highest energy
		refl_total,			///< Reflected rate, sum of w R_N
		refl_carried,		///< Weight carried on as reflected atoms
		refl_energy_sum,	///< Sum of carried weight * reflected energy
		refl_angle_sum,		///< Sum of carried weight * reflected angle
							///< from the normal (degrees)
		num_self_scalars
	};

	/**
	* Self-sputtering (SelfSource) as flat arrays: the source's elements,
	* plasma cells and sheath drops it starts atoms from, the impurity on
	* the wall's yield table, and the tallies, added to as particles land.
	*/
	struct SelfView
	{
		ElementsView el {};				///< The surface elements
		const double* cell_bounds {};	///< x_lo, x_hi, y_lo, y_hi per
										///< element
		const double* phi_wall {};		///< Sheath drop (V) per frame and
										///< element (frame-major)
		int nframes {};					///< Frames of phi_wall
		YieldView table {};				///< Impurity on the wall material
		double energy_max {};			///< The table's highest energy (eV)
		double lambda {};				///< Largest energy fraction the
										///< impurity can give a wall atom
		double imp_mass_kg {};			///< Mass of the impurity (kg)
		double phi_sign {1.0};			///< Handedness of (R, phi, Z)
		double min_weight {};			///< Roulette below this (atoms/s)
		int max_gen {};					///< Generation that stops the run
		bool sheath_on {};				///< Push includes the sheath field
		bool self_on {true};			///< Self-sputtering on (sput_self);
										///< off, Y is taken as 0
		bool reflect_on {};				///< Reflection on (sput_reflect)
		int max_reflect {};				///< Reflections that stop the run

		double* reflected {};	///< Reflected rate per element
		double* redeposited {};	///< Deposition's rate onto each element,
								///< which reflection takes w R_N back off
		double* prompt {};		///< Deposition's prompt rate per element

		double* self {};		///< Self-sputtered rate per element
		double* gen_weight {};	///< Weight carried on into each generation
								///< (max_gen + 1 values)
		double* gen_landed {};	///< Weight landing on elements from each
								///< generation (max_gen + 1 values)
		double* refl_weight {};	///< Weight carried on as atoms reflected
								///< k times, for k 1 to max_reflect
								///< (max_reflect + 1 values; with
								///< reflection on)
		double* refl_landed {};	///< Weight landing on elements from atoms
								///< reflected k times (max_reflect + 1
								///< values; with reflection on)
		double* scalars {};		///< num_self_scalars values
	};

	/**
	* The direction of a reflected atom from the element's normal and the
	* impact velocity: at angle acos(cos_polar) from the normal, and at
	* azimuth about it measured from the impact velocity's part along the
	* wall (forward is 0). At normal incidence, with no part along the
	* wall, the azimuth is measured from an arbitrary direction along it;
	* the table's azimuths are uniform there.
	*
	* @param n The element's unit normal, into the plasma, 3 values.
	* @param v The impact velocity, 3 values.
	* @param cos_polar Cosine of the angle from the normal.
	* @param azimuth Azimuth (degrees).
	* @param[out] d The unit direction, 3 values.
	*/
	FLAN_HD inline void reflected_direction(const double* n, const double* v,
		const double cos_polar, const double azimuth, double* d)
	{
		// Forward along the wall: the impact velocity less its normal part
		const double vn {v[0] * n[0] + v[1] * n[1] + v[2] * n[2]};
		double t[3] {v[0] - vn * n[0], v[1] - vn * n[1], v[2] - vn * n[2]};
		double t2 {t[0] * t[0] + t[1] * t[1] + t[2] * t[2]};
		const double v2 {v[0] * v[0] + v[1] * v[1] + v[2] * v[2]};
		if (!(t2 > 1e-20 * v2) || !(t2 > 0.0))
		{
			// Any direction along the wall: the axis least along n, less
			// its normal part
			const int a {std::fabs(n[0]) <= std::fabs(n[1])
				? (std::fabs(n[0]) <= std::fabs(n[2]) ? 0 : 2)
				: (std::fabs(n[1]) <= std::fabs(n[2]) ? 1 : 2)};
			t[0] = -n[a] * n[0];
			t[1] = -n[a] * n[1];
			t[2] = -n[a] * n[2];
			t[a] += 1.0;
			t2 = t[0] * t[0] + t[1] * t[1] + t[2] * t[2];
		}
		const double inv {1.0 / std::sqrt(t2)};
		for (int c {}; c < 3; ++c) t[c] *= inv;

		// The third direction, n x t
		const double b[3] {n[1] * t[2] - n[2] * t[1], n[2] * t[0]
			- n[0] * t[2], n[0] * t[1] - n[1] * t[0]};
		const double c {std::fmin(std::fmax(cos_polar, 0.0), 1.0)};
		const double sp {std::sqrt(1.0 - c * c)};
		const double phi {azimuth * Constants::pi / 180.0};
		const double cp {std::cos(phi)};
		const double sph {std::sin(phi)};
		for (int k {}; k < 3; ++k)
			d[k] = c * n[k] + sp * (cp * t[k] + sph * b[k]);
	}

	/**
	* What a particle that landed on element e does next: carries on as a
	* reflected atom or one of the atoms it sputtered, or ends (see
	* SelfSource::rebirth for the steps). The random numbers are drawn in
	* the same order on the CPU and the GPU: the roulette; with reflection
	* on, the choice between reflected and sputtered; then for a reflected
	* atom the grid point and the atom (sample_reflected), for a sputtered
	* one the Thompson energy and the two for the direction. With
	* reflection off the draws are the same as without it.
	*
	* @param s Self-sputtering and reflection.
	* @param e Index of the element it landed on.
	* @param frame Its background frame (Slots::Slots::tidx).
	* @param pos Its computational position (x, y, z) when absorbed, z
	*        already wrapped into its zone if periodic.
	* @param v Its Cartesian velocity (m/s), 3 values.
	* @param mass Its mass (kg).
	* @param q Its charge.
	* @param weight Its weight (atoms/s).
	* @param generation How many times it was self-sputtered before.
	* @param reflections How many times it was reflected before.
	* @param pt Its time since birth (s), for whether it came back
	*        promptly.
	* @param prompt_by Its prompt window (Slots::prompt_by).
	* @param rng Random number generator: the calling thread's on the
	*        CPU, the slot's on the GPU.
	* @param add Adder, add(double* p, double value).
	* @return What it does next.
	*/
	template <typename Add>
	FLAN_HD inline Rebirth rebirth(const SelfView& s, const std::size_t e,
		const int frame, const double* pos, const double* v,
		const double mass, const int q, const double weight,
		const int generation, const int reflections, const double pt,
		const double prompt_by, pcg32& rng, const Add& add)
	{
		const std::size_t n_elem {s.el.n};
		const int t {frame < 0 ? 0 : (frame > s.nframes - 1 ? s.nframes - 1
			: frame)};
		const double phi_wall {s.sheath_on ? 0.0
			: s.phi_wall[static_cast<std::size_t>(t) * n_elem + e]};

		// 1. Energy and angle, at the place it hit (held to the element's
		// toroidal extent)
		const double z {std::fmin(std::fmax(pos[2], std::fmin(
			s.el.phi_min[e], s.el.phi_max[e])), std::fmax(s.el.phi_min[e],
			s.el.phi_max[e]))};
		double n[3];
		element_normal(s.el, e, z, s.phi_sign, n);
		const SelfImpact hit {self_impact(v, mass, n, q, phi_wall)};

		// 2. Yield and reflection coefficient, and the tallies of the
		// landing. What's reflected doesn't stick, so it's taken back off
		// the redeposited (and prompt) rates the deposition tallies added
		// the whole weight to.
		const double y {s.self_on ? get_yield(s.table, hit.energy,
			hit.angle) : 0.0};
		const double r_n {s.reflect_on ? get_reflection(s.table, hit.energy,
			hit.angle) : 0.0};
		const double w_self {weight * y};
		const double w_refl {weight * r_n};
		const double w_new {w_self + w_refl};
		const int g {generation < 0 ? 0 : (generation > s.max_gen
			? s.max_gen : generation)};
		add(&s.scalars[self_landed], weight);
		add(&s.gen_landed[g], weight);
		if (s.reflect_on)
		{
			const int k {reflections < 0 ? 0 : (reflections > s.max_reflect
				? s.max_reflect : reflections)};
			add(&s.refl_landed[k], weight);
		}
		add(&s.scalars[self_energy_sum], weight * hit.energy);
		add(&s.scalars[self_angle_sum], weight * hit.angle);
		if (s.self_on)
		{
			add(&s.self[e], w_self);
			add(&s.scalars[self_total], w_self);
			if (!(y > 0.0)) add(&s.scalars[self_num_below], 1.0);
		}
		if (hit.energy > s.energy_max) add(&s.scalars[self_num_above], 1.0);
		if (w_refl > 0.0)
		{
			add(&s.reflected[e], w_refl);
			add(&s.scalars[refl_total], w_refl);
			// SelfSource::view sets these with reflection on; the guard
			// only keeps a view made without them (tests) safe
			if (s.redeposited != nullptr) add(&s.redeposited[e], -w_refl);
			if (s.prompt != nullptr && is_prompt(pt, prompt_by))
				add(&s.prompt[e], -w_refl);
		}

		// 3. Roulette on the weight of both, then which it carries on as
		Rebirth r {};
		const double w {roulette(w_new, s.min_weight, rng.next_double())};
		if (!(w > 0.0))
		{
			if (w_new > 0.0) add(&s.scalars[self_roulette_lost], w_new);
			return r;
		}
		const bool reflect {s.reflect_on
			&& rng.next_double() * w_new < w_refl};
		if (reflect && reflections + 1 > s.max_reflect)
		{
			r.reflect_limit = true;
			return r;
		}
		if (!reflect && generation + 1 > s.max_gen)
		{
			r.avalanche = true;
			return r;
		}

		// 4. The atom: where it hit, just inside the plasma cell
		constexpr double inset {1e-3};
		const double x_lo {s.cell_bounds[4 * e]};
		const double x_hi {s.cell_bounds[4 * e + 1]};
		const double y_lo {s.cell_bounds[4 * e + 2]};
		const double y_hi {s.cell_bounds[4 * e + 3]};
		r.x = std::fmin(std::fmax(pos[0], x_lo), x_hi);
		r.y = std::fmin(std::fmax(pos[1], y_lo), y_hi);
		switch (s.el.face[e])
		{
			case Zones::xmin: r.x = x_lo + inset * (x_hi - x_lo); break;
			case Zones::xmax: r.x = x_hi - inset * (x_hi - x_lo); break;
			case Zones::ymin: r.y = y_lo + inset * (y_hi - y_lo); break;
			default: r.y = y_hi - inset * (y_hi - y_lo); break;
		}
		r.z = z;
		r.zone = s.el.zone[e];
		r.i = s.el.i[e];
		r.j = s.el.j[e];
		r.k = s.el.k[e];

		// Its energy and direction
		double e_atom {};
		double d[3];
		if (reflect)
		{
			// One of the table's reflected atoms (sample_reflected). There
			// is one, since R_N > 0 means a corner with R_N > 0.
			const double u_point {rng.next_double()};
			const double u_atom {rng.next_double()};
			const ReflectedAtom a {sample_reflected(s.table, hit.energy,
				hit.angle, u_point, u_atom)};
			if (!a.ok) return Rebirth {};
			e_atom = a.energy_share * hit.energy;
			reflected_direction(n, v, a.cos_polar, a.azimuth, d);
			add(&s.scalars[refl_carried], w);
			add(&s.refl_weight[reflections + 1], w);
			add(&s.scalars[refl_energy_sum], w * e_atom);
			add(&s.scalars[refl_angle_sum], w * std::acos(std::fmin(
				std::fmax(a.cos_polar, 0.0), 1.0)) * 180.0 / Constants::pi);
			r.reflected = true;
		}
		else
		{
			add(&s.gen_weight[generation + 1], w);
			e_atom = sample_thompson(s.table.target_Es, s.lambda
				* hit.energy, rng.next_double());
			const double u1 {rng.next_double()};
			const double u2 {rng.next_double()};
			cosine_direction(n, u1, u2, d);
		}
		const double speed {std::sqrt(2.0 * e_atom * Constants::ev_to_j
			/ s.imp_mass_kg)};
		r.vX = speed * d[0];
		r.vY = speed * d[1];
		r.vZ = speed * d[2];
		r.weight = w;
		r.alive = true;
		return r;
	}

	/**
	* Self-sputtering on a GPU (SelfSource::to_device): the lookups copied
	* and the tallies zeroed, on that device, plus a flag set if a chain
	* reached sput_self_max_gen. Added back to the host with
	* SelfSource::add_from_device and freed with free_self.
	*/
	struct SelfDevice
	{
		int device_id {-1};		///< GPU the arrays are on, -1 for none
		SelfView view {};		///< Self-sputtering, with device pointers
		int* avalanche {};		///< Flags set by the boundary kernel
								///< (atomicOr): self_avalanche if a chain
								///< reached sput_self_max_gen,
								///< self_reflect_limit if a particle
								///< reached sput_reflect_max
	};

	/// The bits of SelfDevice::avalanche
	enum SelfFlag : int
	{
		self_avalanche = 1,
		self_reflect_limit = 2
	};

	/**
	* A source copied to a GPU (Source::to_device): the view's arrays are
	* on that device. Freed with free_source.
	*/
	struct SourceDevice
	{
		int device_id {-1};		///< GPU the arrays are on, -1 for none
		SourceView view {};		///< The source, with device pointers
		double weight {};		///< Atoms/s each particle stands for,
								///< source_rate / imp_num
	};

	/**
	* Deposition tallies on a GPU (Deposition::to_device): the lookups
	* copied and the tallies zeroed, on that device. Added back to the host
	* with Deposition::add_from_device and freed with free_deposition.
	*/
	struct DepositionDevice
	{
		int device_id {-1};		///< GPU the arrays are on, -1 for none
		DepositionView view {};	///< The tallies, with device pointers
	};

}  // namespace Sputtering
