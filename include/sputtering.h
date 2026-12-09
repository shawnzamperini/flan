/**
* @file sputtering.h
*
* @brief Header file for sputtering.cpp
*/

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <ostream>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "background.h"
#include "options.h"

// charge_fractions only takes pointers to the rates
namespace OpenADAS
{
	class OpenADAS;
}

// Only YieldTable::read_reflection takes a file
namespace Hdf5
{
	class File;
}

// sheath.h includes this file, so only what Source needs is declared
namespace Sheath
{
	enum class Model : int;
	class ImpactTable;
}
#include "pcg32.h"
#include "sputtering_hd.h"
#include "wall_regions.h"
#include "zones.h"


namespace Sputtering
{
	/**
	* A sputtering yield table, Y(E, angle), made by
	* python/rustbca_yields.py. See sputtering.cpp for the member function
	* docs.
	*/
	class YieldTable
	{
	private:
		std::string m_path {};				///< File the table was read from
		std::vector<double> m_log_energy {};	///< log10(energy [eV])
		std::vector<double> m_angle {};		///< Angle from the normal (deg)
		std::vector<double> m_yield {};		///< Yield, (energy, angle) row major
		double m_energy_min {};			///< Lowest energy (eV)
		double m_energy_max {};			///< Highest energy (eV)
		double m_projectile_Z {};		///< Projectile atomic number
		double m_projectile_mass_amu {};	///< Projectile mass (amu)
		double m_target_Z {};			///< Target atomic number
		double m_target_mass_amu {};	///< Target mass (amu)
		double m_target_Es {};			///< Target surface binding energy (eV)

		/// Reflection of the projectile, if the table has it (made with
		/// rustbca_yields.py --reflection): R_N per point, and up to
		/// m_n_reflected reflected atoms per point (E_r / E, cos of the
		/// angle from the normal, azimuth in degrees)
		bool m_has_reflection {};
		std::vector<double> m_reflection {};
		int m_n_reflected {};
		std::vector<int> m_num_reflected {};
		std::vector<float> m_reflected {};

		void read_reflection(const Hdf5::File& file, std::size_t n_energy);

	public:

		YieldTable() = default;

		explicit YieldTable(const std::string& path);

		double get_yield(double energy, double angle) const;

		double get_reflection(double energy, double angle) const;

		ReflectedAtom sample_reflected(double energy, double angle,
			double u_point, double u_atom) const;

		YieldView view() const;

		const std::string& path() const;
		double energy_min() const;
		double energy_max() const;
		double projectile_Z() const;
		double projectile_mass_amu() const;
		double target_Z() const;
		double target_mass_amu() const;
		double target_Es() const;
		bool has_reflection() const;
		int n_reflected() const;
	};

	/**
	* One piece of the wall surface that the plasma can sputter, in one
	* toroidal cell.
	*
	* On a SOLEDGE3X background it is a face of a plasma cell (chi = 0)
	* whose neighbor across that face is a wall cell (chi = 1). Its
	* position is that face's, but its normal and area come from the
	* nearest segment of the wall outline, unless there isn't one close
	* enough (fallback). On a grid fitted to the targets (HERMES) it is a
	* cell face on a wall face of its zone, with the face's own normal and
	* area, and there is no wall cell (wall_zone = -1). See sputtering.cpp
	* for why.
	*
	* On a Cartesian zone (the straight slab, Zones::Zones::is_cartesian)
	* the element is a cell face on a wall face of its zone, as for HERMES,
	* but with no toroidal angle: the fields named R, Z and phi hold X, Y
	* and Z, so the in-plane geometry is the same code (cartesian = true).
	* Use normal_xyz for the unit normal in Cartesian coordinates.
	*
	* On a curvilinear zone (a Gkeyll grid, curvilinear = true) the
	* element is a cell face on a wall face of its zone, which can be any
	* of the six, with the geometry the reader worked out
	* (Background::WallFace). The cell face is curved and the toroidal
	* angle changes across it, so the normal is kept in cylindrical
	* components (n_R, n_phi, n_Z) at the middle's angle phi_mid, and the
	* angle at a point of the element comes from its corners' angles
	* (corner_phi). R0, Z0 and R1, Z1 are the corners at the start and end
	* of its first in-face axis, phi_min and phi_max the range of its
	* corners' angles, and b_n the field's direction along the normal at
	* its middle.
	*/
	struct SurfaceElement
	{
		int zone {};			///< Zone of the plasma cell
		int i {};				///< x (psi) index of the plasma cell
		int j {};				///< y (theta) index of the plasma cell
		int k {};				///< z (phi) index of the plasma cell
		Zones::Face face {};	///< Face of the plasma cell on the wall

		double R0 {};			///< R of the face's first corner (m)
		double Z0 {};			///< Z of the face's first corner (m)
		double R1 {};			///< R of the face's second corner (m)
		double Z1 {};			///< Z of the face's second corner (m)
		double R_mid {};		///< R of the middle of the face (m)
		double Z_mid {};		///< Z of the middle of the face (m)
		double phi_min {};		///< Toroidal angle at one side (rad)
		double phi_max {};		///< Toroidal angle at the other side (rad)

		double n_R {};			///< R part of the unit normal into the plasma
		double n_Z {};			///< Z part of the unit normal into the plasma
		double area_face {};	///< Area of the cell face itself (m^2)
		double area {};			///< Area of the wall it stands for (m^2)
		double wall_dist {};	///< Distance to the wall outline (m)
		bool fallback {};		///< No wall segment close enough was found

		int wall_zone {};		///< Zone of the wall cell across the face,
								///< or -1 if the face is a wall face of
								///< its zone (a target), with no wall cell
		int wall_i {};			///< x index of the wall cell
		int wall_j {};			///< y index of the wall cell (its z index
								///< is k, the same as the plasma cell's)

		bool cartesian {};		///< On a Cartesian zone: R, Z and phi
								///< above are X, Y and Z

		bool curvilinear {};	///< On a curvilinear zone (Gkeyll)
		double n_phi {};		///< phi part of the unit normal, at
								///< phi_mid (curvilinear only)
		double phi_mid {};		///< Toroidal angle of the middle (rad)
		/// Toroidal angles of the corners (rad), in the order (lo, lo),
		/// (hi, lo), (lo, hi), (hi, hi) of the two in-face axes
		/// (curvilinear only)
		std::array<double, 4> corner_phi {};
		double b_n {};			///< b . n at the middle (curvilinear only)
		/// The push's toroidal angle at the 3 x 3 plasma cell centers
		/// about the element, and their coordinates along the face's two
		/// axes, for its normal at a point (element_angle in
		/// wall_element_hd.h; curvilinear only)
		std::array<double, n_frame_phi> frame_phi {};
		std::array<double, n_frame_c> frame_c {};
		/// The element's extent in the poloidal plane, (R, Z) at one end
		/// then the other (curvilinear only; see poloidal_trace)
		std::array<double, 4> trace {};

		/// Share of the element made of the impurity, 0 to 1: 1 unless
		/// sput_wall_regions says otherwise (Surface::set_regions)
		double coverage {1.0};

		/// True if the element is on a wall face of its zone (a target)
		bool on_wall_face() const {return wall_zone < 0;}

		/**
		* The element's extent in the poloidal plane, as a segment: R0, Z0,
		* R1, Z1. On a curvilinear zone the first in-face axis can run
		* mostly toroidally (on an x face it's y), so R0, Z0 to R1, Z1
		* might hardly move in (R, Z). There the segment is between the
		* middles of opposite edges, whichever pair is farther apart in
		* (R, Z) (trace). On a Cartesian zone it's in (X, Y).
		*
		* @return R0, Z0, R1, Z1 (m).
		*/
		std::array<double, 4> poloidal_trace() const
		{
			if (curvilinear) return trace;
			return {R0, Z0, R1, Z1};
		}

		/**
		* The unit normal into the plasma in Cartesian (X, Y, Z).
		*
		* On a toroidal zone the normal (n_R, n_Z) turns with the toroidal
		* angle: positions are (R cos phi, phi_sign R sin phi, Z), so R
		* points along (cos phi, phi_sign sin phi, 0) and phi along
		* (-sin phi, phi_sign cos phi, 0). On a curvilinear zone the normal
		* also has a phi part, and it was worked out at phi_mid, so turning
		* it to another angle is exact only where the element's shape
		* doesn't change with the angle (the supported Gkeyll geometries
		* are axisymmetric). On a Cartesian zone it's (n_R, n_Z, 0)
		* everywhere, since there n_R and n_Z are its X and Y parts and wall
		* faces are x or y faces.
		*
		* @param z The toroidal angle where the normal is wanted: the
		*        element's z coordinate on a toroidal zone, the angle of
		*        the point on a curvilinear one (phi_mid for its middle).
		*        Not used on a Cartesian zone.
		* @param phi_sign The background's phi_sign (+1 or -1).
		* @return The unit normal (X, Y, Z).
		*/
		std::array<double, 3> normal_xyz(const double z,
			const double phi_sign) const
		{
			if (cartesian) return {n_R, n_Z, 0.0};
			const double c {std::cos(z)};
			const double s {std::sin(z)};
			// R_hat = (cos, phi_sign sin, 0), phi_hat = (-sin,
			// phi_sign cos, 0); n_phi is 0 off curvilinear zones
			return {n_R * c - n_phi * s, phi_sign * (n_R * s + n_phi * c),
				n_Z};
		}

		/**
		* The unit normal into the plasma in Cartesian (X, Y, Z), at the
		* toroidal angle of the element's plasma cell: the frame the
		* cell's vectors (B, flows) are in, for dot products with them.
		* On a curvilinear zone that's the push's angle at the cell's
		* center (frame_phi[4]); elsewhere the middle of the element's
		* phi range, as before.
		*
		* @param phi_sign The background's phi_sign (+1 or -1).
		* @return The unit normal (X, Y, Z).
		*/
		std::array<double, 3> normal_at_cell(const double phi_sign) const
		{
			return normal_xyz(curvilinear ? frame_phi[4]
				: 0.5 * (phi_min + phi_max), phi_sign);
		}
	};

	/**
	* The wall surfaces of a background that the plasma can sputter, as a
	* list of SurfaceElements: the staircase between plasma and wall cells
	* of a SOLEDGE3X background, or the target faces of a grid fitted to
	* them (HERMES). See sputtering.cpp for the member function docs.
	*/
	class Surface
	{
	private:
		std::vector<SurfaceElement> m_elements {};	///< The elements
		int m_num_fallback {};		///< Elements that fell back
		double m_total_area {};		///< Sum of the elements' areas (m^2)
		bool m_wall_faces {};		///< Elements are zone wall faces
		/// The wall regions the coverage came from, if any
		/// (sput_wall_regions; set_regions)
		std::optional<WallRegions::Regions> m_regions {};
		/// Wall area in each region on its own (m^2), for print_summary
		std::vector<double> m_region_area {};

		/// The elements as flat arrays, for ElementsView (see
		/// build_flat)
		struct Flat
		{
			std::vector<int> zone {};
			std::vector<int> i {};
			std::vector<int> j {};
			std::vector<int> k {};
			std::vector<int> face {};
			std::vector<double> n_R {};
			std::vector<double> n_Z {};
			std::vector<double> phi_min {};
			std::vector<double> phi_max {};
			std::vector<int> cartesian {};
			std::vector<int> curvilinear {};
			std::vector<double> n_phi {};
			std::vector<double> frame_phi {};
			std::vector<double> frame_c {};
			std::vector<double> coverage {};
		} m_flat {};

		void build_flat();
		void print_regions() const;

		void find_staircase(const Background::Background& bkg,
			double max_wall_dist);
		void find_wall_faces(const Background::Background& bkg);
		void find_curvilinear_faces(const Background::Background& bkg);

	public:

		Surface() = default;

		explicit Surface(const Background::Background& bkg,
			double max_wall_dist = 2.0);

		const std::vector<SurfaceElement>& elements() const;
		std::size_t size() const;
		int num_fallback() const;
		double total_area() const;
		bool from_wall_faces() const;
		double covered_area() const;
		const WallRegions::Regions* regions() const;
		const std::vector<double>& coverage() const;

		void set_regions(const WallRegions::Regions& regions);

		ElementsView view() const;

		void print_summary() const;
	};

	bool has_surfaces(const Background::Background& bkg);

	double sheath_energy(double te, double ti, double elec_mass_amu,
		double ion_mass_amu, int charge);

	std::vector<double> charge_fractions(const Options::SputProjectile& p,
		const OpenADAS::OpenADAS* scd, const OpenADAS::OpenADAS* acd,
		double ne, double te);

	/// An effective yield and how much of the energy distribution was past
	/// the end of the yield table
	struct EffectiveYield
	{
		double yield {};		///< Yield averaged over the energies
		double frac_above {};	///< Fraction of ions above the table
	};

	EffectiveYield effective_yield(const YieldTable& table, double e_sheath,
		double ti, double angle);

	double sample_impact_energy(const YieldTable& table, double e_sheath,
		double ti, double angle, double u);


	std::array<double, 3> cosine_direction(const std::array<double, 3>& n,
		double u1, double u2);

	// Birth is in sputtering_hd.h, shared with the GPU

	/**
	* A species of ion that sputters the wall: the background ions, always
	* the first in a Source's list, or an impurity from the sput_proj_*
	* options.
	*/
	struct Projectile
	{
		Options::SputProjectile spec {};	///< Atomic number, density over
											///< ne, table path and charge
											///< (1 for the background ions)
		YieldTable table {};	///< Its yield table on the wall
		double lambda {};		///< Largest energy fraction it can give a
								///< wall atom, 4 m1 m2 / (m1 + m2)^2
		/// Its ionization and recombination rates, for coronal charge
		/// states; nullptr with a fixed charge
		std::shared_ptr<const OpenADAS::OpenADAS> scd {};
		std::shared_ptr<const OpenADAS::OpenADAS> acd {};
	};

	/// With the sheath model, an impurity charge state with more than this
	/// share of the projectile's ions at an element gets test ions pushed
	/// through the sheath (Sheath::ImpactTable); rarer ones use the formula,
	/// which saves sampling points that hardly change the yield
	inline constexpr double min_sheath_frac {1e-3};

	Projectile make_projectile(const Options::SputProjectile& spec,
		const YieldTable& table, const Options::Options& opts);

	std::vector<Projectile> load_projectiles(const Options::Options& opts);

	/**
	* The rate atoms are sputtered off each surface element by the
	* background plasma, in each background time frame. See sputtering.cpp
	* for how it's calculated and the member function docs.
	*
	* Per-element values are stored for every frame, frame by frame: the
	* value for frame t and element e is at index t * size() + e of the
	* vectors.
	*/
	class Source
	{
	private:
		Surface m_surface {};				///< The surface elements
		int m_nframes {};					///< Number of time frames
		std::vector<double> m_flux {};		///< Ion flux onto the wall
		std::vector<double> m_flux_par {};	///< Parallel part of the flux
		std::vector<double> m_flux_exb {};	///< E x B part of the flux
		std::vector<double> m_energy {};	///< Mean impact energy (eV)
		std::vector<double> m_yield {};		///< Effective yield
		std::vector<double> m_rate {};		///< Sputtered atoms/s
		std::vector<double> m_total_rate {};	///< Sum over elements, per frame
		int m_num_above_table {};	///< Element-frames past the table
		std::vector<std::string> m_warnings {};	///< For print_summary

		/// The species sputtering the wall, the background ions first
		std::vector<Projectile> m_projectiles {};
		/// Each projectile's effective yield per idx, averaged over its
		/// charge states (m_yield is these weighted by the densities)
		std::vector<std::vector<double>> m_proj_yield {};
		/// Each projectile's mean charge at the wall per idx
		std::vector<std::vector<double>> m_proj_charge {};
		/// Each projectile's charge fractions (index the charge, 0 to its
		/// Z) over the whole wall, weighted by its ions' flux and averaged
		/// over the frames' windows
		std::vector<std::vector<double>> m_proj_fracs {};
		/// Each projectile's mean charge weighted by the atoms its ions
		/// sputter, over the whole wall and the frames' windows
		std::vector<double> m_proj_sput_charge {};
		/// Each projectile's sputtered rate averaged over the frames'
		/// windows (atoms/s); they add up to m_source_rate
		std::vector<double> m_proj_source_rate {};

		// Channels: the (projectile, charge) pairs sputtering at each idx,
		// those of idx at m_chan_offset[idx] to m_chan_offset[idx + 1].
		// The background ions' channel is always first (with the sheath
		// model its weight is set once the impact table is sampled); the
		// impurities' are there only if they sputter anything.
		std::vector<int> m_chan_offset {};	///< n_idx + 1 values
		std::vector<int> m_chan_proj {};	///< Projectile index
		std::vector<int> m_chan_charge {};	///< Charge state
		std::vector<int> m_chan_point {};	///< Its impact table point, or
											///< -1 for the formula
		std::vector<double> m_chan_frac {};	///< The charge's share of the
											///< projectile's ions
		std::vector<double> m_chan_weight {};	///< Atoms sputtered per
												///< background ion: density
												///< over ne x share of the
												///< charge x its yield

		// The projectiles' yield tables and Lambdas flattened, for
		// SourceView (ProjTablesView)
		struct FlatTables
		{
			std::vector<int> n_energy {};
			std::vector<int> n_angle {};
			std::vector<int> e_off {};
			std::vector<int> a_off {};
			std::vector<int> y_off {};
			std::vector<double> log_energy {};
			std::vector<double> angle {};
			std::vector<double> yield {};
			std::vector<double> energy_min {};
			std::vector<double> target_Es {};
			std::vector<double> lambda {};
		} m_flat_tables {};

		// For starting particles (see sample_birth)
		double m_angle {};					///< Ion angle of incidence (deg)
		double m_imp_mass_kg {};		///< Mass of the sputtered atoms
		double m_phi_sign {1.0};		///< Background's toroidal handedness
		std::vector<double> m_e_sheath {};	///< Sheath energy (eV), per idx
		std::vector<double> m_ti {};		///< Ion temperature (eV), per idx
		std::vector<double> m_phi_wall {};	///< Floating drop (V), per idx
		/// x, y and z edges of each element's plasma cell
		std::vector<std::array<double, n_cell_bounds>> m_cell_bounds {};
		std::vector<double> m_frame_lo {};	///< Start of each frame's window
		std::vector<double> m_frame_hi {};	///< End of each frame's window
		std::vector<double> m_cdf {};		///< Cumulative atoms per idx
		double m_source_rate {};			///< Time-averaged total rate
		std::vector<double> m_mean_rate {};	///< Time-averaged rate per element

		// The impact table's samples, flattened for SourceView: each
		// point's are m_sample_offset[p] to m_sample_offset[p + 1]
		std::vector<int> m_sample_offset {};
		std::vector<double> m_sample_energy {};	///< Energy / Te
		std::vector<double> m_sample_angle {};	///< Angle (degrees)
		std::vector<double> m_sample_weight {};	///< Share of the flux

		// D+ impacts from the sheath model (sput_impact_opt = "sheath"),
		// or nullptr for the formula and sput_angle_val
		std::shared_ptr<Sheath::ImpactTable> m_impacts {};
		std::vector<int> m_point {};		///< Table point per idx, -1 for
											///< the formula
		std::vector<double> m_te {};		///< Electron temperature (eV),
											///< per idx
		std::vector<double> m_impact_angle {};	///< Mean impact angle of
												///< the ions (deg), per idx
		std::vector<double> m_ion_energy_edges {};	///< Energy bins (eV)
		std::vector<double> m_ion_energy {};	///< Ions/s by energy
		std::vector<double> m_ion_angle {};		///< Ions/s by angle
		std::vector<double> m_sput_ion_energy {};	///< Atoms/s they
													///< sputter, by energy
		std::vector<double> m_sput_ion_angle {};	///< And by angle
		// The same four for each projectile, the background ions first
		// (copies of the above). Only the charge states with impact table
		// points are in them.
		std::vector<std::vector<double>> m_proj_ion_energy {};
		std::vector<std::vector<double>> m_proj_ion_angle {};
		std::vector<std::vector<double>> m_proj_sput_ion_energy {};
		std::vector<std::vector<double>> m_proj_sput_ion_angle {};

	public:

		Source() = default;

		Source(const Surface& surface, const Background::Background& bkg,
			const YieldTable& table, const Options::Options& opts,
			Sheath::Model impact_model = Sheath::Model {0},
			const std::vector<Projectile>& impurities = {});

		const Surface& surface() const;
		std::size_t size() const;
		int nframes() const;
		const std::vector<double>& flux() const;
		const std::vector<double>& flux_par() const;
		const std::vector<double>& flux_exb() const;
		const std::vector<double>& energy() const;
		const std::vector<double>& yield() const;
		const std::vector<double>& rate() const;
		const std::vector<double>& total_rate() const;
		double mean_total_rate() const;
		double source_rate() const;
		const std::vector<double>& mean_rate() const;
		int num_above_table() const;
		const std::vector<double>& frame_lo() const;
		const std::vector<double>& frame_hi() const;
		const YieldTable& table() const;
		const std::vector<Projectile>& projectiles() const;
		const std::vector<double>& projectile_yield(std::size_t p) const;
		const std::vector<double>& projectile_charge(std::size_t p) const;
		std::vector<double> projectile_rate(std::size_t p) const;
		double sputtering_area(std::size_t e) const;
		double projectile_source_rate(std::size_t p) const;
		const std::vector<double>& projectile_fractions(std::size_t p)
			const;
		double projectile_sputtering_charge(std::size_t p) const;
		const std::vector<double>& projectile_ion_energy(std::size_t p)
			const;
		const std::vector<double>& projectile_ion_angle(std::size_t p) const;
		const std::vector<double>& projectile_sputtering_ion_energy(
			std::size_t p) const;
		const std::vector<double>& projectile_sputtering_ion_angle(
			std::size_t p) const;
		const std::vector<int>& channel_offset() const;
		const std::vector<int>& channel_projectile() const;
		const std::vector<int>& channel_charge() const;
		const std::vector<int>& channel_point() const;
		const std::vector<double>& channel_fraction() const;
		const std::vector<double>& channel_weight() const;
		const std::vector<std::array<double, n_cell_bounds>>& cell_bounds()
			const;
		const std::vector<double>& phi_wall() const;
		double phi_sign() const;
		const std::vector<double>& impact_angle() const;
		const Sheath::ImpactTable* impacts() const;
		const std::vector<double>& ion_energy_edges() const;
		const std::vector<double>& ion_energy() const;
		const std::vector<double>& ion_angle() const;
		const std::vector<double>& sputtering_ion_energy() const;
		const std::vector<double>& sputtering_ion_angle() const;

		Birth sample_birth(pcg32& rng) const;

		SourceView view() const;

		SourceDevice to_device(int device_id, int imp_num) const;

		void print_summary() const;
	};

	/**
	* Where the sputtered atoms end up back on the wall, and how long and
	* in what charge state they took to get there. See sputtering.cpp for
	* the member function docs.
	*
	* Everything is a rate, in atoms/s, since every particle's weight is
	* the atoms/s it stands for: adding up the weights of the particles
	* that land on an element gives the rate atoms are redeposited on it.
	*
	* Prompt returns are also tallied on their own: those landing within
	* one gyroperiod of the singly charged ion after the atom first
	* ionized (Slots::Slots::prompt_by), as in Fussmann's model of prompt
	* redeposition.
	*/
	/**
	* What an absorbed particle hits the wall with: its Cartesian velocity
	* and mass, for the impact energy and angle tallies of Deposition.
	*/
	struct Impact
	{
		std::array<double, 3> v {};	///< Velocity (vX, vY, vZ) (m/s)
		double mass {};				///< Mass (kg)
	};

	class SelfSource;

	class Deposition
	{
	private:
		const Surface* m_surface {nullptr};	///< The surface elements
		SelfSource* m_self {nullptr};	///< Self-sputtering, if on
		// Wall cells bordering the plasma (by cell_key, sorted) and the
		// elements on each, m_wall_cell_start[c] to [c + 1] in
		// m_wall_cell_elems; cells of wall faces (by wall_face_key,
		// sorted) and the element on each. Sorted arrays rather than hash
		// maps, so the GPU can search the same ones.
		std::vector<std::uint64_t> m_wall_cell_keys {};
		std::vector<int> m_wall_cell_start {};
		std::vector<int> m_wall_cell_elems {};
		std::vector<std::uint64_t> m_wall_face_keys {};
		std::vector<int> m_wall_face_elems {};
		std::vector<double> m_redeposited {};	///< Rate onto each element
		/// Scalar tallies, indexed by DepositionScalar (unassigned, at
		/// wall faces, and the sums for the means)
		std::array<double, num_dep_scalars> m_scalars {};
		std::vector<double> m_lifetime_edges {};	///< Time since birth
													///< bin edges (s)
		std::vector<double> m_lifetime {};	///< Rate in each time bin
		std::vector<double> m_charge {};	///< Rate at each charge state
		std::vector<double> m_prompt {};	///< Prompt rate onto each
											///< element
		std::vector<double> m_prompt_charge {};	///< Prompt rate at each
												///< charge state
		double m_phi_sign {1.0};	///< Handedness of (R, phi, Z)
		std::vector<double> m_energy_edges {};	///< Impact energy bin
												///< edges (eV)
		std::vector<double> m_energy {};	///< Rate in each energy bin
		std::vector<double> m_angle {};		///< Rate in each 1 degree bin
											///< of the angle from the
											///< normal
		std::vector<double> m_element_energy {};	///< Sum of weight *
													///< impact energy on
													///< each element

	public:

		Deposition() = default;

		Deposition(const Surface& surface, int atomic_number,
			double phi_sign = 1.0);

		long add_into_wall_cell(int zone, int i, int j, int k,
			int prev_zone, int prev_i, int prev_j, double pt, int q,
			double weight, double prompt_by = -1.0,
			const Impact* impact = nullptr);
		long add_at_wall_face(const Zones::Zones& zones, int zone,
			Zones::Face face, const std::array<double, 3>& pos, double pt,
			int q, double weight, double prompt_by = -1.0,
			const Impact* impact = nullptr);

		void set_self(SelfSource* self);
		SelfSource* self() const;

		void reduce(int root);

		DepositionView view();

		void add_tallies(const DepositionView& other);

		DepositionDevice to_device(int device_id);

		void add_from_device(const DepositionDevice& dep_d);

		const std::vector<double>& redeposited() const;
		double unassigned() const;
		double wall_face() const;
		double total() const;
		const std::vector<double>& lifetime_edges() const;
		const std::vector<double>& lifetime() const;
		const std::vector<double>& charge() const;
		const std::vector<double>& prompt() const;
		const std::vector<double>& prompt_charge() const;
		double prompt_total() const;
		double mean_lifetime() const;
		const std::vector<double>& energy_edges() const;
		const std::vector<double>& impact_energy() const;
		const std::vector<double>& impact_angle() const;
		double mean_energy() const;
		double mean_angle() const;
		const std::vector<double>& element_energy() const;

		void print_summary(double source_rate) const;
	};

	void free_self(SelfDevice& self_d);

	bool avalanche_on_device(const SelfDevice& self_d);
	bool reflect_limit_on_device(const SelfDevice& self_d);

	/// What the avalanche message reports of a GPU's chains
	struct SelfStats
	{
		double chain_multiplication {};
		double mean_yield {};
		double mean_energy {};		///< eV
		double mean_reflection {};
	};

	SelfStats self_stats_from_device(const SelfDevice& self_d);

	double chain_multiplication(const std::vector<double>& gen_weight);
	void free_source(SourceDevice& source_d);

	void free_deposition(DepositionDevice& dep_d);

	// SelfImpact, roulette, Rebirth and the shared rebirth are in
	// sputtering_hd.h. This takes arrays, for the CPU's callers.
	SelfImpact self_impact(const std::array<double, 3>& v, double mass,
		const std::array<double, 3>& n, int q, double phi_wall);

	/**
	* Self-sputtering: impurities landing on a wall element sputter more
	* atoms, from a yield table of the impurity on the wall material (e.g.,
	* W on W). The particle carries on as one of those atoms, with its
	* weight multiplied by the yield, so no particles are added mid-run.
	* See sputtering.cpp for how and the member function docs.
	*
	* The tallies are rates (atoms/s), like Deposition's. Per-element
	* values are averaged over the run, not kept per frame.
	*/
	class SelfSource
	{
	private:
		YieldTable m_table {};			///< Impurity on the wall material
		const Source* m_source {nullptr};	///< Elements, cells, drops
		bool m_sheath_on {};			///< Push includes the sheath field
		double m_lambda {};				///< Largest energy fraction the
										///< impurity can give a wall atom
		double m_imp_mass_kg {};		///< Mass of the impurity (kg)
		double m_phi_sign {1.0};		///< Background's toroidal handedness
		double m_min_weight {};			///< Roulette below this (atoms/s)
		int m_max_gen {};				///< Generation that stops the run
		bool m_self_on {true};			///< Self-sputtering on (else Y = 0)
		bool m_reflect_on {};			///< Reflection on
		int m_max_reflect {};			///< Reflections that stop the run
		Deposition* m_deposition {nullptr};	///< Tallies reflection takes
											///< back off (set_deposition)

		std::vector<double> m_self {};	///< Self-sputtered rate per element
		std::vector<double> m_reflected {};	///< Reflected rate per element
		std::vector<double> m_gen_weight {};	///< Weight carried on into
												///< each generation
		std::vector<double> m_gen_landed {};	///< Weight landing on
												///< elements from each
												///< generation
		std::vector<double> m_refl_weight {};	///< Weight carried on as
												///< atoms reflected k times
		std::vector<double> m_refl_landed {};	///< Weight landing from
												///< atoms reflected k times
		/// The rates, sums and counts (SelfScalar), in one array so the
		/// routine shared with the GPU (rebirth in sputtering_hd.h) adds
		/// to them the same way
		std::array<double, num_self_scalars> m_scalars {};

	public:

		SelfSource() = default;

		SelfSource(const Source& source, const YieldTable& table,
			const Options::Options& opts, bool sheath_on);

		Rebirth rebirth(std::size_t e, int frame,
			const std::array<double, 3>& pos, const Impact& impact, int q,
			double weight, int generation, pcg32& rng, int reflections = 0,
			double pt = 0.0, double prompt_by = -1.0);

		void set_deposition(Deposition* deposition);

		void reduce(int root);

		SelfView view();

		SelfDevice to_device(int device_id,
			const DepositionDevice* dep_d = nullptr);

		void add_from_device(const SelfDevice& self_d);

		const YieldTable& table() const;
		double min_weight() const;
		int max_gen() const;
		const std::vector<double>& self_sputtered() const;
		const std::vector<double>& generation_weight() const;
		const std::vector<double>& generation_landed() const;
		double self_total() const;
		double landed() const;
		double mean_yield() const;
		double mean_energy() const;
		double mean_angle() const;
		double roulette_lost() const;
		double chain_multiplication() const;
		long long num_below_threshold() const;
		long long num_above_table() const;
		bool self_on() const;
		bool reflect_on() const;
		int max_reflect() const;
		const std::vector<double>& reflected() const;
		const std::vector<double>& reflection_weight() const;
		const std::vector<double>& reflection_landed() const;
		double reflected_total() const;
		double mean_reflection() const;
		double reflected_carried() const;
		double reflected_mean_energy() const;
		double reflected_mean_angle() const;

		void print_summary(double source_rate) const;
	};

	// Copies of surface elements on a GPU, shared by the sources, the
	// deposition, self-sputtering and the sheath (CUDA builds only)
	ElementsView elements_to_gpu(const ElementsView& h);
	void free_elements(ElementsView& d);
}
