/**
* @file sheath.cpp
*
* @brief The electric field of the sheath in front of a wall
*
* Between a plasma and a wall at an oblique magnetic field sit two thin
* layers: the magnetic presheath (Chodura layer), a few ion sound
* gyroradii thick, where ions are turned from along B toward the wall,
* and the Debye sheath, a few Debye lengths thick. Together they hold the
* floating sheath drop. They are far thinner than a background cell, so
* the background's potential doesn't have them; this adds their field as
* an analytic function of the distance from the wall, d, along the wall's
* normal. The collisional presheath (the 0.5 Te before the magnetic
* presheath) is in the background's own potential, so it isn't added.
*
* The drop is the floating one for no secondary emission,
*
*     lam_w = e phi_wall / Te = 0.5 ln[2 pi (m_e / m_i) (1 + Ti / Te)],
*
* about -2.84 for D at Ti = Te. The magnetic presheath takes
* lam_mps = ln cos(theta), theta the angle between B and the wall's normal
* (Stangeby 2012, Borodkina and Tsvetkov 2015), and the Debye sheath the
* rest, so the share in the Debye sheath is
*
*     f_D = 1 - ln cos(theta) / lam_w.
*
* f_D falls to 0 at Stangeby's critical angle, where the presheath takes
* the whole drop (about 86.6 degrees from the normal for D at Ti = Te),
* and is 0 past it: there is no Debye sheath there, and the flow reaches
* the wall subsonic. Kinetic simulations (Coulette and Manfredi 2016) find
* the same thing, but with a smooth change instead of a sharp angle. f_D
* itself goes to 0 smoothly (only its slope jumps), so it isn't held at a
* floor: the published results give no value for one.
*
* The options sheath_fd and sheath_drop replace f_D and the drop (over Te)
* with given values, for comparing with models that fix them (Brooks'
* reference case has f_D = 0.25 and a drop of 3 Te) and for sensitivity
* studies. The presheath then takes lam_mps = lam_w (1 - f_D).
*
* Two shapes for the potential (sheath_model):
*
* - "brooks": Brooks (1990), as in ERO and GITR,
*
*       phi(d) = phi_wall [f_D exp(-d / 2 lambda_D)
*                + (1 - f_D) exp(-d / rho_s)].
*
*   lambda_D is the electron Debye length sqrt(eps0 Te / (e n_e)) and
*   rho_s = c_s / Omega_i the ion sound gyroradius, with
*   c_s = sqrt(e (Te + Ti) / m_i). At Ti = Te that's GITR's
*   sqrt(2 kT / m) / Omega and Borodkina's rho_iCs; Brooks' own R_DT is
*   sqrt(kT / m) / Omega, sqrt(2) smaller.
*
* - "borodkina": Borodkina and Tsvetkov (2015). With xi = d / lambda_D,
*   a Debye layer from the wall to xi_mps,
*
*       lam(xi) = lam_w + Q (1 - exp(-a xi)),
*
*   then the presheath, lam(xi) = lam_mps exp(-(xi - xi_mps) / L), whose
*   decay length L lambda_D = rho_s sin(theta) grows with the angle. a, Q
*   and xi_mps are their eqs. (8)-(9), which make lam continuous at xi_mps
*   (and E too, to within their approximations). At normal incidence the
*   presheath is gone and the Debye layer is an exponential with
*   1 / a close to 2 lambda_D, as in Brooks. Past the critical angle there
*   is no Debye layer, and the presheath runs from the wall:
*   lam = lam_w exp(-xi / L). The field is continuous at xi_mps to well
*   within a percent at every angle below the critical one, though close
*   to it (within a degree or so) a and Q take odd values: the Debye layer
*   holds only a few percent of the drop there, so it matters little.
*
* Either way phi is negative and the field E = -dphi/dd n (n the unit
* normal into the plasma) points into the wall, pulling positive ions in.
* An ion of charge Z gains Z e |phi_wall| crossing both layers.
*
* The field is added only in the plasma cells next to the wall (see
* Sheath::Sheath), so a cell should be several rho_s thick for the field
* to have died away before its far side.
*
* sample_impacts pushes main ions (D+) through the same field in one
* dimension, to get the energies and angles they hit the wall with.
*/
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <type_traits>
#include <utility>

#include "boris.h"
#include "constants.h"
#include "errors.h"
#include "output.h"
#include "pcg32.h"
#include "sheath.h"

#ifdef USE_CUDA
#include <cuda_runtime.h>
#endif

namespace Sheath
{
	/**
	* Works out the sheath in front of a wall from the plasma next to it.
	*
	* Te at or below 0 gives no sheath (phi_wall = 0). Without a field
	* (bmag = 0) there's no magnetic presheath: f_D = 1, as at normal
	* incidence.
	*
	* @param te Electron temperature (eV).
	* @param ti Ion temperature (eV).
	* @param ne Electron density (m^-3), > 0.
	* @param bmag Field strength (T).
	* @param cos_theta |b . n|, the cosine of the angle between B and the
	*        wall's normal.
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param f_d If 0 to 1, the share of the drop in the Debye sheath, in
	*        place of the one from the angle (the sheath_fd option).
	* @param drop_te If above 0, the drop over Te, in place of the floating
	*        drop (the sheath_drop option).
	* @return The sheath's Params.
	*/
	Params make_params(const double te, const double ti, const double ne,
		const double bmag, const double cos_theta, const double elec_mass_amu,
		const double ion_mass_amu, const double f_d, const double drop_te)
	{
		Params p {};
		if (!(te > 0.0) || !(ne > 0.0)) return p;
		p.te = te;
		p.ti = std::max(ti, 0.0);
		p.bmag = bmag;
		p.ion_mass_amu = ion_mass_amu;

		const double mi {ion_mass_amu * Constants::amu_to_kg};
		const double c_s {std::sqrt(Constants::ev_to_j * (te + std::max(ti,
			0.0)) / mi)};
		const double omega {Constants::ev_to_j * bmag / mi};
		p.lambda_d = std::sqrt(Constants::eps0 * te / (ne
			* Constants::ev_to_j));
		p.rho_s = omega > 0.0 ? c_s / omega
			: std::numeric_limits<double>::infinity();

		// Without a field there's no presheath, as at normal incidence
		const double c {omega > 0.0 ? std::clamp(std::abs(cos_theta), 0.0,
			1.0) : 1.0};
		p.theta = std::acos(c);
		const double s {std::sin(p.theta)};

		// The floating drop and its split
		p.lam_w = drop_te > 0.0 ? -drop_te : 0.5 * std::log(2.0 * Constants::pi
			* elec_mass_amu / ion_mass_amu * (1.0 + std::max(ti, 0.0) / te));
		p.phi_wall = p.lam_w * te;
		const double ln_cos {c > 0.0 ? std::log(c)
			: -std::numeric_limits<double>::infinity()};
		p.lam_mps = f_d >= 0.0 ? p.lam_w * (1.0 - std::min(f_d, 1.0))
			: std::max(ln_cos, p.lam_w);
		p.f_d = std::clamp(1.0 - p.lam_mps / p.lam_w, 0.0, 1.0);

		// Borodkina and Tsvetkov's profile. L is the presheath's decay
		// length in Debye lengths.
		p.l_mps = omega > 0.0 ? p.rho_s * s / p.lambda_d : 0.0;
		p.debye = p.lam_mps > p.lam_w;
		if (p.debye)
		{
			// -Delta n_mps lam_mps = (lam_mps / L)^2, with L = rho_s sin /
			// lambda_D, written so that it goes to 0 at normal incidence
			// (lam_mps is ln cos unless f_D is given)
			const double g {s > 0.0 ? p.lam_mps / s : 0.0};
			const double ratio {omega > 0.0 ? p.lambda_d / p.rho_s : 0.0};
			const double dn_lam {g * g * ratio * ratio};
			const double drop {p.lam_w - p.lam_mps};
			const double c1 {dn_lam - 6.0 * c};
			const double root {2.0 * std::exp(p.lam_w) + 4.0 * c
				* std::sqrt(1.0 - drop) + c1};
			const double sq {std::sqrt(std::max(root, 0.0))};
			p.a = (std::sqrt(dn_lam) - sq) / drop;
			p.q = p.a != 0.0 ? sq / p.a : 0.0;
			// At normal incidence the presheath has no drop, Q = -lam_w and
			// the Debye layer goes on forever (xi_mps infinite)
			const double arg {(drop + p.q) / p.q};
			p.xi_mps = arg > 0.0 && p.lam_mps < 0.0 ? -std::log(arg) / p.a
				: std::numeric_limits<double>::infinity();

			// If the approximation stops working (a or Q not positive),
			// leave the Debye layer out
			if (!(p.a > 0.0) || !(p.q > 0.0) || !(p.xi_mps >= 0.0))
				p.debye = false;
		}
		if (!p.debye)
		{
			p.a = 0.0;
			p.q = 0.0;
			p.xi_mps = 0.0;
		}
		return p;
	}

	// potential, field, range and substeps (of a Params) are in
	// sheath_hd.h, shared with the GPU

	/**
	* Works out the sheath in front of every wall element in every time
	* frame, and which elements each plasma cell next to the wall has.
	*
	* Each element's Params come from its plasma cell's Te, Ti, n_e and B,
	* with theta from B and the element's normal at the cell's angle
	* (SurfaceElement::normal_at_cell), or from the element's own b . n on
	* a curvilinear zone, as Sputtering::Source does for the ion flux.
	*
	* A particle's distance from an element is measured across its cell:
	* the fraction of the way from the element's face to the opposite face
	* (in the computational coordinate across the face), times the cell's
	* thickness along the element's normal, taken as 2 (c - m) . n with c
	* the cell's center and m the middle of the face, in the poloidal
	* plane (the X-Y plane on a Cartesian zone, and in 3D on a curvilinear
	* zone, whose wall faces can be z faces). On a Cartesian zone, and on
	* any cell that is a rectangle in that plane, that's the exact
	* distance. Elements whose cell is thinner than 7 of the field's
	* longest scale lengths in some frame are counted (num_thin): the field
	* is cut off at the cell's far side there while still about 1e-3 of
	* its size at the wall.
	*
	* @param surface The wall surface elements.
	* @param bkg The background, with its plasma, field and geometry.
	* @param model The profile. With Model::off nothing is set up.
	* @param f_d If 0 to 1, f_D for every element (sheath_fd), in place of
	*        the one from the angle.
	* @param drop_te If above 0, the drop over Te (sheath_drop), in place
	*        of the floating drop.
	*/
	Sheath::Sheath(const Sputtering::Surface& surface,
		const Background::Background& bkg, const Model model,
		const double f_d, const double drop_te)
		: m_model {model},
		m_nframes {static_cast<int>(bkg.get_times().size())},
		m_phi_sign {bkg.get_phi_sign()}
	{
		if (model == Model::off) return;

		const Zones::Zones& zones {bkg.get_zones()};
		const auto& X {bkg.get_X()};
		const auto& Y {bkg.get_Y()};
		const auto& Z {bkg.get_Z()};
		const auto& ne {bkg.get_ne()};
		const auto& te {bkg.get_te()};
		const auto& ti {bkg.get_ti()};
		const auto& bX {bkg.get_bX()};
		const auto& bY {bkg.get_bY()};
		const auto& bZ {bkg.get_bZ()};
		const double me {bkg.get_elec_mass_amu()};
		const double mi {bkg.get_ion_mass_amu()};

		const auto& els {surface.elements()};
		const std::size_t n_elem {els.size()};
		m_elements.reserve(n_elem);
		std::vector<int> thin(n_elem, 0);
		for (std::size_t e {}; e < n_elem; ++e)
		{
			const auto& el {els[e]};
			Element s {};
			s.zone = el.zone;
			s.face = el.face;
			s.n_R = el.n_R;
			s.n_Z = el.n_Z;
			s.cartesian = el.cartesian;

			// The cell's extent across the face
			const int axis {static_cast<int>(el.face) / 2};
			const auto& grid {axis == 0 ? zones.get_grid_x(el.zone)
				: (axis == 1 ? zones.get_grid_y(el.zone)
				: zones.get_grid_z(el.zone))};
			const int idx {axis == 0 ? el.i : (axis == 1 ? el.j : el.k)};
			s.lo = grid[idx];
			s.hi = grid[idx + 1];

			// Its center in the plane of the element's (R, Z) or (X, Y)
			double cR {};
			double cZ {};
			if (el.cartesian)
			{
				const auto& gx {zones.get_grid_x(el.zone)};
				const auto& gy {zones.get_grid_y(el.zone)};
				cR = 0.5 * (gx[el.i] + gx[el.i + 1]);
				cZ = 0.5 * (gy[el.j] + gy[el.j + 1]);
			}
			else
			{
				cR = std::hypot(X(el.zone, el.i, el.j, el.k),
					Y(el.zone, el.i, el.j, el.k));
				cZ = Z(el.zone, el.i, el.j, el.k);
			}
			if (el.curvilinear)
			{
				// In 3D: the cell's center and the face's middle in
				// Cartesian, and the normal there, all in the true
				// geometry
				const double c {std::cos(el.phi_mid)};
				const double sn {std::sin(el.phi_mid)};
				const auto n {el.normal_xyz(el.phi_mid, m_phi_sign)};
				const double dX {X(el.zone, el.i, el.j, el.k)
					- el.R_mid * c};
				const double dY {Y(el.zone, el.i, el.j, el.k)
					- m_phi_sign * el.R_mid * sn};
				const double dZ {Z(el.zone, el.i, el.j, el.k) - el.Z_mid};
				s.thickness = 2.0 * std::abs(dX * n[0] + dY * n[1]
					+ dZ * n[2]);
			}
			else
			{
				s.thickness = 2.0 * std::abs((cR - el.R_mid) * el.n_R
					+ (cZ - el.Z_mid) * el.n_Z);
			}
			if (!(s.thickness > 0.0))
			{
				Errors::fatal_error("Sheath: the plasma cell of a wall "
					"element has no thickness along the element's "
					"normal.");
			}
			m_elements.push_back(s);
			m_flat.zone.push_back(s.zone);
			m_flat.face.push_back(static_cast<int>(s.face));
			m_flat.lo.push_back(s.lo);
			m_flat.hi.push_back(s.hi);
			m_flat.thickness.push_back(s.thickness);
			m_flat.n_R.push_back(s.n_R);
			m_flat.n_Z.push_back(s.n_Z);
			m_flat.cartesian.push_back(s.cartesian ? 1 : 0);
			m_flat.curvilinear.push_back(el.curvilinear ? 1 : 0);
			m_flat.n_phi.push_back(el.n_phi);
			m_flat.frame_phi.insert(m_flat.frame_phi.end(),
				el.frame_phi.begin(), el.frame_phi.end());
			m_flat.frame_c.insert(m_flat.frame_c.end(), el.frame_c.begin(),
				el.frame_c.end());
		}

		// Each plasma cell next to the wall and its elements, sorted by
		// the cell's key and then the element, so each cell's elements
		// stay in element order
		std::vector<std::pair<std::uint64_t, int>> cells {};
		for (std::size_t e {}; e < n_elem; ++e)
		{
			cells.emplace_back(cell_key(els[e].zone, els[e].i, els[e].j,
				els[e].k), static_cast<int>(e));
		}
		std::sort(cells.begin(), cells.end());
		for (const auto& [key, e] : cells)
		{
			if (m_cell_keys.empty() || m_cell_keys.back() != key)
			{
				m_cell_keys.push_back(key);
				m_cell_start.push_back(static_cast<int>(m_cell_elems.size()));
			}
			m_cell_elems.push_back(e);
		}
		m_cell_start.push_back(static_cast<int>(m_cell_elems.size()));

		// Params per frame and element
		m_params.resize(static_cast<std::size_t>(m_nframes) * n_elem);
		for (int t {}; t < m_nframes; ++t)
		for (std::size_t e {}; e < n_elem; ++e)
		{
			const auto& el {els[e]};
			const int z {el.zone};
			const auto n {el.normal_at_cell(m_phi_sign)};
			const std::array<double, 3> B {bX(z, t, el.i, el.j, el.k),
				bY(z, t, el.i, el.j, el.k), bZ(z, t, el.i, el.j, el.k)};
			const double bmag {std::sqrt(B[0] * B[0] + B[1] * B[1]
				+ B[2] * B[2])};
			// On a curvilinear (Gkeyll) element, b . n on the face itself,
			// as the source takes it (Sputtering::Source)
			const double cos_theta {el.curvilinear ? el.b_n : (bmag > 0.0
				? (B[0] * n[0] + B[1] * n[1] + B[2] * n[2]) / bmag : 1.0)};
			Params& p {m_params[t * n_elem + e]};
			p = make_params(te(z, t, el.i, el.j, el.k),
				ti(z, t, el.i, el.j, el.k), ne(z, t, el.i, el.j, el.k), bmag,
				cos_theta, me, mi, f_d, drop_te);
			// Thin: the field is still above 1e-3 of the drop per scale
			// length at the cell's far side
			if (range(p, m_model, 7.0) > m_elements[e].thickness)
			{
				thin[e] = 1;
				if (p.phi_wall < 0.0)
				{
					m_max_lost = std::max(m_max_lost, potential(p, m_model,
						m_elements[e].thickness) / p.phi_wall);
				}
			}
		}
		for (const int v : thin) m_num_thin += v;
	}

	/**
	* @name Accessors
	* The profile, the number of elements and frames, the Params of an
	* element in a frame, how many elements have a cell thinner than the
	* field's reach, and the largest fraction of the drop beyond a cell's
	* far side, which those particles don't gain.
	*/
	///@{
	Model Sheath::model() const {return m_model;}
	std::size_t Sheath::size() const {return m_elements.size();}
	int Sheath::nframes() const {return m_nframes;}
	const Params& Sheath::params(const int frame,
		const std::size_t element) const
	{
		return m_params[static_cast<std::size_t>(frame) * m_elements.size()
			+ element];
	}
	int Sheath::num_thin() const {return m_num_thin;}
	double Sheath::max_lost() const {return m_max_lost;}
	///@}

	/**
	* Finds the wall element nearest a particle in a plasma cell next to
	* the wall, and the particle's distance from it.
	*
	* @param zone Zone of the particle's cell.
	* @param i x index of the cell.
	* @param j y index of the cell.
	* @param k z index of the cell.
	* @param pos The particle's computational position (x, y, z).
	* @param element Set to the nearest element.
	* @param d Set to the distance from it along its normal (m), >= 0.
	* @return False if the cell has no wall element (nothing is set).
	*/
	bool Sheath::distance(const int zone, const int i, const int j,
		const int k, const std::array<double, 3>& pos,
		std::size_t& element, double& d) const
	{
		return ::Sheath::distance(view(), zone, i, j, k, pos.data(),
			element, d);
	}

	/**
	* The sheath field at a particle (V/m, Cartesian), to add to the
	* background's. It is 0 unless the particle's cell is next to the
	* wall; then it's the field of the nearest element along its normal.
	*
	* @param zone Zone of the particle's cell.
	* @param frame Time frame (the particle's tidx).
	* @param i x index of the cell.
	* @param j y index of the cell.
	* @param k z index of the cell.
	* @param pos The particle's computational position (x, y, z).
	* @return E (X, Y, Z).
	*/
	std::array<double, 3> Sheath::field_at(const int zone, const int frame,
		const int i, const int j, const int k,
		const std::array<double, 3>& pos) const
	{
		std::array<double, 3> E {};
		::Sheath::field_at(view(), zone, frame, i, j, k, pos.data(),
			E.data());
		return E;
	}

	/**
	* How many sub-steps a particle needs this time step so that none moves
	* it more than substep_frac of the field's local scale length.
	*
	* A particle that can't reach the field this step (or has no charge)
	* needs 1, a normal step; one that can, at least 2. Otherwise the scale length is the Debye
	* layer's (2 lambda_D for "brooks", lambda_D / a for "borodkina") if the
	* particle can reach the Debye layer this step, and the presheath's
	* (rho_s, or rho_s sin(theta)) if not. The speed it might reach is its
	* own plus what the rest of the drop could add,
	* sqrt(2 (q/m) (phi(d) - phi_wall)), so the count holds as it speeds
	* up toward the wall. The count is capped at max_substeps.
	*
	* @param zone Zone of the particle's cell.
	* @param frame Time frame (the particle's tidx).
	* @param i x index of the cell.
	* @param j y index of the cell.
	* @param k z index of the cell.
	* @param pos The particle's computational position (x, y, z).
	* @param speed The particle's speed (m/s).
	* @param q_over_m Its charge over mass (C/kg), > 0 for positive ions.
	* @param dt The time step (s).
	* @return The number of sub-steps, 1 if it needs none.
	*/
	int Sheath::substeps(const int zone, const int frame, const int i,
		const int j, const int k, const std::array<double, 3>& pos,
		const double speed, const double q_over_m, const double dt) const
	{
		return ::Sheath::substeps(view(), zone, frame, i, j, k, pos.data(),
			speed, q_over_m, dt);
	}


	/**
	* Pushes main ions (charge 1), or impurity ions (ion), through the
	* sheath in front of a flat wall, as test particles, and returns the
	* energy and angle each hits the wall with. This is what the sputtering source needs for the ions
	* that sputter (sput_impact_opt = "sheath"), and reg_sheath_angles
	* checks it against Borodkina and Tsvetkov's impact angles.
	*
	* The problem is one dimensional: the wall is the plane y = 0 with its
	* normal n = +y, B is uniform at theta from the normal and points
	* toward the wall, b = (sin theta, -cos theta, 0), and the field is
	* field(p, model, y) along n. Only y matters, so x and z aren't
	* followed.
	*
	* Each ion starts start_rho_s ion sound gyroradii from the wall, where
	* the field has died away, with a Maxwellian at Ti shifted by c_s along
	* b (the Bohm criterion at the entrance of the magnetic presheath).
	* An impurity ion of charge q and mass m (TestIon) is shifted instead
	* by u with m u^2 / 2 = q Te / 2, the presheath drop's worth, and
	* starts start_rho_s times the larger of rho_s and its own gyroradius
	* (its speed u and thermal speed over its gyrofrequency) away; its
	* time steps follow its own gyroperiod.
	* Only ions moving toward the wall along B enter the sheath, so ions
	* with v . b <= 0 are drawn again. Their share of the flux into the
	* sheath goes as v . b, which is each sample's weight: averages over
	* the ions hitting the wall should weight by it. (Unweighted, the
	* samples are the ions present at the start, as in Borodkina and
	* Tsvetkov's figure.)
	*
	* The push is the main loop's. Each time step is 1/steps_per_gyro of a
	* gyroperiod, and an ion near the wall takes the same sub-steps
	* (substeps) of the same Boris update (Boris::kick), with velocities at
	* the half steps and the same kick at the crossing, so its velocity is
	* the one it crossed the wall with (see Boris::substep_cpu). An ion
	* that goes back out past twice its starting distance, or hasn't hit
	* the wall after max_gyros gyroperiods, is lost. Ions crawling along a
	* very grazing field take longest.
	*
	* Each ion has its own random stream, (seed, ion index + 1), so the
	* result doesn't depend on the number of threads.
	*
	* @param p The sheath (make_params), with Ti, B and the ion mass.
	* @param model "brooks" or "borodkina". "off" still pushes the ions,
	*        with no field.
	* @param num_ions Number of test ions.
	* @param seed Seed for the random streams.
	* @param start_rho_s Starting distance from the wall, in rho_s.
	* @param steps_per_gyro Time steps per gyroperiod, away from the wall.
	* @param max_gyros Longest an ion is followed, in gyroperiods.
	* @param ion The test ion: a main ion by default, or an impurity ion
	*        of a given mass and charge.
	* @return The ions that hit, how many were lost, and the largest error
	*         in energy conservation as a fraction of the drop (times the
	*         charge).
	*/
	Impacts sample_impacts(const Params& p, const Model model,
		const int num_ions, const std::uint64_t seed,
		const double start_rho_s, const int steps_per_gyro,
		const int max_gyros, const TestIon& ion)
	{
		Impacts out {};
		out.num_ions = num_ions;
		const bool main_ion {ion.species == 0};
		if (p.te == 0.0 || !(p.bmag > 0.0) || !(p.ion_mass_amu > 0.0)
			|| num_ions <= 0 || (!main_ion && !(ion.mass_amu > 0.0
			&& ion.charge > 0)))
		{
			out.lost = std::max(num_ions, 0);
			return out;
		}

		// The test ion's mass, charge and drift along b into the magnetic
		// presheath (named c_s for the main ion's, the Bohm speed)
		const double mass {(main_ion ? p.ion_mass_amu : ion.mass_amu)
			* Constants::amu_to_kg};
		const double charge {main_ion ? 1.0
			: static_cast<double>(ion.charge)};
		const double q_m {charge * Constants::ev_to_j / mass};
		const double c_s {main_ion
			? std::sqrt(Constants::ev_to_j * (p.te + p.ti) / mass)
			: std::sqrt(charge * Constants::ev_to_j * p.te / mass)};
		const double v_th {std::sqrt(Constants::ev_to_j * p.ti / mass)};
		const double omega {q_m * p.bmag};
		const double dt {2.0 * Constants::pi / omega / steps_per_gyro};
		const long max_steps {static_cast<long>(max_gyros)
			* steps_per_gyro};
		const std::array<double, 3> b {std::sin(p.theta),
			-std::cos(p.theta), 0.0};
		const std::array<double, 3> bvec {p.bmag * b[0], p.bmag * b[1],
			0.0};
		const double y0 {start_rho_s * (main_ion ? p.rho_s
			: std::max(p.rho_s, std::sqrt(c_s * c_s + v_th * v_th)
			/ omega))};
		const double y_lost {2.0 * y0};
		const double phi_start {potential(p, model, y0)};
		const double drop {charge * (phi_start - p.phi_wall)};
		out.start_distance = y0;

		auto efield = [&](const double y) -> std::array<double, 3>
		{
			return {0.0, field(p, model, std::max(y, 0.0)), 0.0};
		};

		// Each ion: hit (1), lost (0), and what it hit with
		std::vector<ImpactSample> sample(num_ions);
		std::vector<int> hit(num_ions, 0);
		std::vector<double> error(num_ions, 0.0);

		#pragma omp parallel for schedule(dynamic, 16)
		for (int k = 0; k < num_ions; ++k)
		{
			pcg32 rng(seed, static_cast<std::uint64_t>(k) + 1);

			// Only ions moving toward the wall along B enter
			std::array<double, 3> v {};
			double v_par {};
			do
			{
				for (int j {}; j < 3; ++j)
					v[j] = rng.normal(0.0, v_th) + c_s * b[j];
				v_par = v[0] * b[0] + v[1] * b[1] + v[2] * b[2];
			} while (v_par <= 0.0);
			const double e_start {0.5 * mass * (v[0] * v[0] + v[1] * v[1]
				+ v[2] * v[2]) / Constants::ev_to_j};

			// Velocities at the half steps, as in the main loop
			double y {y0};
			Boris::kick(v, efield(y), bvec, q_m, -0.5 * dt);

			// The kick at the crossing gives the velocity it crossed y = 0
			// with: f is the fraction of the (sub-)step h at which it
			// crossed, and v is at the step's middle
			auto cross = [&](const double before, const double h)
			{
				const double f {std::clamp(before / (before - y), 0.0,
					1.0)};
				Boris::kick(v, efield(before), bvec, q_m, (f - 0.5) * h);
			};

			bool done {};
			for (long step {}; step < max_steps && !done; ++step)
			{
				const double speed {std::sqrt(v[0] * v[0] + v[1] * v[1]
					+ v[2] * v[2])};
				const int n {substeps(p, model, y, speed, q_m, dt)};
				if (n <= 1)
				{
					Boris::kick(v, efield(y), bvec, q_m, dt);
					const double before {y};
					y += v[1] * dt;
					if (y < 0.0)
					{
						cross(before, dt);
						hit[k] = 1;
						done = true;
					}
				}
				else
				{
					// Sub-steps of h, with v moved from t - dt/2 to
					// t - h/2 first and back to t + dt/2 at the end
					const double h {dt / n};
					Boris::kick(v, efield(y), bvec, q_m, 0.5 * (dt - h));
					for (int s {}; s < n; ++s)
					{
						Boris::kick(v, efield(y), bvec, q_m, h);
						const double before {y};
						y += v[1] * h;
						if (y < 0.0)
						{
							cross(before, h);
							hit[k] = 1;
							done = true;
							break;
						}
					}
					if (!done)
						Boris::kick(v, efield(y), bvec, q_m, -0.5 * (dt - h));
				}
				if (!done && y > y_lost) done = true;
			}
			if (hit[k] == 0) continue;

			const double speed2 {v[0] * v[0] + v[1] * v[1] + v[2] * v[2]};
			const double speed {std::sqrt(speed2)};
			ImpactSample& smp {sample[k]};
			smp.energy = 0.5 * mass * speed2 / Constants::ev_to_j;
			smp.angle = std::acos(std::min(std::abs(v[1]) / speed, 1.0))
				* 180.0 / Constants::pi;
			smp.weight = v_par;
			error[k] = drop != 0.0 ? std::abs(smp.energy - e_start - drop)
				/ std::abs(charge * p.phi_wall) : 0.0;
		}

		for (int k {}; k < num_ions; ++k)
		{
			if (hit[k] == 0)
			{
				++out.lost;
				continue;
			}
			out.hits.push_back(sample[k]);
			out.max_energy_error = std::max(out.max_energy_error, error[k]);
		}
		return out;
	}

	/**
	* An empty table of impacts for the given sheath (of D+ by default,
	* see add). Points are added
	* with add and sampled with build.
	*
	* @param model "brooks" or "borodkina", the profile the ions fall
	*        through.
	* @param elec_mass_amu Electron mass (amu).
	* @param ion_mass_amu Main ion mass (amu).
	* @param f_d The sheath_fd option (-1 for the split from the angle).
	* @param drop_te The sheath_drop option (-1 for the floating drop).
	* @param num_ions Test ions per point.
	* @param seed Seed for the points' random streams.
	*/
	ImpactTable::ImpactTable(const Model model, const double elec_mass_amu,
		const double ion_mass_amu, const double f_d, const double drop_te,
		const int num_ions, const std::uint64_t seed)
		: m_model {model}, m_me_amu {elec_mass_amu},
		m_mi_amu {ion_mass_amu}, m_f_d {f_d}, m_drop_te {drop_te},
		m_num_ions {num_ions}, m_seed {seed}
	{}

	namespace
	{
		/// Packs a point's grid indices into one key (each well within
		/// 2^20 of 0)
		std::uint64_t impact_key(const std::array<int, 3>& k)
		{
			auto u = [](int v)
				{return static_cast<std::uint64_t>(v + (1 << 20)) & 0x1fffff;};
			return (u(k[0]) << 42) | (u(k[1]) << 21) | u(k[2]);
		}

		/// A test ion's key: 0 for a main ion, otherwise from its species,
		/// charge and mass (to 1e-6 amu)
		std::uint64_t ion_key(const TestIon& ion)
		{
			if (ion.species == 0) return 0;
			const auto micro {static_cast<std::uint64_t>(std::llround(
				ion.mass_amu * 1e6))};
			return (static_cast<std::uint64_t>(ion.species) << 56)
				^ (static_cast<std::uint64_t>(ion.charge) << 48) ^ micro;
		}

		/// Mixes the bits of x (splitmix64's finalizer), for seeds
		std::uint64_t mix(std::uint64_t x)
		{
			x ^= x >> 30;
			x *= 0xbf58476d1ce4e5b9ULL;
			x ^= x >> 27;
			x *= 0x94d049bb133111ebULL;
			return x ^ (x >> 31);
		}
	}

	/**
	* The point for a wall element's sheath and a test ion, added if it's
	* new: the nearest grid point in theta, ln(Ti / Te) and
	* log2(lambda_D / rho_s), for that ion.
	* theta is held below 90 degrees by half a step, since at 90 nothing
	* reaches the wall (and nothing flows onto it along B either).
	*
	* @param p The element's sheath (make_params).
	* @param ion The test ion: D+ (the main ion) by default, or an impurity
	*        ion of a given species, mass and charge.
	* @return The point, or -1 if there's no sheath (no plasma or no
	*         field).
	*/
	int ImpactTable::add(const Params& p, const TestIon& ion)
	{
		if (p.te == 0.0 || !(p.bmag > 0.0) || !std::isfinite(p.rho_s)
			|| !(p.lambda_d > 0.0))
		{
			return -1;
		}
		const double deg {p.theta * 180.0 / Constants::pi};
		const int max_theta {static_cast<int>(std::lround(90.0 / theta_step))
			- 1};
		const std::array<int, 3> k {
			std::min(static_cast<int>(std::lround(deg / theta_step)),
				max_theta),
			static_cast<int>(std::lround(std::log(std::max(p.ti, 1e-3 * p.te)
				/ p.te) / log_ti_step)),
			static_cast<int>(std::lround(std::log2(p.lambda_d / p.rho_s)
				/ log2_lambda_step))};
		const std::pair<std::uint64_t, std::uint64_t> key {impact_key(k),
			ion_key(ion)};
		const auto it {m_index.find(key)};
		if (it != m_index.end()) return it->second;
		const int point {static_cast<int>(m_keys.size())};
		m_index.emplace(key, point);
		m_keys.push_back(k);
		m_ions.push_back(ion);
		m_built = false;
		return point;
	}

	/**
	* The grid values of a point: theta (degrees), Ti / Te and
	* lambda_D / rho_s.
	*
	* @param point A point from add.
	*/
	std::array<double, 3> ImpactTable::point_values(const int point) const
	{
		const auto& k {m_keys.at(point)};
		return {k[0] * theta_step, std::exp(k[1] * log_ti_step),
			std::exp2(k[2] * log2_lambda_step)};
	}

	/**
	* A sheath with a point's values, for sampling it. Te is 10 eV and B
	* 1 T; n_e is then whatever gives the point's lambda_D / rho_s. Any
	* other choice with the same three numbers gives the same impacts,
	* with energies in proportion to Te.
	*
	* @param point A point from add.
	*/
	Params ImpactTable::point_params(const int point) const
	{
		const auto [deg, ti_te, ratio] {point_values(point)};
		constexpr double te {10.0};
		constexpr double bmag {1.0};
		const double mi {m_mi_amu * Constants::amu_to_kg};
		const double c_s {std::sqrt(Constants::ev_to_j * te * (1.0 + ti_te)
			/ mi)};
		const double rho_s {c_s / (Constants::ev_to_j * bmag / mi)};
		const double lambda_d {ratio * rho_s};
		const double ne {Constants::eps0 * te / (Constants::ev_to_j
			* lambda_d * lambda_d)};
		return make_params(te, ti_te * te, ne, bmag,
			std::cos(deg * Constants::pi / 180.0), m_me_amu, m_mi_amu, m_f_d,
			m_drop_te);
	}

	/**
	* Samples every point not sampled yet: num_ions of its test ions
	* through its sheath (sample_impacts, which runs them in parallel),
	* with a seed of its own from its grid indices (and for an impurity
	* ion, its key), so a point's samples don't depend on which other
	* points the run has. Energies are kept over Te and the
	* weights normalized to add up to 1.
	*/
	void ImpactTable::build()
	{
		m_samples.resize(m_keys.size());

		// Each point pushes its test ions one at a time, which with many
		// points (a big wall, many frames) can take a while
		Output::Progress progress(static_cast<int>(m_keys.size()), false);
		for (std::size_t point {}; point < m_keys.size(); ++point)
		{
			progress.step("test ions through the sheath");
			if (!m_samples[point].empty()) continue;
			const Params p {point_params(static_cast<int>(point))};
			const std::uint64_t ion {ion_key(m_ions[point])};
			const std::uint64_t seed {(m_seed * 0x9e3779b97f4a7c15ULL
				^ impact_key(m_keys[point])) ^ (ion == 0 ? 0 : mix(ion))};
			Impacts r {sample_impacts(p, m_model, m_num_ions, seed, 10.0,
				100, 2000, m_ions[point])};
			m_lost += r.lost;
			m_max_energy_error = std::max(m_max_energy_error,
				r.max_energy_error);
			double w {};
			for (const auto& h : r.hits) w += h.weight;
			for (auto& h : r.hits)
			{
				h.energy /= p.te;
				h.weight = w > 0.0 ? h.weight / w : 0.0;
			}
			m_samples[point] = std::move(r.hits);
		}
		m_built = true;
	}

	/**
	* A point's test ion.
	*
	* @param point A point from add.
	*/
	const TestIon& ImpactTable::point_ion(const int point) const
	{
		return m_ions.at(point);
	}

	/// The sheath profile the ions fall through
	Model ImpactTable::model() const {return m_model;}

	/// Number of points
	std::size_t ImpactTable::size() const {return m_keys.size();}

	/// Test ions per point
	int ImpactTable::num_ions() const {return m_num_ions;}

	/// Every point has been sampled
	bool ImpactTable::built() const {return m_built;}

	/**
	* A point's samples: energy over Te, angle from the normal (degrees)
	* and weight (adding up to 1 over the point).
	*
	* @param point A point from add, after build.
	*/
	const std::vector<ImpactSample>& ImpactTable::samples(const int point)
		const
	{
		return m_samples.at(point);
	}

	/// Test ions lost over every point
	int ImpactTable::lost() const {return m_lost;}

	/// Largest energy error over every point, as a fraction of the drop
	double ImpactTable::max_energy_error() const {return m_max_energy_error;}

	/**
	* Prints the range of the drop, of f_D and of the field angle over the
	* elements and frames, as fields of the run's Wall section, and warns
	* if any element's cell is thinner than the field's reach.
	*
	* The model itself is in the Input section, so it isn't repeated.
	* Elements with no plasma (Te = 0) are left out of the ranges.
	*/
	void Sheath::print_summary() const
	{
		if (m_model == Model::off || m_params.empty()) return;
		double drop_lo {1e300}, drop_hi {}, fd_lo {1.0}, fd_hi {};
		double th_lo {1e300}, th_hi {};
		for (const Params& p : m_params)
		{
			if (p.te == 0.0) continue;
			drop_lo = std::min(drop_lo, -p.phi_wall);
			drop_hi = std::max(drop_hi, -p.phi_wall);
			fd_lo = std::min(fd_lo, p.f_d);
			fd_hi = std::max(fd_hi, p.f_d);
			th_lo = std::min(th_lo, p.theta);
			th_hi = std::max(th_hi, p.theta);
		}
		if (drop_lo > drop_hi) return;

		// f_D as a share of the drop, one number if it doesn't vary
		const std::string f_lo {Output::percent(fd_lo)};
		const std::string f_hi {Output::percent(fd_hi)};
		const double deg {180.0 / Constants::pi};
		Output::field("Sheath drop", Output::range(drop_lo, drop_hi, "V")
			+ ", " + (f_lo == f_hi ? f_lo : f_lo + " to " + f_hi)
			+ " of it in the Debye sheath");
		Output::field("B angle", Output::range(th_lo * deg, th_hi * deg,
			"degrees") + " from the normal");
		if (m_num_thin > 0)
		{
			Output::warn(Output::count(m_num_thin) + " sheath elements have "
				"a plasma cell thinner than the sheath's reach, so the field "
				"is cut off at the cell's far side, leaving out up to "
				+ Output::percent(m_max_lost) + " of the drop.");
		}
	}

	/**
	* The sheath as flat arrays, pointing into this object's own vectors,
	* for the routines shared with the GPU (sheath_hd.h).
	*
	* @return The view.
	*/
	SheathView Sheath::view() const
	{
		SheathView v {};
		v.model = m_model;
		v.nframes = m_nframes;
		v.phi_sign = m_phi_sign;
		v.n_elem = m_elements.size();
		v.zone = m_flat.zone.data();
		v.face = m_flat.face.data();
		v.lo = m_flat.lo.data();
		v.hi = m_flat.hi.data();
		v.thickness = m_flat.thickness.data();
		v.el.n = m_elements.size();
		v.el.zone = m_flat.zone.data();
		v.el.face = m_flat.face.data();
		v.el.n_R = m_flat.n_R.data();
		v.el.n_Z = m_flat.n_Z.data();
		v.el.cartesian = m_flat.cartesian.data();
		v.el.curvilinear = m_flat.curvilinear.data();
		v.el.n_phi = m_flat.n_phi.data();
		v.el.frame_phi = m_flat.frame_phi.data();
		v.el.frame_c = m_flat.frame_c.data();
		v.params = m_params.data();
		v.n_cells = m_cell_keys.size();
		v.cell_keys = m_cell_keys.data();
		v.cell_start = m_cell_start.data();
		v.cell_elems = m_cell_elems.data();
		return v;
	}

#ifdef USE_CUDA
	namespace
	{
		/// Copies n values to the current GPU, nullptr for none
		template <typename T>
		T* copy_to_gpu(const T* src, const std::size_t n)
		{
			if (n == 0 || src == nullptr) return nullptr;
			T* dst {};
			Errors::check_cuda(cudaMalloc(&dst, n * sizeof(T)),
				"Sheath::to_device");
			Errors::check_cuda(cudaMemcpy(dst, src, n * sizeof(T),
				cudaMemcpyHostToDevice), "Sheath::to_device");
			return dst;
		}

		/// Frees a device array a view points to
		template <typename T>
		void free_gpu(T*& p)
		{
			cudaFree(const_cast<std::remove_const_t<T>*>(p));
			p = nullptr;
		}
	}
#endif

	/**
	* Copies the sheath to a GPU, for the push and the near-wall sub-steps
	* there, with the same routines as the CPU (sheath_hd.h).
	*
	* @param device_id GPU to copy to.
	* @return The copy, to free with free_sheath. Without CUDA, or with
	*         the sheath off, an empty one (device_id -1, model off).
	*/
	SheathDevice Sheath::to_device(const int device_id) const
	{
		SheathDevice out {};
#ifdef USE_CUDA
		if (m_model == Model::off) return out;
		Errors::check_cuda(cudaSetDevice(device_id), "Sheath::to_device");
		const SheathView h {view()};
		SheathView& d {out.view};
		d = h;
		d.zone = copy_to_gpu(h.zone, h.n_elem);
		d.face = copy_to_gpu(h.face, h.n_elem);
		d.lo = copy_to_gpu(h.lo, h.n_elem);
		d.hi = copy_to_gpu(h.hi, h.n_elem);
		d.thickness = copy_to_gpu(h.thickness, h.n_elem);
		d.el = Sputtering::elements_to_gpu(h.el);
		d.params = copy_to_gpu(h.params, m_params.size());
		d.cell_keys = copy_to_gpu(h.cell_keys, h.n_cells);
		d.cell_start = copy_to_gpu(h.cell_start, m_cell_start.size());
		d.cell_elems = copy_to_gpu(h.cell_elems, m_cell_elems.size());
		out.device_id = device_id;
#else
		(void)device_id;
#endif
		return out;
	}

	/**
	* Frees a sheath copied to a GPU (Sheath::to_device).
	*
	* @param sheath_d The copy. Left empty.
	*/
	void free_sheath(SheathDevice& sheath_d)
	{
#ifdef USE_CUDA
		if (sheath_d.device_id < 0) return;
		cudaSetDevice(sheath_d.device_id);
		SheathView& d {sheath_d.view};
		free_gpu(d.zone);
		free_gpu(d.face);
		free_gpu(d.lo);
		free_gpu(d.hi);
		free_gpu(d.thickness);
		Sputtering::free_elements(d.el);
		free_gpu(d.params);
		free_gpu(d.cell_keys);
		free_gpu(d.cell_start);
		free_gpu(d.cell_elems);
#endif
		sheath_d = {};
	}
}
