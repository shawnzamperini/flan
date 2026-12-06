/**
* @file anom_diffusion.cpp
*
* @brief Anomalous cross-field diffusion: the per-cell fields and the CPU
*        step (see anom_diffusion.h).
*/

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <omp.h>
#include <vector>

#include "anom_diffusion.h"
#include "errors.h"
#include "output.h"
#include "zones.h"

#ifdef USE_CUDA
#include <cuda_runtime.h>
#endif

namespace AnomDiffusion
{
	namespace
	{
		using Mat3 = std::array<std::array<double, 3>, 3>;

		/**
		* First of the (up to) three points used for a derivative at point
		* i of n: i - 1 inside, the first or last three at the ends.
		*/
		int stencil_start(const int n, const int i)
			{return n < 3 ? 0 : std::clamp(i - 1, 0, n - 3);}

		/**
		* Derivative at x[i] of the quadratic through three points of a
		* sorted, possibly uneven, grid, starting at stencil_start(n, i),
		* so it's second order everywhere. With n = 2 it's the slope
		* between the two points, and with n = 1 it's 0.
		*
		* @param x The grid (n values).
		* @param n Number of points.
		* @param i Where to take the derivative.
		* @param f Values at the stencil's points (min(n, 3) values).
		* @return df/dx at x[i].
		*/
		double deriv(const double* x, const int n, const int i,
			const double* f)
		{
			if (n < 2) return 0.0;
			if (n == 2) return (f[1] - f[0]) / (x[1] - x[0]);
			const int a {stencil_start(n, i)};
			const double xa {x[a]}, xb {x[a + 1]}, xc {x[a + 2]};
			const double xi {x[i]};
			return f[0] * (2.0 * xi - xb - xc) / ((xa - xb) * (xa - xc))
				+ f[1] * (2.0 * xi - xa - xc) / ((xb - xa) * (xb - xc))
				+ f[2] * (2.0 * xi - xa - xb) / ((xc - xa) * (xc - xb));
		}

		/**
		* The derivative of an axisymmetric tensor field's Cartesian
		* components with respect to the toroidal angle z. Moving by dz
		* turns the field about Z by phi_sign dz, so T -> R T R^T with R the
		* rotation, and dT/dz = phi_sign (G T - T G) with G its generator,
		* [[0, -1, 0], [1, 0, 0], [0, 0, 0]]. Exact, so it needs no
		* neighbors in z: it works for one toroidal plane, and doesn't
		* reach across a wedge's periodic faces.
		*/
		Mat3 dtensor_dphi(const Mat3& T, const double phi_sign)
		{
			Mat3 d {};
			for (int j {}; j < 3; ++j)
			{
				// (G T)_0j = -T_1j, (G T)_1j = T_0j, (G T)_2j = 0
				// (T G)_i0 = T_i1, (T G)_i1 = -T_i0, (T G)_i2 = 0
				const double GT[3] {-T[1][j], T[0][j], 0.0};
				for (int i {}; i < 3; ++i)
				{
					const double TG {j == 0 ? T[i][1]
						: j == 1 ? -T[i][0] : 0.0};
					d[i][j] = phi_sign * (GT[i] - TG);
				}
			}
			return d;
		}
	}

	bool enabled(const Options::Options& opts)
	{
		return opts.imp_anom_diff_rad() > 0.0
			|| opts.imp_anom_diff_binorm() > 0.0;
	}

	Diffusion::Diffusion(const Background::Background& bkg,
		const Options::Options& opts, const bool report)
		: m_D_r {opts.imp_anom_diff_rad()},
		m_D_b {opts.imp_anom_diff_binorm()}
	{
		build(bkg);

		if (!report) return;

		// The coefficients are in the Input section, so this is the check
		// that matters: the rms step against the cells it crosses
		Output::section("Anomalous diffusion");
		const double dt {opts.imp_time_step()};
		const auto step = [dt](const std::string& name, const double D,
			const double width)
		{
			if (!(D > 0.0)) return;
			const double sigma {std::sqrt(2.0 * D * dt)};
			std::string name_cap {name};
			name_cap[0] = static_cast<char>(std::toupper(name_cap[0]));
			Output::field(name_cap, "rms step " + Output::num(sigma, "m")
				+ " per time step, " + Output::percent(sigma / width)
				+ " of the smallest cell width along it ("
				+ Output::num(width, "m") + ")");
			if (sigma > 0.1 * width)
			{
				Output::warn("The " + name + " diffusion step is above a "
					"tenth of the smallest cell width along it, so the "
					"directions and the geometric drift may not hold over a "
					"step there. Lower imp_time_step.");
			}
		};
		step("radial", m_D_r, m_min_width_r);
		step("binormal", m_D_b, m_min_width_b);

		if (m_num_no_dirs > 0)
		{
			Output::warn(Output::count(m_num_no_dirs) + " cells have no B, "
				"or no gradient of the radial coordinate, so there's no "
				"anomalous diffusion in them.");
		}
		if (opts.bkg_source() == "gkeyll")
		{
			Output::warn("Gkeyll backgrounds are turbulent, so they already "
				"carry impurities across the field, and anomalous diffusion "
				"adds to that. It's meant for steady backgrounds.");
		}
	}

	/**
	* Works out the fields in every cell (see Diffusion).
	*
	* The geometric drift is div(T) for T = r r (and b x r b x r), in
	* Cartesian components V_i = sum_j dT_ij/dX_j. A random walk with step
	* covariance 2 D T dt gives dn/dt = d_i d_j (D T_ij n), which is
	* div(D T grad n) + div(n D div(T)); the drift D div(T) cancels the
	* second part, leaving the diffusion equation. By the chain rule,
	* dT_ij/dX_j = sum_c (dc/dX_j) dT_ij/dc over the coordinates c, with
	* dT/dc from second-order differences of the cell-center values along
	* the zone, except along a toroidal angle (Zones::is_toroidal), where
	* the geometry is axisymmetric and dtensor_dphi gives it exactly.
	* Differences stop at a zone's edges (one-sided there), so the drift
	* isn't taken across zone faces.
	*/
	void Diffusion::build(const Background::Background& bkg)
	{
		const Zones::Zones& zones {bkg.get_zones()};
		for (auto& f : m_fields)
		{
			f = Vectors::ZonedVector<double>(1, zones.get_nx_all(),
				zones.get_ny_all(), zones.get_nz_all(), zones.get_ghost());
		}
		const double phi_sign {bkg.get_phi_sign()};
		const int coord {bkg.get_radial_coord()};

		m_min_width_r = std::numeric_limits<double>::infinity();
		m_min_width_b = std::numeric_limits<double>::infinity();
		m_num_no_dirs = 0;

		for (int zone {}; zone < zones.get_nzones(); ++zone)
		{
			const int n[3] {zones.get_nx(zone), zones.get_ny(zone),
				zones.get_nz(zone)};
			const auto cell = [&](int i, int j, int k)
				{return (static_cast<std::size_t>(i) * n[1] + j) * n[2] + k;};
			const std::size_t ncells {static_cast<std::size_t>(n[0]) * n[1]
				* n[2]};

			// Directions and reciprocal basis in each cell
			std::vector<std::array<double, 3>> r_hat(ncells), b_hat(ncells);
			std::vector<std::array<double, 9>> recp(ncells);
			std::vector<char> ok(ncells);
			for (int i {}; i < n[0]; ++i)
			for (int j {}; j < n[1]; ++j)
			for (int k {}; k < n[2]; ++k)
			{
				const std::size_t c {cell(i, j, k)};
				recp[c] = {bkg.get_dxdX()(zone, i, j, k),
					bkg.get_dxdY()(zone, i, j, k), bkg.get_dxdZ()(zone, i, j, k),
					bkg.get_dydX()(zone, i, j, k), bkg.get_dydY()(zone, i, j, k),
					bkg.get_dydZ()(zone, i, j, k), bkg.get_dzdX()(zone, i, j, k),
					bkg.get_dzdY()(zone, i, j, k), bkg.get_dzdZ()(zone, i, j, k)};
				const double b[3] {bkg.get_bX()(zone, 0, i, j, k),
					bkg.get_bY()(zone, 0, i, j, k),
					bkg.get_bZ()(zone, 0, i, j, k)};
				double grad[3];
				coord_gradient(recp[c].data(), coord, grad);
				ok[c] = radial_dirs(b, grad, r_hat[c].data(),
					b_hat[c].data());
				if (!ok[c]) ++m_num_no_dirs;
			}

			// The two tensors, r r and (b x r)(b x r), in each cell
			const auto outer = [](const std::array<double, 3>& v)
			{
				Mat3 T {};
				for (int a {}; a < 3; ++a)
					for (int b {}; b < 3; ++b) T[a][b] = v[a] * v[b];
				return T;
			};
			std::array<std::vector<Mat3>, 2> T {std::vector<Mat3>(ncells),
				std::vector<Mat3>(ncells)};
			for (std::size_t c {}; c < ncells; ++c)
			{
				T[0][c] = outer(r_hat[c]);
				T[1][c] = outer(b_hat[c]);
			}

			// Interior centers of each coordinate
			std::array<std::vector<double>, 3> centers {};
			for (int d {}; d < 3; ++d)
			{
				centers[d].resize(n[d]);
				for (int m {}; m < n[d]; ++m)
					centers[d][m] = zones.center(zone, d, m);
			}
			const bool toroidal {zones.is_toroidal(zone)};
			const Zones::ZonesView& zv {zones.view()};

			for (int i {}; i < n[0]; ++i)
			for (int j {}; j < n[1]; ++j)
			for (int k {}; k < n[2]; ++k)
			{
				const std::size_t c {cell(i, j, k)};
				const auto& rc {recp[c]};
				const int idx[3] {i, j, k};

				// Computational components of a Cartesian vector
				const auto comp = [&rc](const double* v, const int d)
				{
					return rc[3 * d] * v[0] + rc[3 * d + 1] * v[1]
						+ rc[3 * d + 2] * v[2];
				};

				// div(T) for each tensor, in Cartesian components
				double V[2][3] {};
				for (int t {}; t < 2; ++t)
				{
					if (!ok[c]) break;
					for (int d {}; d < 3; ++d)
					{
						// dT/d(coordinate d) at this cell
						Mat3 dT {};
						if (d == 2 && toroidal)
						{
							dT = dtensor_dphi(T[t][c], phi_sign);
						}
						else
						{
							// The stencil's cells along d
							const int s0 {stencil_start(n[d], idx[d])};
							const int np {std::min(n[d], 3)};
							const Mat3* Ts[3] {};
							for (int m {}; m < np; ++m)
							{
								int ijk[3] {i, j, k};
								ijk[d] = s0 + m;
								Ts[m] = &T[t][cell(ijk[0], ijk[1], ijk[2])];
							}
							for (int a {}; a < 3; ++a)
							for (int b {}; b < 3; ++b)
							{
								double f[3] {};
								for (int m {}; m < np; ++m) f[m] = (*Ts[m])[a][b];
								dT[a][b] = deriv(centers[d].data(), n[d],
									idx[d], f);
							}
						}

						// V_a += sum_b (dc_d/dX_b) dT_ab/dc_d
						for (int a {}; a < 3; ++a)
							for (int b {}; b < 3; ++b)
								V[t][a] += rc[3 * d + b] * dT[a][b];
					}
				}

				const double* vecs[4] {r_hat[c].data(), b_hat[c].data(),
					V[0], V[1]};
				for (int q {}; q < 4; ++q)
				{
					for (int d {}; d < 3; ++d)
					{
						m_fields[3 * q + d](zone, i, j, k) = ok[c]
							? comp(vecs[q], d) : 0.0;
					}
				}

				// Cell width along each direction: the distance along it
				// that crosses the cell in whichever coordinate it changes
				// fastest
				if (!ok[c]) continue;
				double rate_r {}, rate_b {};
				for (int d {}; d < 3; ++d)
				{
					const double* e {Zones::zone_edges(zv, zone, d)};
					const double w {e[idx[d] + 1] - e[idx[d]]};
					rate_r = std::max(rate_r, std::abs(comp(vecs[0], d)) / w);
					rate_b = std::max(rate_b, std::abs(comp(vecs[1], d)) / w);
				}
				if (rate_r > 0.0)
					m_min_width_r = std::min(m_min_width_r, 1.0 / rate_r);
				if (rate_b > 0.0)
					m_min_width_b = std::min(m_min_width_b, 1.0 / rate_b);
			}
		}

		// Ghost cells, so interpolation carries on into the next zone.
		// The components are scalars under a wedge's rotation, and crossing
		// a face only shifts a coordinate by a constant (see
		// Zones::fill_ghosts), so they're copied as they are.
		for (auto& f : m_fields) zones.fill_ghosts(f);
	}

	DiffusionView Diffusion::view() const
	{
		DiffusionView v {};
		for (int n {}; n < num_fields; ++n)
			v.f[n] = m_fields[n].get_data().data();
		v.D_r = m_D_r;
		v.D_b = m_D_b;
		return v;
	}

	const Vectors::ZonedVector<double>& Diffusion::field(const int n) const
	{
		if (n < 0 || n >= num_fields)
		{
			Errors::fatal_error("AnomDiffusion::Diffusion::field: no field "
				+ std::to_string(n) + ".");
		}
		return m_fields[n];
	}

	double Diffusion::D_r() const {return m_D_r;}
	double Diffusion::D_b() const {return m_D_b;}
	double Diffusion::min_width_r() const {return m_min_width_r;}
	double Diffusion::min_width_b() const {return m_min_width_b;}
	long long Diffusion::num_no_dirs() const {return m_num_no_dirs;}

	void Diffusion::step_cpu(Slots::Slots& slots,
		const Background::Background& bkg, const double dt,
		std::vector<pcg32>& rngs) const
	{
		const DiffusionView d {view()};
		const Zones::ZonesView& zv {bkg.get_zones().view()};
		const bool draw_r {m_D_r > 0.0};
		const bool draw_b {m_D_b > 0.0};

		#pragma omp parallel
		{
			pcg32& rng {rngs[omp_get_thread_num()]};

			#pragma omp for
			for (int i = 0; i < slots.N(); ++i)
			{
				// Dead particles and neutrals don't diffuse
				if (slots.state()[i] || slots.q()[i] == 0) continue;

				const double xi_r {draw_r ? rng.normal(0.0, 1.0) : 0.0};
				const double xi_b {draw_b ? rng.normal(0.0, 1.0) : 0.0};
				double dc[3];
				step_one(d, zv, slots.zone()[i], slots.x()[i], slots.y()[i],
					slots.z()[i], dt, xi_r, xi_b, dc);
				slots.set_x(i, slots.x()[i] + dc[0]);
				slots.set_y(i, slots.y()[i] + dc[1]);
				slots.set_z(i, slots.z()[i] + dc[2]);
			}
		}
	}

	std::size_t Diffusion::device_bytes() const
	{
		std::size_t n {};
		for (const auto& f : m_fields) n += f.get_data().size();
		return n * sizeof(GpuReal);
	}

	DiffusionDevice Diffusion::to_device(const int device_id) const
	{
		DiffusionDevice out {};
#ifdef USE_CUDA
		Errors::check_cuda(cudaSetDevice(device_id),
			"AnomDiffusion::Diffusion::to_device");
		out.view.D_r = m_D_r;
		out.view.D_b = m_D_b;
		for (int n {}; n < num_fields; ++n)
		{
			// Converted to GpuReal (gpu_real.h) on the host
			const auto& data {m_fields[n].get_data()};
			const std::vector<GpuReal> conv(data.begin(), data.end());
			GpuReal* dst {};
			Errors::check_cuda(cudaMalloc(&dst, conv.size()
				* sizeof(GpuReal)), "AnomDiffusion::Diffusion::to_device");
			Errors::check_cuda(cudaMemcpy(dst, conv.data(),
				conv.size() * sizeof(GpuReal), cudaMemcpyHostToDevice),
				"AnomDiffusion::Diffusion::to_device");
			out.view.f[n] = dst;
		}
		out.device_id = device_id;
#else
		(void)device_id;
#endif
		return out;
	}

	/**
	* Frees fields copied to a GPU (Diffusion::to_device).
	*
	* @param diffusion_d The copy. Left empty.
	*/
	void free_diffusion(DiffusionDevice& diffusion_d)
	{
#ifdef USE_CUDA
		if (diffusion_d.device_id < 0) return;
		cudaSetDevice(diffusion_d.device_id);
		for (auto& p : diffusion_d.view.f)
		{
			cudaFree(const_cast<GpuReal*>(p));
			p = nullptr;
		}
#endif
		diffusion_d = {};
	}
}
