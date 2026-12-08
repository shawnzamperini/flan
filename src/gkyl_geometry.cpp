/**
* @file gkyl_geometry.cpp
*
* @brief The geometry of a Gkeyll background (tangent and reciprocal
*        basis, Jacobian, toroidal angle) from the positions of its grid
*        nodes.
*
* Gkeyll writes the (R, Z, phi) position of every node of its
* configuration-space grid (the nodes file). The tangent basis vectors
* e_a = dr/dx^a are the derivatives of those positions along each
* computational coordinate, and the reciprocal (dual) basis and the
* Jacobian follow from them exactly:
*
*     J = e_x . (e_y x e_z),  grad x = (e_y x e_z) / J,  and cyclic.
*
* Nothing here depends on what the computational coordinates mean (z may
* be a poloidal angle or a length along the field line): only the
* positions and the grid they are given on. The positions are
* interpolated with tensor-product cubic splines through the nodes and
* differentiated there, in cylindrical components, which vary smoothly
* even where the field line turns through a radian or more in phi over a
* cell. Only at the end are the vectors turned into Cartesian ones with
* the local phi.
*
* Gkeyll's own tangent and reciprocal basis files aren't used: in some
* tokamak geometries the poloidal part of e_z has the wrong sign past the
* top of a flux surface, and the reciprocal basis is divided by |J|, so
* the two aren't dual there.
*/

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>

#include "errors.h"
#include "gkyl_geometry.h"

namespace GkylGeometry
{
	/**
	* Builds the spline for a set of knots and factors its linear system.
	*
	* With n knots and spacings h_i, the second derivatives M_i satisfy
	*
	*     h_{i-1} M_{i-1} + 2 (h_{i-1} + h_i) M_i + h_i M_{i+1}
	*         = 6 [(y_{i+1} - y_i) / h_i - (y_i - y_{i-1}) / h_{i-1}]
	*
	* at the interior knots. The not-a-knot ends make the third derivative
	* continuous across the second and the second-to-last knots, so the
	* first two and the last two cells are one cubic each. With three
	* knots the two ends would be the same condition, so M is constant
	* instead (a parabola); with two M = 0 (a line).
	*
	* @param knots Knot positions, strictly increasing.
	*/
	Spline1D::Spline1D(std::vector<double> knots)
		: m_knots {std::move(knots)}
	{
		const int n {static_cast<int>(m_knots.size())};
		for (int i {1}; i < n; ++i)
		{
			if (!(m_knots[i] > m_knots[i - 1]))
			{
				Errors::fatal_error("GkylGeometry::Spline1D: the knots "
					"must increase.");
			}
		}
		if (n < 3) return;

		std::vector<double> a(static_cast<std::size_t>(n) * n, 0.0);
		auto A = [&a, n](const int r, const int c) -> double&
			{return a[static_cast<std::size_t>(r) * n + c];};
		auto h = [this](const int i) {return m_knots[i + 1] - m_knots[i];};

		for (int i {1}; i < n - 1; ++i)
		{
			A(i, i - 1) = h(i - 1);
			A(i, i) = 2.0 * (h(i - 1) + h(i));
			A(i, i + 1) = h(i);
		}
		if (n == 3)
		{
			A(0, 0) = 1.0;  A(0, 1) = -1.0;
			A(2, 2) = 1.0;  A(2, 1) = -1.0;
		}
		else
		{
			A(0, 0) = -1.0 / h(0);
			A(0, 1) = 1.0 / h(0) + 1.0 / h(1);
			A(0, 2) = -1.0 / h(1);
			A(n - 1, n - 3) = -1.0 / h(n - 3);
			A(n - 1, n - 2) = 1.0 / h(n - 3) + 1.0 / h(n - 2);
			A(n - 1, n - 1) = -1.0 / h(n - 2);
		}

		// LU with partial pivoting (n is at most a few hundred)
		m_piv.resize(n);
		for (int k {}; k < n; ++k)
		{
			int p {k};
			for (int r {k + 1}; r < n; ++r)
			{
				if (std::abs(A(r, k)) > std::abs(A(p, k))) p = r;
			}
			m_piv[k] = p;
			if (p != k)
			{
				for (int c {}; c < n; ++c) std::swap(A(k, c), A(p, c));
			}
			for (int r {k + 1}; r < n; ++r)
			{
				A(r, k) /= A(k, k);
				for (int c {k + 1}; c < n; ++c) A(r, c) -= A(r, k) * A(k, c);
			}
		}
		m_lu = std::move(a);
	}

	/**
	* Second derivatives of the spline through the given values.
	*
	* @param y Values at the knots: y[i * stride] at knot i.
	* @param stride Distance between consecutive values in y.
	* @return M_i at each knot.
	*/
	std::vector<double> Spline1D::second_derivatives(const double* y,
		const int stride) const
	{
		const int n {static_cast<int>(m_knots.size())};
		std::vector<double> m(n, 0.0);
		if (n < 3) return m;

		auto yv = [y, stride](const int i)
			{return y[static_cast<std::ptrdiff_t>(i) * stride];};
		for (int i {1}; i < n - 1; ++i)
		{
			const double h0 {m_knots[i] - m_knots[i - 1]};
			const double h1 {m_knots[i + 1] - m_knots[i]};
			m[i] = 6.0 * ((yv(i + 1) - yv(i)) / h1 - (yv(i) - yv(i - 1)) / h0);
		}

		// Solve L U M = P rhs
		for (int k {}; k < n; ++k) std::swap(m[k], m[m_piv[k]]);
		for (int r {1}; r < n; ++r)
		{
			for (int c {}; c < r; ++c)
				m[r] -= m_lu[static_cast<std::size_t>(r) * n + c] * m[c];
		}
		for (int r {n - 1}; r >= 0; --r)
		{
			for (int c {r + 1}; c < n; ++c)
				m[r] -= m_lu[static_cast<std::size_t>(r) * n + c] * m[c];
			m[r] /= m_lu[static_cast<std::size_t>(r) * n + r];
		}
		return m;
	}

	/**
	* Value or first derivative of the spline at a point. Points past the
	* ends use the end cells' cubics.
	*
	* @param y Values at the knots: y[i * stride] at knot i.
	* @param stride Distance between consecutive values in y.
	* @param m2 Second derivatives from second_derivatives.
	* @param t Where to evaluate.
	* @param nu 0 for the value, 1 for the first derivative.
	* @return The value or derivative.
	*/
	double Spline1D::eval(const double* y, const int stride,
		const std::vector<double>& m2, const double t, const int nu) const
	{
		const int n {static_cast<int>(m_knots.size())};
		if (n == 1) return nu == 0 ? y[0] : 0.0;

		const auto it {std::upper_bound(m_knots.begin(), m_knots.end(), t)};
		const int i {std::clamp(static_cast<int>(it - m_knots.begin()) - 1,
			0, n - 2)};
		const double h {m_knots[i + 1] - m_knots[i]};
		const double a {m_knots[i + 1] - t};
		const double b {t - m_knots[i]};
		const double y0 {y[static_cast<std::ptrdiff_t>(i) * stride]};
		const double y1 {y[static_cast<std::ptrdiff_t>(i + 1) * stride]};
		const double c0 {y0 / h - m2[i] * h / 6.0};
		const double c1 {y1 / h - m2[i + 1] * h / 6.0};
		if (nu == 0)
		{
			return (m2[i] * a * a * a + m2[i + 1] * b * b * b) / (6.0 * h)
				+ c0 * a + c1 * b;
		}
		return (-m2[i] * a * a + m2[i + 1] * b * b) / (2.0 * h) - c0 + c1;
	}

	/**
	* Interpolates a 3D array along one axis with cubic splines.
	*
	* The data are values on the knots along the axis; the result has the
	* targets along it instead. Split cells (cells between knots s and
	* s + 1) break the spline in two: each side gets its own spline, and a
	* target inside a split cell is interpolated linearly between its two
	* knots. A spline through a jump in the data would ring in the cells
	* around it.
	*
	* @param data Values, row-major with dimensions dims.
	* @param[in,out] dims Dimensions of data; dims[axis] becomes the
	*        number of targets.
	* @param axis Axis to interpolate along (0, 1 or 2).
	* @param knots Coordinates of the data along the axis.
	* @param targets Coordinates to evaluate at.
	* @param nu 0 for values, 1 for first derivatives along the axis.
	* @param split_cells Cells to split the spline at.
	* @return The interpolated values, row-major with the new dims.
	*/
	std::vector<double> eval_axis(const std::vector<double>& data,
		std::array<int, 3>& dims, const int axis,
		const std::vector<double>& knots, const std::vector<double>& targets,
		const int nu, const std::vector<int>& split_cells)
	{
		const int n {static_cast<int>(knots.size())};
		if (dims[axis] != n)
		{
			Errors::fatal_error("GkylGeometry::eval_axis: " + std::to_string(n)
				+ " knots for " + std::to_string(dims[axis]) + " values.");
		}

		// The pieces between split cells, each with its own spline
		std::vector<int> splits {split_cells};
		std::sort(splits.begin(), splits.end());
		std::vector<std::pair<int, int>> pieces {};
		int first {};
		for (const int s : splits)
		{
			pieces.emplace_back(first, s);
			first = s + 1;
		}
		pieces.emplace_back(first, n - 1);
		std::vector<Spline1D> splines {};
		for (const auto& [a, b] : pieces)
		{
			splines.emplace_back(std::vector<double>(knots.begin() + a,
				knots.begin() + b + 1));
		}

		// Where each target falls: its cell, and the piece (or -1 for a
		// split cell, interpolated linearly)
		const int nt {static_cast<int>(targets.size())};
		std::vector<int> cell(nt), piece(nt);
		for (int t {}; t < nt; ++t)
		{
			const auto it {std::upper_bound(knots.begin(), knots.end(),
				targets[t])};
			cell[t] = std::clamp(static_cast<int>(it - knots.begin()) - 1, 0,
				std::max(n - 2, 0));
			piece[t] = -1;
			if (std::binary_search(splits.begin(), splits.end(), cell[t]))
				continue;
			for (std::size_t p {}; p < pieces.size(); ++p)
			{
				if (pieces[p].first <= cell[t] && cell[t] < pieces[p].second)
					piece[t] = static_cast<int>(p);
			}
			if (piece[t] < 0) piece[t] = 0;   // a single knot (n == 1)
		}

		std::array<int, 3> out_dims {dims};
		out_dims[axis] = nt;
		auto stride = [](const std::array<int, 3>& d, const int ax)
			{return ax == 2 ? 1 : ax == 1 ? d[2] : d[1] * d[2];};
		const int o0 {axis == 0 ? 1 : 0};
		const int o1 {axis == 2 ? 1 : 2};
		const int s_in {stride(dims, axis)};
		const int s_out {stride(out_dims, axis)};
		std::vector<double> out(static_cast<std::size_t>(out_dims[0])
			* out_dims[1] * out_dims[2]);

		#pragma omp parallel for collapse(2)
		for (int p = 0; p < dims[o0]; ++p)
		{
		for (int q = 0; q < dims[o1]; ++q)
		{
			const std::size_t in_base {static_cast<std::size_t>(p)
				* stride(dims, o0) + static_cast<std::size_t>(q)
				* stride(dims, o1)};
			const std::size_t out_base {static_cast<std::size_t>(p)
				* stride(out_dims, o0) + static_cast<std::size_t>(q)
				* stride(out_dims, o1)};
			const double* y {data.data() + in_base};

			std::vector<std::vector<double>> m2(pieces.size());
			for (std::size_t pc {}; pc < pieces.size(); ++pc)
			{
				m2[pc] = splines[pc].second_derivatives(
					y + static_cast<std::ptrdiff_t>(pieces[pc].first) * s_in,
					s_in);
			}

			for (int t {}; t < nt; ++t)
			{
				double v {};
				if (piece[t] < 0)
				{
					const int c {cell[t]};
					const double y0 {y[static_cast<std::ptrdiff_t>(c) * s_in]};
					const double y1 {y[static_cast<std::ptrdiff_t>(c + 1)
						* s_in]};
					const double h {knots[c + 1] - knots[c]};
					v = nu == 0 ? y0 + (y1 - y0) * (targets[t] - knots[c]) / h
						: (y1 - y0) / h;
				}
				else
				{
					const int pc {piece[t]};
					v = splines[pc].eval(y + static_cast<std::ptrdiff_t>(
						pieces[pc].first) * s_in, s_in, m2[pc], targets[t],
						nu);
				}
				out[out_base + static_cast<std::size_t>(t) * s_out] = v;
			}
		}
		}

		dims = out_dims;
		return out;
	}

	/**
	* Makes the toroidal angle of the nodes continuous over the grid.
	*
	* Gkeyll stores phi wrapped to an interval of 2 pi. Along a field line
	* (z) phi changes in one direction unless the toroidal field reverses,
	* and over a cell it can change by more than pi near X-points and
	* targets, so the nearest branch would be wrong there. Each step along
	* z is instead taken in the direction most steps go, in (-2 pi, 0] or
	* [0, 2 pi). A step of 2 pi or more can't be told apart from a smaller
	* one. Across the field lines (x and y) the steps are small, and the
	* nearest branch is taken. If phi doesn't change along z (a mirror),
	* the nearest branch is taken there too.
	*
	* @param[in,out] pos Node positions (component, x, y, z), component 2
	*        being phi, which is replaced by the continuous one.
	* @return The direction phi changes in along z: -1, 0 or +1.
	*/
	int unwrap_phi(Vectors::Vector4D<double>& pos)
	{
		constexpr double two_pi {2.0 * std::numbers::pi};
		auto nearest = [](const double d)
			{return d - two_pi * std::round(d / two_pi);};

		const int nx {pos.get_dim2()};
		const int ny {pos.get_dim3()};
		const int nz {pos.get_dim4()};

		// Direction along z: the median of the nearest-branch steps
		std::vector<double> steps {};
		for (int i {}; i < nx; ++i)
			for (int j {}; j < ny; ++j)
				for (int k {}; k < nz - 1; ++k)
					steps.push_back(nearest(pos(2, i, j, k + 1) - pos(2, i, j, k)));
		int dir {};
		if (!steps.empty())
		{
			auto mid {steps.begin() + steps.size() / 2};
			std::nth_element(steps.begin(), mid, steps.end());
			if (*mid > 1e-12) dir = 1;
			else if (*mid < -1e-12) dir = -1;
		}

		// The first z plane, continuous in x then y
		for (int i {1}; i < nx; ++i)
		{
			pos(2, i, 0, 0) = pos(2, i - 1, 0, 0)
				+ nearest(pos(2, i, 0, 0) - pos(2, i - 1, 0, 0));
		}
		for (int i {}; i < nx; ++i)
		{
			for (int j {1}; j < ny; ++j)
			{
				pos(2, i, j, 0) = pos(2, i, j - 1, 0)
					+ nearest(pos(2, i, j, 0) - pos(2, i, j - 1, 0));
			}
		}

		// Each field line from there
		for (int i {}; i < nx; ++i)
		{
			for (int j {}; j < ny; ++j)
			{
				for (int k {}; k < nz - 1; ++k)
				{
					const double raw {pos(2, i, j, k + 1) - pos(2, i, j, k)};
					double step {};
					if (dir > 0) step = raw - two_pi * std::floor(raw / two_pi);
					else if (dir < 0)
						step = raw - two_pi * std::ceil(raw / two_pi);
					else step = nearest(raw);
					pos(2, i, j, k + 1) = pos(2, i, j, k) + step;
				}
			}
		}
		return dir;
	}

	/**
	* Finds jumps in the geometry along z: cells whose poloidal length
	* (in R and Z) is much longer than that of both their neighbours.
	*
	* A jump means the nodes skip part of the field line, such as a flux
	* surface top cut off by the Gkeyll input (a zmax below it). The
	* geometry inside such a cell isn't known, and a spline through it
	* would ring in the cells around it. A cell is a jump if it is longer
	* than ratio times both neighbours (or its only neighbour) on at least
	* half the field lines.
	*
	* @param pos Node positions (component, x, y, z), with R and Z the
	*        components 0 and 1.
	* @param ratio How many times longer than its neighbours a cell must be.
	* @return The z cells (between nodes k and k + 1) that are jumps.
	*/
	std::vector<int> find_jumps(const Vectors::Vector4D<double>& pos,
		const double ratio)
	{
		const int nx {pos.get_dim2()};
		const int ny {pos.get_dim3()};
		const int ncell {pos.get_dim4() - 1};
		std::vector<int> count(std::max(ncell, 0), 0);
		if (ncell < 2) return {};

		std::vector<double> len(ncell);
		for (int i {}; i < nx; ++i)
		{
			for (int j {}; j < ny; ++j)
			{
				for (int k {}; k < ncell; ++k)
				{
					len[k] = std::hypot(pos(0, i, j, k + 1) - pos(0, i, j, k),
						pos(1, i, j, k + 1) - pos(1, i, j, k));
				}
				for (int k {}; k < ncell; ++k)
				{
					double neighbour {};
					if (k > 0) neighbour = std::max(neighbour, len[k - 1]);
					if (k < ncell - 1)
						neighbour = std::max(neighbour, len[k + 1]);
					if (len[k] > ratio * neighbour) ++count[k];
				}
			}
		}

		std::vector<int> jumps {};
		for (int k {}; k < ncell; ++k)
		{
			if (2 * count[k] >= nx * ny) jumps.push_back(k);
		}
		return jumps;
	}

	/**
	* Builds the tangent and reciprocal basis, the Jacobian and the
	* position of each of Flan's grid points from Gkeyll's nodes.
	*
	* See the file description for the method. The vectors are made in
	* cylindrical components (R, phi, Z), e_a = (dR/dx^a, R dphi/dx^a,
	* dZ/dx^a), and turned into Cartesian ones at the point's phi. The
	* reciprocal basis is divided by the signed triple product, so it is
	* the dual of the tangent basis whichever way the coordinates are
	* oriented; J is stored as its absolute value, a volume.
	*
	* @param nodes Gkeyll's node positions. Only the tokamak and mirror
	*        geometries are supported.
	* @param x Computational x coordinates of Flan's grid points.
	* @param y Computational y coordinates of Flan's grid points.
	* @param z Computational z coordinates of Flan's grid points.
	* @return The basis and positions at Flan's points.
	*/
	Basis basis_from_nodes(const Nodes& nodes, const std::vector<double>& x,
		const std::vector<double>& y, const std::vector<double>& z)
	{
		if (nodes.geometry_type != geometry_tokamak
			&& nodes.geometry_type != geometry_mirror)
		{
			Errors::fatal_error("The Gkeyll geometry type is "
				+ std::to_string(nodes.geometry_type) + ", but only the "
				"tokamak (1) and mirror (2) geometries are supported.");
		}
		const std::array<int, 3> nn {nodes.pos.get_dim2(),
			nodes.pos.get_dim3(), nodes.pos.get_dim4()};
		for (int d {}; d < 3; ++d)
		{
			if (static_cast<int>(nodes.coords[d].size()) != nn[d]
				|| nodes.pos.get_dim1() != 3)
			{
				Errors::fatal_error("The Gkeyll nodes don't match their "
					"coordinates (" + std::to_string(nn[d]) + " nodes and "
					+ std::to_string(nodes.coords[d].size()) + " coordinates "
					"along dimension " + std::to_string(d) + ").");
			}
		}

		Basis out {};
		Vectors::Vector4D<double> pos {nodes.pos};
		unwrap_phi(pos);
		out.split_cells = find_jumps(pos);
		for (int i {}; i < nn[0]; ++i)
			for (int j {}; j < nn[1]; ++j)
				for (int k {}; k + 1 < nn[2]; ++k)
				{
					out.max_dphi = std::max(out.max_dphi,
						std::abs(pos(2, i, j, k + 1) - pos(2, i, j, k)));
				}

		// How far phi turns across the y period at fixed x and z: the
		// wedge the periodic y faces are apart (see Zones::set_y_turn).
		// For the supported geometries phi = +-y + f(x, z), so it's the
		// same everywhere; the spread says if it isn't.
		{
			const double ly {nodes.coords[1].back() - nodes.coords[1].front()};
			double sum {};
			std::vector<double> turns {};
			for (int i {}; i < nn[0]; ++i)
				for (int k {}; k < nn[2]; ++k)
				{
					turns.push_back(pos(2, i, nn[1] - 1, k) - pos(2, i, 0, k));
					sum += turns.back();
				}
			const double mean {sum / static_cast<double>(turns.size())};
			for (const double t : turns)
			{
				out.dphi_dy_spread = std::max(out.dphi_dy_spread,
					std::abs(t - mean));
			}
			out.dphi_dy = ly > 0.0 ? mean / ly : 0.0;
		}

		// One component of the nodes, flattened (x, y, z)
		const std::size_t nnode {static_cast<std::size_t>(nn[0]) * nn[1]
			* nn[2]};
		auto component = [&pos, nnode](const int c)
		{
			return std::vector<double>(pos.get_data().begin() + c * nnode,
				pos.get_data().begin() + (c + 1) * nnode);
		};
		const std::array<std::vector<double>, 3> comps {component(0),
			component(1), component(2)};
		const std::array<const std::vector<double>*, 3> targets {&x, &y, &z};

		// A component at the targets, differentiated along deriv (-1: none)
		auto tensor = [&](const int c, const int deriv)
		{
			std::array<int, 3> dims {nn};
			std::vector<double> v {comps[c]};
			for (int ax {}; ax < 3; ++ax)
			{
				v = eval_axis(v, dims, ax, nodes.coords[ax], *targets[ax],
					ax == deriv ? 1 : 0, ax == 2 ? out.split_cells
					: std::vector<int> {});
			}
			return v;
		};

		const std::vector<double> R {tensor(0, -1)};
		const std::vector<double> Zp {tensor(1, -1)};
		const std::vector<double> phi {tensor(2, -1)};
		std::array<std::array<std::vector<double>, 3>, 3> d {};  // [axis][R,Z,phi]
		for (int a {}; a < 3; ++a)
			for (int c {}; c < 3; ++c) d[a][c] = tensor(c, a);

		const int nx {static_cast<int>(x.size())};
		const int ny {static_cast<int>(y.size())};
		const int nz {static_cast<int>(z.size())};
		for (auto& v : out.tang) v = Vectors::Vector4D<double>(1, nx, ny, nz);
		for (auto& v : out.recp) v = Vectors::Vector4D<double>(1, nx, ny, nz);
		out.J = Vectors::Vector4D<double>(1, nx, ny, nz);
		out.R = Vectors::Vector3D<double>(nx, ny, nz);
		out.Z = Vectors::Vector3D<double>(nx, ny, nz);
		out.phi = Vectors::Vector3D<double>(nx, ny, nz);

		using Vec3 = std::array<double, 3>;
		auto cross = [](const Vec3& u, const Vec3& v) -> Vec3
		{
			return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
				u[0] * v[1] - u[1] * v[0]};
		};

		// Whether each z target lies in a split cell
		std::vector<char> in_split(nz, 0);
		for (int k {}; k < nz; ++k)
		{
			const auto& zc {nodes.coords[2]};
			const auto it {std::upper_bound(zc.begin(), zc.end(), z[k])};
			const int c {std::clamp(static_cast<int>(it - zc.begin()) - 1, 0,
				std::max(static_cast<int>(zc.size()) - 2, 0))};
			in_split[k] = std::binary_search(out.split_cells.begin(),
				out.split_cells.end(), c);
		}

		int n_pos {};
		int n_neg {};
		int n_neg_split {};
		#pragma omp parallel for collapse(2) \
			reduction(+:n_pos,n_neg,n_neg_split)
		for (int i = 0; i < nx; ++i)
		{
		for (int j = 0; j < ny; ++j)
		{
		for (int k {}; k < nz; ++k)
		{
			const std::size_t n {(static_cast<std::size_t>(i) * ny + j) * nz
				+ k};
			const double r {R[n]};
			const double cs {std::cos(phi[n])};
			const double sn {std::sin(phi[n])};
			out.R(i, j, k) = r;
			out.Z(i, j, k) = Zp[n];
			out.phi(i, j, k) = phi[n];

			std::array<Vec3, 3> e {};
			for (int a {}; a < 3; ++a)
			{
				const double dR {d[a][0][n]};
				const double dZ {d[a][1][n]};
				const double rdphi {r * d[a][2][n]};
				e[a] = {dR * cs - rdphi * sn, dR * sn + rdphi * cs, dZ};
			}
			const Vec3 c0 {cross(e[1], e[2])};
			const double J {e[0][0] * c0[0] + e[0][1] * c0[1]
				+ e[0][2] * c0[2]};
			if (J > 0.0) ++n_pos;
			else if (J < 0.0)
			{
				++n_neg;
				if (in_split[k]) ++n_neg_split;
			}
			const std::array<Vec3, 3> g {c0, cross(e[2], e[0]),
				cross(e[0], e[1])};
			for (int a {}; a < 3; ++a)
			{
				for (int c {}; c < 3; ++c)
				{
					out.tang[3 * a + c](0, i, j, k) = e[a][c];
					out.recp[3 * a + c](0, i, j, k) = J != 0.0 ? g[a][c] / J
						: 0.0;
				}
			}
			out.J(0, i, j, k) = std::abs(J);
		}
		}
		}
		out.n_positive_J = n_pos;
		out.n_negative_J = n_neg;
		out.n_negative_J_split = n_neg_split;
		return out;
	}
}
