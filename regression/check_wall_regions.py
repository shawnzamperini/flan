#!/usr/bin/env python3
"""
Checks the wall regions regression cases (reg_wall_regions_<variant>.nc,
made by reg_wall_regions in regression/) and plots them.

Only parts of the slab wall (the line Y = -0.025 m) are tungsten, as the
wall regions file says: polygons in (X, Y), each with a coverage, one
with a range of Z, the last listed winning where they overlap. Each wall
element's coverage is the share of it inside them. The checks are:

1. The coverage. The checker works it out on its own from the regions
   saved in the output: the wall line is horizontal, so each polygon
   covers the X intervals between the points where the line crosses its
   edges, taken in pairs. The element is cut at the ends of those
   intervals and of the Z ranges, and each piece takes the coverage of
   the last region over its middle. This has to match the saved
   coverage to 1e-12.
2. The sputtered rate. Every element's rate in every frame is its ion
   flux times the yield times its area times its coverage, to 1e-12.
   The plasma is uniform, so the rate per unit covered area is the same
   on every covered element, and 0 off them. The source rate is the sum
   of the elements' mean rates.
3. Self-sputtering (cov_self, constant yield Y0 = 0.5). Every landing on
   an element sputters Y0 times its coverage, so each element's
   self-sputtered rate is Y0 c times the rate that landed on it (the
   redeposited rate; nothing is reflected), to 1e-9, and 0 on the
   uncovered elements, though atoms land there too.
4. The GPU (<variant>_gpu) against the CPU, where both ran: the same
   coverage and source rate, and the share of the source redeposited and
   self-sputtered within 4 standard deviations (binomial, from imp_num)
   plus 2%.

Usage:
    python check_wall_regions.py [directory with the .nc files]

Writes check_wall_regions.png to that directory, prints a table, and exits
with status 1 if a check failed or no outputs were found.
"""

import math
import os
import sys

import netCDF4
import numpy as np

TOL_EXACT = 1e-12   # relative, for what's computed the same way
TOL_SUM = 1e-9      # relative, for tallies added up in any order
N_SIGMA = 4.0
TOL_STAT = 0.02     # GPU against CPU, beyond the statistics
Y0 = 0.5            # self_y05.h5
VARIANTS = ["cov", "cov_self"]


def read_regions(g):
	"""
	The wall regions saved in the sputtering group's wall_regions group.

	Inputs:
	 - g (netCDF4.Group) : The sputtering group.

	Returns: the outside coverage, and a list of dicts with the region's
	coverage, phi range (or None) and vertices R, Z.
	"""
	w = g.groups["wall_regions"]
	first = w["first_vertex"][:]
	num = w["num_vertices"][:]
	R = np.asarray(w["R"][:], dtype=float)
	Z = np.asarray(w["Z"][:], dtype=float)
	regions = []
	for r in range(len(first)):
		sl = slice(int(first[r]), int(first[r]) + int(num[r]))
		phi = None
		if int(w["has_phi"][r]):
			phi = (float(w["phi_lo"][r]), float(w["phi_hi"][r]))
		regions.append({"coverage": float(w["coverage"][r]), "phi": phi,
			"R": R[sl], "Z": Z[sl]})
	return float(w.getncattr("outside")), regions


def line_intervals(region, y):
	"""
	The X intervals of the horizontal line Y = y inside a polygon: where
	the line crosses its edges, sorted and taken in pairs. The line must
	not pass through a vertex.

	Inputs:
	 - region (dict) : The region, with vertices R, Z.
	 - y (float)     : Y of the line.

	Returns: a list of (x_lo, x_hi).
	"""
	R, Z = region["R"], region["Z"]
	n = len(R)
	xs = []
	for i in range(n):
		j = (i + 1) % n
		if (Z[i] < y) != (Z[j] < y):
			xs.append(R[i] + (y - Z[i]) * (R[j] - R[i]) / (Z[j] - Z[i]))
	xs.sort()
	return list(zip(xs[0::2], xs[1::2]))


def coverage(outside, regions, x0, x1, y, z0, z1):
	"""
	The coverage of a wall element from X = x0 to x1 at Y = y, over Z =
	z0 to z1 (a Cartesian zone: the Z ranges don't repeat).

	Returns: the coverage, 0 to 1.
	"""
	x0, x1 = min(x0, x1), max(x0, x1)
	z0, z1 = min(z0, z1), max(z0, z1)
	inside = [line_intervals(r, y) for r in regions]
	xc = {x0, x1}
	zc = {z0, z1}
	for r, iv in zip(regions, inside):
		for a, b in iv:
			xc.update(v for v in (a, b) if x0 < v < x1)
		if r["phi"] is not None:
			zc.update(v for v in r["phi"] if z0 < v < z1)
	xc, zc = sorted(xc), sorted(zc)
	total = 0.0
	for xa, xb in zip(xc[:-1], xc[1:]):
		for za, zb in zip(zc[:-1], zc[1:]):
			xm, zm = 0.5 * (xa + xb), 0.5 * (za + zb)
			c = outside
			for r, iv in reversed(list(zip(regions, inside))):
				in_x = any(a <= xm < b for a, b in iv)
				in_z = r["phi"] is None or r["phi"][0] <= zm < r["phi"][1]
				if in_x and in_z:
					c = r["coverage"]
					break
			total += c * (xb - xa) * (zb - za)
	return total / ((x1 - x0) * (z1 - z0))


class Run:
	"""
	What the checks need from one output file.
	"""
	def __init__(self, path):
		with netCDF4.Dataset(path) as f:
			g = f.groups["sputtering"]
			get = lambda name: np.asarray(g[name][:], dtype=float)
			self.coverage = get("coverage")
			self.R0, self.Z0 = get("R0"), get("Z0")
			self.R1, self.Z1 = get("R1"), get("Z1")
			self.phi_min, self.phi_max = get("phi_min"), get("phi_max")
			self.i = np.asarray(g["i"][:], dtype=int)
			self.k = np.asarray(g["k"][:], dtype=int)
			self.area = get("area")
			self.flux = get("flux")
			self.yld = get("yield")
			self.rate = get("rate")
			self.mean = get("source_mean")
			self.redep = get("redeposited")
			self.source = float(g.getncattr("source_rate"))
			self.redep_total = float(g.getncattr("redeposited_total"))
			self.self_rate = get("self_sputtered") \
				if "self_sputtered" in g.variables else None
			self.self_total = float(g.getncattr("self_sputtered_total")) \
				if "self_sputtered_total" in g.ncattrs() else None
			self.outside, self.regions = read_regions(g)
			self.imp_num = int(f.groups["input"]["imp_num"][:])


def check(run, name, failures):
	"""
	Checks 1 to 3 on one run, printing a line per check.
	"""
	def report(what, ok, detail):
		print("  {:<34} {:<28} {}".format(what, detail,
			"ok" if ok else "FAILED"))
		if not ok:
			failures.append("{}: {}".format(name, what))

	# 1. Coverage, worked out here
	mine = np.array([coverage(run.outside, run.regions, run.R0[e],
		run.R1[e], run.Z0[e], run.phi_min[e], run.phi_max[e])
		for e in range(len(run.coverage))])
	err = np.max(np.abs(mine - run.coverage))
	report("coverage against the regions", err < TOL_EXACT,
		"max error {:.1e}".format(err))
	partial = np.sum((run.coverage > 0) & (run.coverage < 1))
	report("partly covered elements", partial > 0,
		"{} of {}".format(partial, len(run.coverage)))

	# 2. The rate
	want = run.flux * run.yld * run.area[None, :] * run.coverage[None, :]
	scale = np.max(np.abs(want))
	err = np.max(np.abs(run.rate - want)) / scale
	report("rate = flux Y area c", err < TOL_EXACT,
		"max error {:.1e}".format(err))
	cov = run.coverage > 0
	per_area = run.mean[cov] / (run.area[cov] * run.coverage[cov])
	spread = (per_area.max() - per_area.min()) / per_area.mean()
	report("rate per covered area uniform", spread < TOL_SUM,
		"spread {:.1e}".format(spread))
	report("nothing off uncovered elements", np.all(run.mean[~cov] == 0),
		"{} uncovered".format(np.sum(~cov)))
	err = abs(run.mean.sum() - run.source) / run.source
	report("source = sum of element rates", err < TOL_EXACT,
		"error {:.1e}".format(err))

	# 3. Self-sputtering
	if run.self_rate is not None:
		want = Y0 * run.coverage * run.redep
		err = np.max(np.abs(run.self_rate - want)) / np.max(want)
		report("self = Y0 c redeposited", err < TOL_SUM,
			"max error {:.1e}".format(err))
		landed_off = run.redep[~cov].sum() / run.redep.sum()
		report("none off uncovered elements", np.all(run.self_rate[~cov]
			== 0) and landed_off > 0, "{:.0%} landed there".format(
			landed_off))
		err = abs(run.self_rate.sum() - run.self_total) / run.self_total
		report("self total = sum", err < TOL_SUM,
			"error {:.1e}".format(err))
	return mine


def compare_gpu(cpu, gpu, name, failures):
	"""
	Check 4: the GPU run against the CPU one.
	"""
	def report(what, ok, detail):
		print("  {:<34} {:<28} {}".format(what, detail,
			"ok" if ok else "FAILED"))
		if not ok:
			failures.append("{}: {}".format(name, what))

	report("same coverage", np.array_equal(cpu.coverage, gpu.coverage), "")
	err = abs(gpu.source - cpu.source) / cpu.source
	report("same source rate", err < TOL_EXACT, "error {:.1e}".format(err))

	def share(a_c, a_g, what):
		p_c, p_g = a_c / cpu.source, a_g / gpu.source
		p = 0.5 * (p_c + p_g)
		sigma = math.sqrt(max(p * (1 - p), 0.0) * (1.0 / cpu.imp_num
			+ 1.0 / gpu.imp_num))
		ok = abs(p_c - p_g) <= N_SIGMA * sigma + TOL_STAT * p
		report(what, ok, "CPU {:.3f}, GPU {:.3f}".format(p_c, p_g))

	share(cpu.redep_total, gpu.redep_total, "share redeposited")
	if cpu.self_total is not None:
		share(cpu.self_total, gpu.self_total, "share self-sputtered")


def plot(runs, directory):
	"""
	The coverage of each element on the wall (X along, Z across), and the
	mean rate per unit area, of the first run, with the regions' outlines
	on the wall dashed.
	"""
	import matplotlib
	matplotlib.use("Agg")
	import matplotlib.pyplot as plt
	name, run = next(iter(runs.items()))
	ni, nk = run.i.max() + 1, run.k.max() + 1
	cov = np.zeros((nk, ni))
	rate = np.zeros((nk, ni))
	cov[run.k, run.i] = run.coverage
	rate[run.k, run.i] = run.mean / run.area
	extent = [run.R0.min(), run.R1.max(), run.phi_min.min(),
		run.phi_max.max()]
	fig, axes = plt.subplots(1, 2, figsize=(10, 4))
	for ax, data, title in zip(axes, [cov, rate], ["Coverage",
		"Sputtered (atoms m$^{-2}$ s$^{-1}$)"]):
		im = ax.imshow(data, origin="lower", extent=extent, aspect="auto")
		fig.colorbar(im, ax=ax)
		for r in run.regions:
			for a, b in line_intervals(r, run.Z0[0]):
				lo, hi = r["phi"] if r["phi"] is not None \
					else (extent[2], extent[3])
				ax.plot([a, b, b, a, a], [lo, lo, hi, hi, lo], "w--", lw=1)
		ax.set_xlim(extent[0], extent[1])
		ax.set_ylim(extent[2], extent[3])
		ax.set_xlabel("X (m)")
		ax.set_ylabel("Z (m)")
		ax.set_title(title)
	fig.suptitle("reg_wall_regions_{}".format(name))
	fig.tight_layout()
	path = os.path.join(directory, "check_wall_regions.png")
	fig.savefig(path, dpi=120)
	print("Wrote {}".format(path))


def main():
	directory = sys.argv[1] if len(sys.argv) > 1 else "."
	runs = {}
	for v in VARIANTS:
		for suffix in ["", "_gpu"]:
			path = os.path.join(directory,
				"reg_wall_regions_{}{}.nc".format(v, suffix))
			if os.path.exists(path):
				runs[v + suffix] = Run(path)
	if not runs:
		print("No reg_wall_regions_*.nc files in {}".format(directory))
		return 1

	failures = []
	for name, run in runs.items():
		print("{}:".format(name))
		check(run, name, failures)
	for v in VARIANTS:
		if v in runs and v + "_gpu" in runs:
			print("{}_gpu against {}:".format(v, v))
			compare_gpu(runs[v], runs[v + "_gpu"], v + "_gpu", failures)
	plot(runs, directory)

	if failures:
		print("\nFAILED: " + "; ".join(failures))
		return 1
	print("\nAll checks passed.")
	return 0


if __name__ == "__main__":
	sys.exit(main())
