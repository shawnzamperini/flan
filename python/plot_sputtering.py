"""
Summarizes and plots a Flan run with imp_source_opt = "sputter": where the
wall is eroded and where the sputtered atoms come back, how quickly and in
what charge state, and where the impurity ends up.

It reads the run's netCDF file (the sputtering group, and the zones for the
impurity inventory) and prints:

 - the sputtered source, the share redeposited, and what happened to the
   particles (fates);
 - with wall regions, the wall area made of the impurity;
 - with impurity ions sputtering the wall too (sput_proj_*), each
   projectile's share of the source and its mean charge;
 - what the redeposited atoms hit the wall with, and with self-sputtering
   (sput_self = "on") the self-sputtered rate, the multiplication and the
   generations;
 - the mean time a particle was followed, and the impurity inventory per
   zone and away from the divertor, checked against source x time;

and plots:

 - the gross erosion and net erosion per unit area along the wall in the
   (R, Z) plane, summed over the toroidal cells (gross counting the
   self-sputtered atoms too, when there are any);
 - the same along each target, against the distance along it, with the
   sputtered, self-sputtered and redeposited rates, and what each
   projectile sputters (for runs with at most 8 targets, such as HERMES;
   a SOLEDGE3X staircase has too many pieces);
 - how long after being sputtered the redeposited atoms landed, with the
   gyroperiod of a singly charged ion at the strongest source marked;
 - their charge when they landed;
 - with impurity projectiles, their charge states at the wall and (with
   sput_impact_opt = "sheath") the energies of the ions that sputter;
 - with wall regions (sput_wall_regions), the coverage along the wall,
   with the regions drawn over it and over the erosion maps.

Usage from the command line:

	python plot_sputtering.py s3x_example.nc
	python plot_sputtering.py s3x_example.nc --mesh /path/to/mesh_S3X.h5 --save run1

or from Python:

	from plot_sputtering import load_run, print_summary, plot_all
	run = load_run("s3x_example.nc")
	print_summary(run)
	plot_all(run)

The inventory away from the divertor assumes a single null: it's the part
above the X-point for a lower single null, whose height is taken as the
lowest corner of the core zones (the zones with a core face), or below it
for an upper single null (--upper), using their highest corner.
"""

import argparse

import matplotlib.pyplot as plt
import netCDF4
import numpy as np
from matplotlib.colors import LogNorm, SymLogNorm

# Elementary charge (C) and atomic mass unit (kg)
EV = 1.602176634e-19
AMU = 1.66053906660e-27

# Symbols of the light impurities likely to sputter the wall, for labels
SYMBOLS = {2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O",
	9: "F", 10: "Ne", 18: "Ar", 36: "Kr", 54: "Xe", 74: "W"}


def projectile_name(run, p):
	"""
	A label for projectile p of a run: "background ions" for the first,
	else its symbol (or Z) and its concentration and charge option.

	Inputs
	 - run (dict) : From load_run.
	 - p (int)    : Index along the projectile dimension.
	"""
	if p == 0:
		return "background ions"
	z = int(run["proj_atom_num"][p])
	q = int(run["proj_charge_opt"][p])
	return "{} ({:.3g}% of ne, {})".format(SYMBOLS.get(z, "Z = {}".format(z)),
		100 * float(run["proj_conc"][p]),
		"coronal" if q == 0 else "{}+".format(q))


def num_projectiles(run):
	"""
	How many projectiles sputtered the wall (1, the background ions, for
	runs without sput_proj_* or from before they were saved).
	"""
	return len(run["proj_atom_num"]) if "proj_atom_num" in run else 1


def load_run(nc_path):
	"""
	Loads what the summary and plots need from a Flan output file.

	Inputs
	 - nc_path (str) : Flan output file from a run with
	                   imp_source_opt = "sputter".

	Returns a dictionary with the sputtering group's variables and
	attributes, the run's time step, number of particles and impurity
	mass, and per zone the impurity density averaged over the run, the
	cell volumes, the cell-center Z, the number of time steps recorded and
	|B| in the first frame.

	Each frame's nz is the density near that frame's time, the average
	over the times nearer to it than to any other frame. The run average
	weights each frame by the length of that window.
	"""
	run = {}
	with netCDF4.Dataset(nc_path) as nc:
		if "sputtering" not in nc.groups:
			raise ValueError("{} has no sputtering group. Run with "
				"imp_source_opt = \"sputter\".".format(nc_path))
		g = nc["sputtering"]
		for name in g.variables:
			run[name] = g[name][:]
		run["attrs"] = {a: g.getncattr(a) for a in g.ncattrs()}
		run["wall_regions"] = read_wall_regions(g)

		inp = nc["input"]
		run["dt"] = float(np.ravel(inp["imp_time_step"][:])[0])
		run["imp_num"] = int(np.ravel(inp["imp_num"][:])[0])
		run["mass_amu"] = float(np.ravel(inp["imp_mass_amu"][:])[0])

		# Zones with a core face (code -2), for the X-point height
		faces = nc["zones"]["faces"][:]
		nzones = faces.shape[1]
		run["core_zones"] = [z + 1 for z in range(nzones)
			if (faces[:, z] == -2).any()]

		# Each frame's window: half way to its neighbors, and to the ends
		times = np.asarray(nc["geometry"]["time"][:], dtype=float)
		if len(times) > 1:
			mids = 0.5 * (times[1:] + times[:-1])
			lo = np.concatenate([[times[0]], mids])
			hi = np.concatenate([mids, [times[-1]]])
			window = hi - lo
		else:
			window = np.ones(1)
		w = window / window.sum()

		# Each projectile's rate per element averaged over the frames'
		# windows, like source_mean
		if "proj_rate" in run:
			run["proj_source_mean"] = np.tensordot(
				np.asarray(run["proj_rate"], dtype=float), w, axes=([1], [0]))

		run["zones"] = {}
		for z in range(1, nzones + 1):
			zg = nc["zone{}".format(z)]
			geo = zg["geometry"]
			gx, gy, gz = geo["grid_x"][:], geo["grid_y"][:], geo["grid_z"][:]
			vol = (geo["J"][:] * np.diff(gx)[:, None, None]
				* np.diff(gy)[None, :, None] * np.diff(gz)[None, None, :])

			# Cell-center Z from the corners (first toroidal plane)
			Zc = geo["Z_corners"][:]
			Z_cen = 0.25 * (Zc[:-1, :-1] + Zc[1:, :-1] + Zc[:-1, 1:]
				+ Zc[1:, 1:])

			bkg = zg["background"]
			B = np.sqrt(bkg["B_X"][0] ** 2 + bkg["B_Y"][0] ** 2
				+ bkg["B_Z"][0] ** 2)

			out = zg["output"]
			run["zones"][z] = {
				"nz": np.tensordot(w, out["nz"][:], axes=1),
				"counts": int(out["Nz"][:].sum()),
				"vol": vol,
				"Z_cen": Z_cen,
				"Z_corners": Zc,
				"B": B,
			}
	return run


def read_wall_regions(g):
	"""
	The wall regions (sput_wall_regions) saved in the sputtering group, or
	None if the run had none.

	Inputs
	 - g (netCDF4.Group) : The sputtering group.

	Returns a dictionary with the file ("path"), the coverage outside
	every region ("outside") and the regions ("regions"), each a
	dictionary with its name, coverage, toroidal range ("phi", None for
	every angle; degrees, or Z in m on the slab) and vertices R, Z.
	"""
	if "wall_regions" not in g.groups:
		return None
	w = g.groups["wall_regions"]
	R = np.asarray(w["R"][:], dtype=float)
	Z = np.asarray(w["Z"][:], dtype=float)
	regions = []
	for r in range(len(w.dimensions["region"])):
		first = int(w["first_vertex"][r])
		sl = slice(first, first + int(w["num_vertices"][r]))
		phi = None
		if int(w["has_phi"][r]):
			phi = (float(w["phi_lo"][r]), float(w["phi_hi"][r]))
		regions.append({"name": str(w["name"][r]),
			"coverage": float(w["coverage"][r]), "phi": phi, "R": R[sl],
			"Z": Z[sl]})
	return {"path": w.getncattr("sput_wall_regions"),
		"outside": float(w.getncattr("outside")), "regions": regions}


def draw_wall_regions(ax, run, names=False):
	"""
	Draws the outlines of the wall regions, if the run has any, dashed.

	Inputs
	 - ax (Axes)    : Where to draw them, in (R, Z).
	 - run (dict)   : From load_run.
	 - names (bool) : Label each with its name, coverage and toroidal
	                  range.
	"""
	wr = run.get("wall_regions")
	if wr is None:
		return
	for r in wr["regions"]:
		R = np.append(r["R"], r["R"][0])
		Z = np.append(r["Z"], r["Z"][0])
		ax.plot(R, Z, ls="--", lw=0.8, color="tab:blue", zorder=3)
		if names:
			label = "{} ({:g}".format(r["name"], r["coverage"])
			if r["phi"] is not None:
				label += ", phi {:g} to {:g}".format(*r["phi"])
			ax.annotate(label + ")", (r["R"].min(), r["Z"].max()),
				fontsize=7, color="tab:blue", va="bottom")


def x_point_z(run, upper=False):
	"""
	Returns the height of the X-point (m), or None if there are no core
	zones.

	The core zones (those with a core face) cover the closed flux surfaces
	inside the separatrix, and the X-point is the separatrix's lowest point
	for a lower single null, or its highest for an upper single null. So
	it's taken as the lowest (or highest) corner of the core zones, which
	is within about a cell of the true X-point.

	Inputs
	 - run (dict)   : From load_run.
	 - upper (bool) : The divertor is at the top (upper single null).
	"""
	if not run["core_zones"]:
		return None
	if upper:
		return max(run["zones"][z]["Z_corners"].max()
			for z in run["core_zones"])
	return min(run["zones"][z]["Z_corners"].min() for z in run["core_zones"])


def print_summary(run, upper=False):
	"""
	Prints the source, redeposition, particle fates, mean time followed and
	inventory of a run.

	Inputs
	 - run (dict)    : From load_run.
	 - upper (bool)  : The divertor is at the top (upper single null).
	"""
	a = run["attrs"]
	S = a["source_rate"]
	print("Sputtered source:      {:.3e} atoms/s".format(S))
	wr = run.get("wall_regions")
	if wr is not None:
		area = np.asarray(run["area"], dtype=float)
		covered = (area * np.asarray(run["coverage"], dtype=float)).sum()
		print("  wall made of the impurity: {:.3g} of {:.3g} m^2 ({:.0f}%), "
			"from {} regions in {}".format(covered, area.sum(),
			100 * covered / area.sum(), len(wr["regions"]), wr["path"]))
	if num_projectiles(run) > 1:
		for p in range(num_projectiles(run)):
			f = np.asarray(run["proj_charge_fractions"][p], dtype=float)
			q = (np.arange(len(f)) * f).sum()
			r = float(run["proj_source_rate"][p])
			print("  by {}: {:.3e} atoms/s ({:.1f}%), mean charge {:.3g} "
				"onto the wall, {:.3g} of the ions that sputter".format(
				projectile_name(run, p), r, 100 * r / S if S else 0, q,
				float(run["proj_sputtering_charge"][p])))
	if "self_sputtered_total" in a:
		T = a["self_sputtered_total"]
		gen = np.nonzero(run["generation_weight"])[0]
		print("Self-sputtered:        {:.3e} atoms/s ({:.3g} times the "
			"source), multiplication {:.3g} (along the chains {:.3g})".format(
			T, T / S, a["self_multiplication"],
			a["self_chain_multiplication"]))
		print("  mean yield {:.3g} at {:.3g} eV and {:.3g} degrees, down to "
			"generation {}, {:.3e} atoms/s ended by roulette".format(
			a["self_mean_yield"], a["self_mean_impact_energy"],
			a["self_mean_impact_angle"], gen.max() if len(gen) else 0,
			a["self_roulette_lost"]))
	if "redeposited_total" in a:
		redep = a["redeposited_total"]
		print("Redeposited:           {:.3e} atoms/s ({:.1f}% of the "
			"source{})".format(redep, 100 * redep / S,
			", every generation" if "self_sputtered_total" in a else ""))
		print("  at wall faces:       {:.1f}%, into wall cells with no "
			"element: {:.1f}%".format(100 * a["redeposited_wall_face"] / S,
			100 * a["redeposited_unassigned"] / S))
	if "mean_impact_energy" in a:
		print("  hitting with:        {:.3g} eV, {:.3g} degrees from the "
			"normal, {:.3g} us after birth (means)".format(
			a["mean_impact_energy"], a["mean_impact_angle"],
			a["mean_lifetime"] * 1e6))

	fates = {k[len("fates_"):]: int(v) for k, v in a.items()
		if k.startswith("fates_")}
	if fates:
		print("Particle fates (of {} particles):".format(run["imp_num"]))
		for k, v in fates.items():
			if v:
				print("  {:<15} {}".format(k, v))

	# Mean time followed: every recorded step is one time step of one
	# particle (assumes a constant time step)
	steps = sum(zd["counts"] for zd in run["zones"].values())
	t_mean = steps * run["dt"] / run["imp_num"]
	print("Mean time followed:    {:.3g} s ({:.3g} us)".format(t_mean,
		t_mean * 1e6))

	# Inventory, per zone and away from the divertor
	z_x = x_point_z(run, upper)
	total = 0.0
	away = 0.0
	per_zone = {}
	for z, zd in run["zones"].items():
		inv = zd["nz"] * zd["vol"]
		per_zone[z] = inv.sum()
		total += per_zone[z]
		if z_x is not None:
			above = zd["Z_cen"][:, :, None] > z_x
			away += inv[(above if not upper else ~above)
				& np.ones_like(inv, bool)].sum()
	# Source x mean time followed assumes every particle carries the
	# source's weight all its life. A self-sputtered particle carries on
	# with weight w Y, mostly less, so with self-sputtering it's only a
	# rough check.
	print("Impurity inventory:    {:.3e} atoms, time-averaged (source x "
		"mean time followed = {:.3e}{})".format(total, S * t_mean,
		", not exact with self-sputtering, as the weights change"
		if "self_sputtered_total" in a else ""))
	for z, inv in per_zone.items():
		if inv > 0:
			print("  zone {:>2}: {:.3e} ({:.1f}%)".format(z, inv,
				100 * inv / total if total else 0))
	if z_x is not None and total > 0:
		print("  {} the X-point (Z = {:.3f} m): {:.2f}%".format(
			"below" if upper else "above", z_x, 100 * away / total))


def wall_places(run):
	"""
	Groups the wall elements into places: elements at the same zone, cell
	and face in every toroidal cell are one place.

	Inputs
	 - run (dict) : From load_run.

	Returns the index of each place's first element, and the place of each
	element.
	"""
	key = np.stack([run["zone"], run["i"], run["j"], run["face"]], axis=1)
	_, first, inverse = np.unique(key, axis=0, return_index=True,
		return_inverse=True)
	return first, inverse.ravel()


def per_area(run, inverse, name):
	"""
	A rate per element summed over each place, per unit area of the place
	(atoms m^-2 s^-1), or None if the run doesn't have it.

	Inputs
	 - run (dict)          : From load_run.
	 - inverse (array)     : Place of each element, from wall_places.
	 - name (str or array) : Variable in the sputtering group, or the rates
	                         per element themselves.
	"""
	rate = run.get(name) if isinstance(name, str) else name
	if rate is None:
		return None
	area = np.bincount(inverse, weights=run["area"])
	summed = np.bincount(inverse, weights=rate)
	with np.errstate(invalid="ignore", divide="ignore"):
		return np.where(area > 0, summed / area, 0.0)


def wall_maps(run):
	"""
	Gross and net erosion per unit area at each place on the wall, summed
	over the toroidal cells.

	With self-sputtering, the gross erosion counts the self-sputtered
	atoms as well as those the plasma sputters, and the net erosion is
	net_erosion_self (source + self-sputtered - redeposited).

	Inputs
	 - run (dict) : From load_run.

	Returns R and Z of each place (m), and the gross and net erosion per
	unit area there (atoms m^-2 s^-1).
	"""
	first, inverse = wall_places(run)
	gross = run["source_mean"] + run.get("self_sputtered", 0.0)
	net = run.get("net_erosion_self", run.get("net_erosion",
		run["source_mean"]))
	return (run["R_mid"][first], run["Z_mid"][first],
		per_area(run, inverse, gross), per_area(run, inverse, net))


def target_profiles(run, max_targets=8):
	"""
	The erosion along each target: the places of each zone and face,
	ordered by their cell index along the target, against the distance
	along it. A HERMES target is the y end of a zone, so its places run
	along x.

	Inputs
	 - run (dict)        : From load_run.
	 - max_targets (int) : Return None if there are more targets than this
	                       (a SOLEDGE3X staircase is many short pieces).

	Returns a list of dictionaries, one per target, with its zone and face,
	the distance along it from its first place (m), and per unit area the
	sputtered ("source"), self-sputtered, redeposited and net rates
	(atoms m^-2 s^-1; self-sputtered None without self-sputtering), and
	with impurity projectiles what each projectile sputters ("by_proj", a
	list, else None). Or None.
	"""
	first, inverse = wall_places(run)
	zone, face = run["zone"][first], run["face"][first]
	groups = sorted(set(zip(zone.tolist(), face.tolist())))
	if len(groups) > max_targets:
		return None
	rates = {
		"source": per_area(run, inverse, "source_mean"),
		"self": per_area(run, inverse, "self_sputtered"),
		"redeposited": per_area(run, inverse, "redeposited"),
	}
	net = run.get("net_erosion_self", run.get("net_erosion"))
	rates["net"] = None if net is None else per_area(run, inverse, net)
	by_proj = None
	if num_projectiles(run) > 1:
		by_proj = [per_area(run, inverse, r)
			for r in run["proj_source_mean"]]
	R, Z = run["R_mid"][first], run["Z_mid"][first]
	out = []
	for z, f in groups:
		sel = np.nonzero((zone == z) & (face == f))[0]
		sel = sel[np.lexsort((run["j"][first][sel], run["i"][first][sel]))]
		step = np.hypot(np.diff(R[sel]), np.diff(Z[sel]))
		prof = {"zone": z, "face": f,
			"dist": np.concatenate([[0.0], np.cumsum(step)])}
		for k, v in rates.items():
			prof[k] = None if v is None else v[sel]
		prof["by_proj"] = None if by_proj is None else [v[sel]
			for v in by_proj]
		out.append(prof)
	return out


def gyroperiod(run):
	"""
	Gyroperiod of a singly charged impurity ion at the plasma cell of the
	strongest source element (s), and that element's |B| (T).
	"""
	e = int(np.argmax(run["source_mean"]))
	zone, i, j, k = (int(run["zone"][e]), int(run["i"][e]),
		int(run["j"][e]), int(run["k"][e]))
	B = float(run["zones"][zone]["B"][i, j, k])
	m = run["mass_amu"] * AMU
	return 2 * np.pi * m / (EV * B), B


def plot_all(run, mesh_path=None, save=None):
	"""
	Plots the erosion maps, the time to landing and the charge at landing.

	Inputs
	 - run (dict)          : From load_run.
	 - mesh_path (str)     : SOLEDGE3X mesh file, for the wall outline.
	 - save (str or None)  : Prefix to save the figures to
	                         ({save}_erosion.png, {save}_landing.png,
	                         {save}_targets.png, with impurity
	                         projectiles {save}_projectiles.png, and with
	                         wall regions {save}_coverage.png). None shows
	                         them.
	"""
	walls = []
	if mesh_path is not None:
		import h5py
		with h5py.File(mesh_path, "r") as f:
			if "walls" in f:
				n = int(np.ravel(f["walls/Nwalls"][()])[0])
				for w in range(1, n + 1):
					g = f["walls/wall{}".format(w)]
					walls.append((g["R"][:], g["Z"][:]))

	# Gross and net erosion along the wall
	R, Z, gross, net = wall_maps(run)
	fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 7))
	for ax in (ax1, ax2):
		for wR, wZ in walls:
			ax.plot(wR, wZ, color="k", lw=0.6)
		ax.scatter(R, Z, s=2, color="0.8", zorder=1)
		draw_wall_regions(ax, run)
		ax.set_aspect("equal")
		ax.set_xlabel("R (m)")
	ax1.set_ylabel("Z (m)")

	pos = gross > 0
	if pos.any():
		sc = ax1.scatter(R[pos], Z[pos], c=gross[pos], s=8, cmap="inferno",
			norm=LogNorm(vmin=gross[pos].max() * 1e-6, vmax=gross[pos].max()),
			zorder=2)
		fig1.colorbar(sc, ax=ax1, label="atoms m$^{-2}$ s$^{-1}$")
	ax1.set_title("Gross erosion")

	if "net_erosion" in run:
		lim = np.abs(net).max()
		if lim > 0:
			sc = ax2.scatter(R[net != 0], Z[net != 0], c=net[net != 0], s=8,
				cmap="RdBu_r", norm=SymLogNorm(linthresh=lim * 1e-4,
				vmin=-lim, vmax=lim), zorder=2)
			fig1.colorbar(sc, ax=ax2, label="atoms m$^{-2}$ s$^{-1}$")
		ax2.set_title("Net erosion (red) and deposition (blue)")
	fig1.tight_layout()

	# How quickly the redeposited atoms land, and their charge
	fig2, (ax3, ax4) = plt.subplots(1, 2, figsize=(11, 4.5))
	if "redeposited_lifetime" in run:
		edges = run["lifetime_edges"]
		hist = run["redeposited_lifetime"]
		total = hist.sum()
		if total > 0:
			# Fraction per decade, so the area under it is meaningful on a
			# log axis
			frac = hist / total / np.diff(np.log10(edges))
			ax3.stairs(frac, edges, fill=True, alpha=0.6)
			t_g, B = gyroperiod(run)
			ax3.axvline(t_g, color="k", ls="--",
				label="1+ gyroperiod at the\nstrongest source "
				"({:.2g} s, B = {:.2f} T)".format(t_g, B))
			ax3.legend(fontsize=8)
		ax3.set_xscale("log")
		ax3.set_xlabel("Time from being sputtered to landing (s)")
		ax3.set_ylabel("Fraction per decade")
		ax3.set_title("When the redeposited atoms land")

		q = run["redeposited_charge"]
		if q.sum() > 0:
			ax4.bar(np.arange(len(q)), q / q.sum())
			last = np.nonzero(q)[0].max()
			ax4.set_xlim(-0.5, last + 1.5)
		ax4.set_xlabel("Charge when landing")
		ax4.set_ylabel("Fraction")
		ax4.set_title("Charge of the redeposited atoms")
	fig2.tight_layout()

	# Along each target
	profs = target_profiles(run)
	fig3 = None
	if profs:
		ncol = min(len(profs), 2)
		nrow = (len(profs) + ncol - 1) // ncol
		fig3, axs = plt.subplots(nrow, ncol, figsize=(5.5 * ncol, 3.8 * nrow),
			squeeze=False)

		# One linear range about 0 for every target, so they compare, at
		# 1e-4 of the strongest sputtering
		top = max(np.abs(p["source"]).max() for p in profs)
		linthresh = max(top * 1e-4, 1.0)
		face_names = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]
		for ax, p in zip(axs.ravel(), profs):
			d = p["dist"] * 100
			ax.plot(d, p["source"], label="sputtered by the plasma")
			if p["by_proj"] is not None:
				for k, v in enumerate(p["by_proj"]):
					ax.plot(d, v, ls="--", lw=1, label="  by "
						+ projectile_name(run, k))
			if p["self"] is not None:
				ax.plot(d, p["self"], label="self-sputtered")
			if p["redeposited"] is not None:
				ax.plot(d, p["redeposited"], label="redeposited")
			if p["net"] is not None:
				ax.plot(d, p["net"], color="k", label="net erosion")
			ax.axhline(0, color="0.6", lw=0.5)
			ax.set_yscale("symlog", linthresh=linthresh)
			ax.set_xlabel("Distance along the target (cm)")
			ax.set_ylabel("atoms m$^{-2}$ s$^{-1}$")
			ax.set_title("Zone {}, {} face".format(p["zone"],
				face_names[p["face"]]))
		for ax in axs.ravel()[len(profs):]:
			ax.set_visible(False)
		axs.ravel()[0].legend(fontsize=8)
		fig3.tight_layout()

	# The projectiles: their charge states at the wall, and with the sheath
	# model the energies of the ions that sputter
	fig4 = None
	n_proj = num_projectiles(run)
	if n_proj > 1:
		fig4, (ax5, ax6) = plt.subplots(1, 2, figsize=(11, 4.5))
		width = 0.8 / (n_proj - 1)
		for p in range(1, n_proj):
			f = np.asarray(run["proj_charge_fractions"][p], dtype=float)
			ax5.bar(np.arange(len(f)) + (p - 1 - 0.5 * (n_proj - 2)) * width,
				f, width=width, label=projectile_name(run, p))
		ax5.set_xlabel("Charge")
		ax5.set_ylabel("Fraction of the ions onto the wall")
		ax5.set_title("Impurity charge states at the wall")
		ax5.legend(fontsize=8)

		if "proj_sputtering_ion_energy_hist" in run:
			edges = np.asarray(run["ion_energy_edges"], dtype=float)
			hist = np.asarray(run["proj_sputtering_ion_energy_hist"],
				dtype=float)
			for p in range(n_proj):
				if hist[p].sum() > 0:
					ax6.stairs(hist[p] / np.diff(np.log10(edges)), edges,
						label=projectile_name(run, p))
			# Only the filled bins, with a little room either side
			filled = np.nonzero(hist.sum(axis=0) > 0)[0]
			if len(filled):
				ax6.set_xlim(edges[filled[0]] / 2, edges[filled[-1] + 1] * 2)
			ax6.set_xscale("log")
			ax6.set_yscale("log")
			ax6.set_xlabel("Impact energy (eV)")
			ax6.set_ylabel("atoms s$^{-1}$ per decade")
			ax6.set_title("Energies of the ions that sputter")
			ax6.legend(fontsize=8)
		else:
			rates = np.asarray(run["proj_source_rate"], dtype=float)
			ax6.bar(range(n_proj), rates / rates.sum())
			ax6.set_xticks(range(n_proj))
			ax6.set_xticklabels([projectile_name(run, p).split(" (")[0]
				for p in range(n_proj)])
			ax6.set_ylabel("Share of the source")
			ax6.set_title("What sputters the wall")
		fig4.tight_layout()

	# The coverage along the wall, averaged over the toroidal cells by
	# area, with the regions
	fig5 = None
	if run.get("wall_regions") is not None:
		first, inverse = wall_places(run)
		cov = per_area(run, inverse, np.asarray(run["area"], dtype=float)
			* np.asarray(run["coverage"], dtype=float))
		fig5, ax7 = plt.subplots(figsize=(6.5, 7))
		for wR, wZ in walls:
			ax7.plot(wR, wZ, color="k", lw=0.6)
		sc = ax7.scatter(run["R_mid"][first], run["Z_mid"][first], c=cov,
			s=8, cmap="viridis", vmin=0.0, vmax=1.0, zorder=2)
		fig5.colorbar(sc, ax=ax7, label="Coverage")
		draw_wall_regions(ax7, run, names=True)
		ax7.set_aspect("equal")
		ax7.set_xlabel("R (m)")
		ax7.set_ylabel("Z (m)")
		ax7.set_title("Wall made of the impurity")
		fig5.tight_layout()

	if save is not None:
		fig1.savefig(save + "_erosion.png", dpi=150)
		fig2.savefig(save + "_landing.png", dpi=150)
		names = [save + "_erosion.png", save + "_landing.png"]
		if fig3 is not None:
			fig3.savefig(save + "_targets.png", dpi=150)
			names.append(save + "_targets.png")
		if fig4 is not None:
			fig4.savefig(save + "_projectiles.png", dpi=150)
			names.append(save + "_projectiles.png")
		if fig5 is not None:
			fig5.savefig(save + "_coverage.png", dpi=150)
			names.append(save + "_coverage.png")
		print("Saved " + ", ".join(names))
	else:
		plt.show()


def main():
	parser = argparse.ArgumentParser(description="Summarize and plot a "
		"Flan run with imp_source_opt = \"sputter\".")
	parser.add_argument("nc_path", help="Flan output file")
	parser.add_argument("--mesh", default=None,
		help="SOLEDGE3X mesh file, to draw the wall outline")
	parser.add_argument("--upper", action="store_true",
		help="The divertor is at the top (upper single null)")
	parser.add_argument("--save", default=None,
		help="Save the figures with this prefix instead of showing them")
	parser.add_argument("--no-plots", action="store_true",
		help="Only print the summary")
	args = parser.parse_args()

	run = load_run(args.nc_path)
	print_summary(run, upper=args.upper)
	if not args.no_plots:
		plot_all(run, mesh_path=args.mesh, save=args.save)


if __name__ == "__main__":
	main()
