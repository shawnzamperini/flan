"""
Checks the reg_proj_sputter runs: the sputtered source with impurity ions
(C, O) sputtering the wall besides the background D+. Usage:
	python check_proj_sputter.py <directory>
It reads reg_proj_sputter_*.nc and their _births.txt in the directory,
takes the inputs and the yield tables' paths from the files, prints a
table and writes check_proj_sputter.png there. The coronal variants need
OPENADAS_ROOT, as the runs did. The exit status is 1 if a check failed.

Everything Flan gets from its own routines is worked out here again from
the inputs, the yield tables and the ADF11 files:

 - The energy an ion of charge q gains in the sheath and presheath,
   E_s(q) = q Te (1/2 - 1/2 ln(2 pi m_e / m_i (1 + Ti / Te))), and its
   effective yield, Y_eff(q) = int Y(E_s(q) + x Ti) x e^-x dx over
   x = 0 to 30 (Flan's range), here on a fine grid. The yield is bilinear
   in log10(E) and angle, 0 below the table and held at its last energy
   above it, at sput_angle_val.
 - Coronal fractions f_(q+1) / f_q = S_q / alpha_(q+1) from the scd and
   acd files, over the ions (f_0 = 0), as OpenADAS::coronal_fractions.

The checks:

 - The charge fractions saved (proj_charge_fractions) against f_q, to
   FRAC_TOL.
 - Each projectile's rate, proj_source_rate, against the ion flux times
   the area times its density over ne times sum_q f_q Y_eff(q), to
   RATE_TOL (Flan's 300-point midpoint rule against the fine grid), and
   the rates adding up to source_rate.
 - The births (Source::sample_birth), within NUM_SE standard errors:
   their share by projectile against its share of the rate; within a
   projectile, by charge, against f_q Y_eff(q) / sum; the ion's thermal
   energy x = (E - E_s(q)) / Ti in bins of 0.5 against
   Y(E_s(q) + x Ti) x e^-x (the bin edges are half way between Flan's
   nodes, at (i + 1/2) / 10, so the binning is exact); every angle is
   sput_angle_val.
 - The atom's energy: never above Lambda E_ion, Lambda = 4 m1 m2 /
   (m1 + m2)^2 for its own projectile, and Thompson's distribution
   F(E) = E^2 / (E + E_b)^2 cut off there, so F(E) / F(Lambda E_ion) is
   uniform (Kolmogorov-Smirnov at KS_ALPHA).
 - The atoms the run itself followed, on the CPU or (the _gpu variants)
   the GPU: without atomic physics or collisions they fly straight, and
   each is counted at every step, so their mean speed off the wall (v_Y,
   weighted by the counts) is the mean over the atoms, 2/3 of their mean
   speed sqrt(2 E / m) for a cosine distribution. It's checked against
   the births' within NUM_SE standard errors (the run's imp_num atoms and
   the births). The atoms impurities sputter are faster (their Lambda is
   larger), so this shows the run started them from the right
   projectiles.

Projectiles (or charge states) with fewer than MIN_BIRTHS births, such as
D+ near threshold, are left out of the birth checks.
"""
import glob
import os
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adf11 import SYMBOLS, rate_coeff, read_adf11  # noqa: E402

X_MAX = 30.0            # Flan's thermal quadrature range, in Ti
N_FINE = 300000         # points on the fine grid
NEGLIGIBLE_RATE = 1e-70 # OpenADAS::negligible_rate
FRAC_TOL = 1e-6         # relative, coronal fractions
RATE_TOL = 2e-3         # relative, midpoint rule against the fine grid
SUM_TOL = 1e-9          # relative, rates adding up
NUM_SE = 4.0
MIN_BIRTHS = 2000
X_BIN = 0.5
X_TOP = 12.0            # last bin is x > X_TOP
KS_ALPHA_C = 1.95       # sqrt(-ln(alpha / 2) / 2) for alpha = 0.001

NAMES = {1: "D", 6: "C", 8: "O"}
BLUE, ORANGE = "#257de0", "#f47230"


class Table:
	"""
	A RustBCA yield table (data/sputtering/*_on_W.h5): the yield on its
	(energy, angle) grid, the projectile's and the target's masses, and the
	target's surface binding energy.
	"""
	def __init__(self, path):
		with h5py.File(path, "r") as f:
			self.log_e = np.log10(np.asarray(f["energy"][:], dtype=float))
			self.angle = np.asarray(f["angle"][:], dtype=float)
			self.yld = np.asarray(f["yield"][:], dtype=float)
			self.m_proj = float(f["projectile"]["mass_amu"][()])
			self.m_targ = float(f["target"]["mass_amu"][()])
			self.e_b = float(f["target"]["Es"][()])
		m1, m2 = self.m_proj, self.m_targ
		self.lam = 4.0 * m1 * m2 / (m1 + m2) ** 2

	def get(self, energy, angle):
		"""
		The yield at energies (array, eV) and one angle (degrees).
		"""
		energy = np.asarray(energy, dtype=float)
		out = np.zeros_like(energy)
		ok = energy >= 10.0 ** self.log_e[0]
		le = np.minimum(np.log10(energy[ok]), self.log_e[-1])
		a = min(max(angle, self.angle[0]), self.angle[-1])
		j = min(np.searchsorted(self.angle, a, side="right") - 1,
			len(self.angle) - 2)
		fa = (a - self.angle[j]) / (self.angle[j + 1] - self.angle[j])
		col = (1.0 - fa) * self.yld[:, j] + fa * self.yld[:, j + 1]
		out[ok] = np.interp(le, self.log_e, col)
		return out


def coronal(year, z, ne, te):
	"""
	Coronal fractions f_0 .. f_z over the ions (f_0 = 0) at ne (m^-3) and
	te (eV), from the ADF11 files in OPENADAS_ROOT.
	"""
	root = os.environ["OPENADAS_ROOT"]
	sym = SYMBOLS[z]
	scd = read_adf11(os.path.join(root, "scd{}".format(year),
		"scd{}_{}.dat".format(year, sym)))
	acd = read_adf11(os.path.join(root, "acd{}".format(year),
		"acd{}_{}.dat".format(year, sym)))
	log_f = np.full(z + 1, -np.inf)
	log_f[1] = 0.0
	for q in range(1, z):
		s = rate_coeff(scd, q, ne, te)
		a = rate_coeff(acd, q, ne, te)
		if not (s > NEGLIGIBLE_RATE and a > NEGLIGIBLE_RATE):
			break
		log_f[q + 1] = log_f[q] + np.log(s) - np.log(a)
	f = np.exp(log_f - log_f[1:].max())
	f[0] = 0.0
	return f / f.sum()


class Run:
	"""
	One reg_proj_sputter output file, its births and what they should be.
	"""
	def __init__(self, path):
		self.path = path
		self.name = os.path.basename(path)[len("reg_proj_sputter_"):-3]
		with netCDF4.Dataset(path) as nc:
			inp = nc["input"]

			def num(key):
				return float(np.ravel(inp[key][...])[0])

			def text(key):
				return str(np.ravel(inp[key][...])[0])
			self.te = num("slab_te")
			self.ti = num("slab_ti")
			self.ne = num("slab_ne")
			self.angle = num("sput_angle_val")
			self.mi = num("gkyl_ion_mass_amu")
			self.me = num("gkyl_elec_mass_amu")
			self.m_imp = num("imp_mass_amu")
			self.imp_num = int(num("imp_num"))
			self.gpu = text("use_gpu") != "off"
			out = nc["output"]
			counts = np.asarray(out["Nz"][:], dtype=float)
			self.n_counts = counts.sum()
			self.v_off = (np.asarray(out["v_Y"][:], dtype=float)
				* counts).sum() / max(self.n_counts, 1.0)
			tables = [text("sput_table_file")] + [s.strip() for s in
				text("sput_proj_tables").split(",")]
			self.year = text("sput_proj_openadas_years")
			g = nc["sputtering"]
			self.source = float(g.getncattr("source_rate"))
			self.atom = np.asarray(g["proj_atom_num"][:], dtype=int)
			self.conc = np.asarray(g["proj_conc"][:], dtype=float)
			self.charge_opt = np.asarray(g["proj_charge_opt"][:], dtype=int)
			self.rate = np.asarray(g["proj_source_rate"][:], dtype=float)
			self.fracs = np.asarray(g["proj_charge_fractions"][:],
				dtype=float)
			flux = np.asarray(g["flux"][:], dtype=float)
			area = np.asarray(g["area"][:], dtype=float)
			# Every frame is the same plasma: the ions per second
			self.ions = (flux * area[None, :]).sum(axis=1).mean()
		self.tables = [Table(t) for t in tables]
		years = [y.strip() for y in self.year.split(",")]
		births = np.loadtxt(path[:-3] + "_births.txt")
		self.b_proj = births[:, 0].astype(int)
		self.b_q = births[:, 1].astype(int)
		self.b_e = births[:, 2]
		self.b_a = births[:, 3]
		self.b_atom = births[:, 4]

		# What they should be
		self.x = (np.arange(N_FINE) + 0.5) * X_MAX / N_FINE
		self.f = []
		self.y_q = []       # Y_eff(q) for each projectile and charge
		self.y_x = []       # Y(E_s(q) + x Ti) on the fine grid
		for p in range(len(self.atom)):
			z = int(self.atom[p])
			if self.charge_opt[p] > 0:
				f = np.zeros(z + 1)
				f[self.charge_opt[p]] = 1.0
			else:
				f = coronal(int(years[p - 1]), z, self.ne, self.te)
			self.f.append(f)
			yq, yx = np.zeros(z + 1), [None] * (z + 1)
			for q in range(1, z + 1):
				if f[q] > 0.0:
					yx[q] = self.tables[p].get(self.e_s(q) + self.x * self.ti,
						self.angle)
					yq[q] = (yx[q] * self.x * np.exp(-self.x)).sum() / (
						self.x * np.exp(-self.x)).sum()
			self.y_q.append(yq)
			self.y_x.append(yx)
		self.expected = np.array([self.ions * self.conc[p]
			* (self.f[p] * self.y_q[p]).sum() for p in range(len(self.atom))])

	def e_s(self, q):
		"""
		The energy an ion of charge q gains in the sheath and presheath
		(eV).
		"""
		drop = -0.5 * self.te * np.log(2.0 * np.pi * self.me / self.mi
			* (1.0 + self.ti / self.te))
		return q * (drop + 0.5 * self.te)

	def x_hist(self, p, q):
		"""
		Observed and expected births of projectile p at charge q in bins of
		x = (E - E_s(q)) / Ti, the last bin open.
		"""
		sel = (self.b_proj == p) & (self.b_q == q)
		x = (self.b_e[sel] - self.e_s(q)) / self.ti
		edges = np.append(np.arange(0.0, X_TOP + 1e-9, X_BIN), np.inf)
		obs = np.histogram(x, edges)[0].astype(float)
		dens = self.y_x[p][q] * self.x * np.exp(-self.x)
		cum = np.concatenate([[0.0], np.cumsum(dens)])
		k = np.searchsorted(self.x, edges[:-1])
		exp = np.diff(np.append(cum[k], cum[-1]))
		exp *= sel.sum() / exp.sum()
		return edges, obs, exp


def check(run):
	"""
	Runs the checks on one run, printing them.

	Returns: whether they all passed.
	"""
	ok = True

	def report(name, passed, text):
		nonlocal ok
		ok = ok and passed
		print("  {:<44} {}  {}".format(name, "ok  " if passed else "FAIL",
			text))

	print("{}: Te = Ti = {:g} eV, ne = {:.3g} m^-3, {} births".format(
		run.name, run.te, run.ne, len(run.b_proj)))
	n_proj = len(run.atom)
	names = [NAMES.get(int(z), str(z)) for z in run.atom]

	# Charge fractions
	for p in range(1, n_proj):
		f = run.f[p]
		saved = run.fracs[p, :len(f)]
		err = np.abs(saved - f).max()
		report("{} charge fractions".format(names[p]),
			err <= FRAC_TOL * f.max(), "max diff {:.2e}, mean charge {:.3f}"
			.format(err, (np.arange(len(f)) * f).sum()))

	# Rates
	for p in range(n_proj):
		rel = abs(run.rate[p] / run.expected[p] - 1.0) \
			if run.expected[p] > 0 else abs(run.rate[p])
		report("{} rate".format(names[p]), rel <= RATE_TOL,
			"{:.4e} vs {:.4e} atoms/s ({:.1e})".format(run.rate[p],
			run.expected[p], rel))
	rel = abs(run.rate.sum() / run.source - 1.0)
	report("rates add up to the source", rel <= SUM_TOL,
		"{:.2e}".format(rel))

	# Births by projectile and charge
	n = len(run.b_proj)
	share = run.rate / run.rate.sum()
	for p in range(n_proj):
		k = (run.b_proj == p).sum()
		se = np.sqrt(share[p] * (1.0 - share[p]) / n)
		report("{} share of births".format(names[p]),
			abs(k / n - share[p]) <= NUM_SE * se + 1e-12,
			"{:.5f} vs {:.5f} (se {:.1e})".format(k / n, share[p], se))
		n_p = k
		if n_p < MIN_BIRTHS or p == 0:
			continue
		w = run.f[p] * run.y_q[p]
		w = w / w.sum()
		worst = 0.0
		for q in range(1, len(w)):
			k_q = ((run.b_proj == p) & (run.b_q == q)).sum()
			se_q = np.sqrt(w[q] * (1.0 - w[q]) / n_p)
			if se_q > 0:
				worst = max(worst, abs(k_q / n_p - w[q]) / se_q)
			elif k_q != round(w[q] * n_p):
				# All or none of them, exactly
				worst = np.inf
		report("{} births by charge".format(names[p]), worst <= NUM_SE,
			"worst {:.2f} se".format(worst))

	# Impact energies, angles and atom energies
	report("impact angles", np.all(run.b_a == run.angle),
		"all {:g} degrees".format(run.angle))
	for p in range(n_proj):
		for q in range(1, len(run.f[p])):
			sel = (run.b_proj == p) & (run.b_q == q)
			if sel.sum() < MIN_BIRTHS:
				continue
			_, obs, exp = run.x_hist(p, q)
			z = np.abs(obs - exp) / np.sqrt(np.maximum(exp, 1.0))
			report("{}{}+ thermal energy x (bins)".format(names[p], q),
				z.max() <= NUM_SE, "worst {:.2f} se, chi2/dof {:.2f}".format(
				z.max(), (z ** 2).mean()))
		sel = run.b_proj == p
		if sel.sum() < MIN_BIRTHS:
			continue
		t = run.tables[p]
		cut = t.lam * run.b_e[sel]
		over = (run.b_atom[sel] > cut * (1.0 + 1e-9)).sum()
		above_d = (run.b_atom[sel] > run.tables[0].lam * run.b_e[sel]).mean()
		report("{} atom energy <= Lambda E_ion".format(names[p]), over == 0,
			"Lambda {:.4f}, {} over, {:.1%} above D's Lambda".format(t.lam,
			over, above_d))

		def F(e):
			return e ** 2 / (e + t.e_b) ** 2
		u = np.sort(F(run.b_atom[sel]) / F(cut))
		m = len(u)
		ecdf = np.arange(1, m + 1) / m
		d = max((ecdf - u).max(), (u - (ecdf - 1.0 / m)).max())
		report("{} atom energy Thompson (KS)".format(names[p]),
			d <= KS_ALPHA_C / np.sqrt(m), "D = {:.2e} (limit {:.2e})".format(
			d, KS_ALPHA_C / np.sqrt(m)))

	# The atoms the run followed: mean speed off the wall. With cos^2 of
	# the angle from the normal uniform, <cos> = 2/3 and <cos^2> = 1/2.
	speed = np.sqrt(2.0 * run.b_atom * 1.602176634e-19
		/ (run.m_imp * 1.66053906660e-27))
	expect = 2.0 / 3.0 * speed.mean()
	var = 0.5 * (speed ** 2).mean() - expect ** 2
	se = np.sqrt(var / run.imp_num + (2.0 / 3.0) ** 2 * speed.var()
		/ len(speed))
	report("atoms' speed off the wall ({})".format("GPU" if run.gpu
		else "CPU"), abs(run.v_off - expect) <= NUM_SE * se,
		"{:.1f} vs {:.1f} m/s (se {:.1f})".format(run.v_off, expect, se))
	return ok


def plot(runs, path):
	"""
	For each run, the impurities' thermal energy x per charge state,
	observed births against Y(E_s(q) + x Ti) x e^-x.
	"""
	rows = []
	for run in runs:
		for p in range(1, len(run.atom)):
			for q in range(1, len(run.f[p])):
				if ((run.b_proj == p) & (run.b_q == q)).sum() >= MIN_BIRTHS:
					rows.append((run, p, q))
	if not rows:
		return
	ncol = min(len(rows), 4)
	nrow = (len(rows) + ncol - 1) // ncol
	fig, axs = plt.subplots(nrow, ncol, figsize=(3.6 * ncol, 3.0 * nrow),
		squeeze=False)
	for ax, (run, p, q) in zip(axs.ravel(), rows):
		edges, obs, exp = run.x_hist(p, q)
		mid = 0.5 * (edges[:-2] + edges[1:-1])
		ax.stairs(exp[:-1], edges[:-1], color=BLUE, lw=2, label="expected")
		ax.errorbar(mid, obs[:-1], yerr=np.sqrt(obs[:-1]), fmt="o", ms=3,
			color=ORANGE, elinewidth=1, label="births")
		ax.set_title("{}: {}{}+".format(run.name,
			NAMES.get(int(run.atom[p]), ""), q), fontsize=9)
		ax.set_xlabel("(E - E_s(q)) / Ti", fontsize=8)
		ax.tick_params(labelsize=7)
		for side in ("top", "right"):
			ax.spines[side].set_visible(False)
	for ax in axs.ravel()[len(rows):]:
		ax.set_visible(False)
	axs[0, 0].set_ylabel("births per bin", fontsize=8)
	axs[0, 0].legend(fontsize=7, frameon=False)
	fig.tight_layout()
	fig.savefig(path, dpi=130)
	print("Wrote", path)


def main():
	directory = sys.argv[1] if len(sys.argv) > 1 else "."
	paths = sorted(glob.glob(os.path.join(directory,
		"reg_proj_sputter_*.nc")))
	if not paths:
		print("No reg_proj_sputter_*.nc in", directory)
		return 1
	runs = []
	ok = True
	for path in paths:
		if not os.path.exists(path[:-3] + "_births.txt"):
			print(path, "has no births file; skipped")
			ok = False
			continue
		run = Run(path)
		ok = check(run) and ok
		runs.append(run)
		print()
	plot(runs, os.path.join(directory, "check_proj_sputter.png"))
	print("All checks passed." if ok else "Some checks FAILED.")
	return 0 if ok else 1


if __name__ == "__main__":
	sys.exit(main())
