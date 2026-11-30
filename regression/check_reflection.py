#!/usr/bin/env python3
"""
Checks the reflection regression cases (reg_reflection_<variant>.nc, made
by reg_reflection in regression/) and plots them.

Every W atom or ion landing on the slab wall is reflected with the
coefficient R_N, and with self-sputtering on sputters Y atoms; a landing of
weight w carries on with w (R_N + Y), reflected with probability
R_N / (R_N + Y). The output has the weight carried on as atoms reflected k
times, V_k (V_0 = S, the D+ sputtered source, filled in here), and the
weight landing from them, M_k. The return fraction of reflected atoms is
f_r = sum_{k>=1} M_k / sum_{k>=1} V_k, and of the sputtered ones
f_0 = M_0 / S.

With the constant table of make_reflection_tables.py (R0, Y0, every
reflected atom at the share S0 of the impact energy and cosine C0 from the
normal), the checks are, without self-sputtering (r05):

1. Bookkeeping: each reflection count's particles have the same weight,
   w_0 = S / imp_num, then w_{k+1} = w_k R0, or w_min (the roulette
   weight) where that's below it, so V_k / w_k and M_k / w_k are whole
   counts, and V_{k+1} = R0 M_k, exactly where no roulette is played and
   otherwise binomially (4 standard deviations plus 1), as
   check_self_sputter.py does for the generations.
2. The tallies agree: the reflected rate is R0 times the landed one and
   the sum of its elements, the weight carried on is sum_{k>=1} V_k,
   what stays redeposited is (1 - R0) of what landed, the landings are
   sum_k M_k, and the count of reflected fates is sum_{k>=1} V_k / w_k.
3. The chain adds up: the reflected rate sum_{k>=1} V_k against
   S f_0 R0 / (1 - f_r R0), to TOL_T.
4. The reflected atoms start as the table says: their mean angle from the
   normal is acos(C0), and their mean energy S0 times the landings' mean
   impact energy, to TOL_E (equal in expectation; roulette adds noise).

With self-sputtering on as well (r05_y03):

1. The reflected and self-sputtered rates are R0 and Y0 times the landed
   one, exactly.
2. The split: of the particles that carry on, the reflected ones are a
   binomial share R0 / (R0 + Y0) (4 standard deviations plus 1).
3. The weight carried on, reflected plus self-sputtered, is (R0 + Y0)
   times the landed weight, to TOL_T (roulette only plays deep in the
   chains).
4. As 4 above.

The RustBCA table runs (w_te<Te>, with self-sputtering) are printed, not
checked, beside their w_te<Te>_noref twins without reflection: the mean
R_N, the reflected atoms' mean energy and angle, and the self-sputtered,
prompt and net erosion rates over the source with and without reflection.

Usage:
    python check_reflection.py [directory with the .nc files]

Writes check_reflection.png to that directory, prints a table, and exits
with status 1 if a check failed or no constant-table outputs were found.
"""

import glob
import math
import os
import sys

import h5py
import netCDF4
import numpy as np

N_SIGMA = 4.0     # statistical part of the tolerances
TOL_T = 0.02      # relative, for the chain's total and the carried weight
TOL_E = 0.02      # relative, for the reflected atoms' mean energy
TOL_EXACT = 1e-9  # relative, for sums that should agree exactly


def rel(a, b):
    """Relative difference, against the larger of the two."""
    scale = max(abs(a), abs(b))
    return abs(a - b) / scale if scale > 0 else 0.0


class Run:
    """One reg_reflection output and its checks."""

    def __init__(self, path):
        self.path = path
        self.name = os.path.splitext(os.path.basename(path))[0] \
            .replace("reg_reflection_", "")
        self.directory = os.path.dirname(path)
        with netCDF4.Dataset(path) as nc:
            inp = nc.groups["input"]

            def val(name):
                v = inp.variables[name][:]
                return v[0] if np.ndim(v) else v.item() if hasattr(v, "item") \
                    else v

            self.n = int(val("imp_num"))
            self.te = float(val("slab_te"))
            self.self_on = str(val("sput_self")) == "on"
            self.reflect_on = str(val("sput_reflect")) == "on"
            self.table = str(val("sput_self_table_file"))
            sput = nc.groups["sputtering"]
            att = sput.getncattr
            names = sput.ncattrs()
            self.S = float(att("source_rate"))
            self.w_min = float(att("self_min_weight"))
            self.landed = float(att("self_landed"))
            self.redep = float(att("redeposited_total"))
            self.prompt = float(att("prompt_total"))
            self.T_self = float(att("self_sputtered_total"))
            self.mean_energy = float(att("self_mean_impact_energy"))
            self.n_self = int(att("fates_self_sputtered"))
            self.net = float(np.sum(sput.variables["net_erosion_self"][:]))
            self.gen_weight = np.array(sput.variables["generation_weight"][:])
            if self.reflect_on:
                self.T_r = float(att("reflected_total"))
                self.mean_R = float(att("reflected_mean_R"))
                self.carried = float(att("reflected_carried"))
                self.refl_energy = float(att("reflected_mean_energy"))
                self.refl_angle = float(att("reflected_mean_angle"))
                self.n_refl = int(att("fates_reflected")) \
                    if "fates_reflected" in names else 0
                self.per_elem = np.array(sput.variables["reflected"][:])
                self.V = np.array(sput.variables["reflection_weight"][:])
                self.M = np.array(sput.variables["reflection_landed"][:])

        tpath = self.table if os.path.isabs(self.table) \
            else os.path.join(self.directory, self.table)
        self.constant = False
        with h5py.File(tpath, "r") as f:
            if "reflection" in f:
                r = np.array(f["reflection"])
                y = np.array(f["yield"])
                atoms = np.array(f["reflected"])
                num = np.array(f["num_reflected"])
                stored = np.concatenate([atoms[i, j, :num[i, j]]
                    for i in range(num.shape[0])
                    for j in range(num.shape[1])])
                self.constant = bool(np.all(r == r.flat[0])
                    and np.all(y == y.flat[0])
                    and np.all(stored == stored[0]))
                self.R0 = float(r.flat[0])
                self.Y0 = float(y.flat[0])
                # As Flan has them: float32, widened
                self.S0 = float(stored[0][0])
                self.C0 = float(stored[0][1])
        self.checks = []
        if self.constant and self.reflect_on:
            if self.self_on:
                self.check_with_self()
            else:
                self.check_alone()
            self.check_start()

    def add(self, name, ok, detail):
        self.checks.append((name, bool(ok), detail))

    def check_alone(self):
        """Checks 1 to 3 without self-sputtering."""
        R0, V, M = self.R0, self.V.copy(), self.M
        V[0] = self.S
        K = int(np.max(np.nonzero(V)[0]))

        # Each reflection count's particle weight
        w = np.zeros(len(V))
        w[0] = self.S / self.n
        for k in range(1, len(V)):
            w[k] = w[k - 1] * R0
            if w[k] < self.w_min * (1 - 1e-12):
                w[k] = self.w_min
        N = V / w
        nl = M / w
        self.N = N

        # 1. Whole counts, and V_{k+1} from M_k
        frac = max(np.max(np.abs(N[:K + 1] - np.round(N[:K + 1]))),
            np.max(np.abs(nl[:K + 1] - np.round(nl[:K + 1]))))
        self.add("whole counts", frac < 1e-6, "largest fraction {:.1e}"
            .format(frac))
        worst = 0.0
        ok = True
        for k in range(K + 1):
            if k + 1 >= len(V):
                break
            p = w[k] * R0 / w[k + 1]
            if p >= 1 - 1e-12:
                err = rel(V[k + 1], R0 * M[k])
                ok &= err < TOL_EXACT if M[k] > 0 else V[k + 1] == 0
                worst = max(worst, err / TOL_EXACT)
            else:
                n_land = round(nl[k])
                sd = math.sqrt(n_land * p * (1 - p))
                dev = abs(round(N[k + 1]) - n_land * p)
                ok &= dev <= N_SIGMA * sd + 1
                worst = max(worst, dev / (N_SIGMA * sd + 1))
        self.add("V_{k+1} = R0 M_k", ok, "worst {:.2f} of the tolerance, "
            "deepest reflection {}".format(worst, K))

        # 2. The tallies agree
        sumM = M.sum()
        errs = [rel(self.T_r, R0 * self.landed),
            rel(self.per_elem.sum(), self.T_r),
            rel(self.carried, V[1:].sum()),
            rel(self.redep, (1 - R0) * self.landed),
            rel(self.landed, sumM),
            rel(self.mean_R, R0)]
        counts_ok = self.n_refl == round(N[1:].sum()) and self.T_self == 0.0 \
            and self.n_self == 0
        self.add("tallies agree", max(errs) < TOL_EXACT and counts_ok,
            "largest {:.1e}, {} reflected fates against {:.0f}".format(
            max(errs), self.n_refl, N[1:].sum()))

        # 3. The chain
        self.f0 = M[0] / V[0]
        self.fr = M[1:].sum() / V[1:].sum()
        T = V[1:].sum()
        self.T_pred = self.S * self.f0 * R0 / (1 - self.fr * R0)
        self.add("T_r = S f0 R0 / (1 - fr R0)", rel(T, self.T_pred) < TOL_T,
            "T_r/S {:.4f}, predicted {:.4f} (f_0 {:.4f}, f_r {:.4f})".format(
            T / self.S, self.T_pred / self.S, self.f0, self.fr))

    def check_with_self(self):
        """Checks 1 to 3 with self-sputtering."""
        R0, Y0 = self.R0, self.Y0
        errs = [rel(self.T_r, R0 * self.landed),
            rel(self.T_self, Y0 * self.landed),
            rel(self.mean_R, R0)]
        self.add("R0, Y0 times landed", max(errs) < TOL_EXACT,
            "largest {:.1e}".format(max(errs)))

        n = self.n_refl + self.n_self
        p = R0 / (R0 + Y0)
        sd = math.sqrt(n * p * (1 - p))
        self.add("split R0 : Y0", abs(self.n_refl - n * p)
            <= N_SIGMA * sd + 1, "{} reflected of {}, expected {:.0f} "
            "+- {:.0f}".format(self.n_refl, n, n * p, sd))

        carried = self.carried + self.gen_weight[1:].sum()
        expect = (R0 + Y0) * self.landed
        self.add("carried = (R0 + Y0) landed", rel(carried, expect) < TOL_T,
            "{:.4g} against {:.4g} atoms/s".format(carried, expect))

    def check_start(self):
        """Check 4: the reflected atoms' mean angle and energy."""
        angle = math.degrees(math.acos(self.C0))
        self.add("angle = acos(C0)", abs(self.refl_angle - angle) < 1e-9,
            "{:.9f} against {:.9f} deg".format(self.refl_angle, angle))
        e = self.S0 * self.mean_energy
        self.add("energy = S0 E_impact", rel(self.refl_energy, e) < TOL_E,
            "{:.3f} against {:.3f} eV".format(self.refl_energy, e))

    @property
    def passed(self):
        return all(ok for _, ok, _ in self.checks)


def plot(runs, directory):
    """Weight carried on per reflection count over the source, with
    f0 R0 (fr R0)^(k-1) for the constant runs without self-sputtering."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4))
    for r in runs:
        if not r.reflect_on:
            continue
        V = r.V.copy()
        V[0] = r.S
        k = np.nonzero(V)[0]
        line, = ax.semilogy(k, V[k] / r.S, "o", label=r.name)
        if r.constant and not r.self_on:
            kk = np.arange(0, k.max() + 1)
            model = np.where(kk == 0, 1.0, r.f0 * r.R0
                * (r.fr * r.R0) ** np.maximum(kk - 1, 0))
            ax.semilogy(kk, model, "-", color=line.get_color(), lw=1)
    ax.set_xlabel("times reflected k")
    ax.set_ylabel("V_k / S")
    ax.set_title("Reflection: weight per reflection count\n"
        "(line: f0 R0 (fr R0)^(k-1))", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(directory, "check_reflection.png")
    fig.savefig(out, dpi=120)
    return out


def main():
    directory = sys.argv[1] if len(sys.argv) > 1 else "."
    paths = sorted(glob.glob(os.path.join(directory, "reg_reflection_*.nc")))
    if not paths:
        print("No reg_reflection_*.nc files in " + directory)
        sys.exit(1)
    runs = [Run(p) for p in paths]
    by_name = {r.name: r for r in runs}

    failed = False
    n_checked = 0
    for r in runs:
        if r.constant and r.reflect_on:
            n_checked += 1
            print("{}: R0 = {}, Y0 = {}, S = {:.4g} atoms/s, landed/S = "
                "{:.4f}, reflected/S = {:.4f}".format(r.name, r.R0,
                r.Y0 if r.self_on else 0.0, r.S, r.landed / r.S,
                r.T_r / r.S))
            for name, ok, detail in r.checks:
                print("  {:4s} {:28s} {}".format("pass" if ok else "FAIL",
                    name, detail))
                failed |= not ok
        elif r.reflect_on:
            print("{} (info): Te = {} eV, mean R_N {:.4f}, reflected atoms "
                "leave with {:.1f} eV at {:.1f} deg (landing at {:.1f} eV)"
                .format(r.name, r.te, r.mean_R, r.refl_energy, r.refl_angle,
                r.mean_energy))
            twin = by_name.get(r.name.replace("w_te{:g}".format(r.te),
                "w_te{:g}_noref".format(r.te)))
            rows = [("self-sputtered/S", r.T_self, "T_self"),
                ("prompt/S", r.prompt, "prompt"),
                ("net erosion/S", r.net, "net")]
            for label, v, attr in rows:
                line = "  {:18s} {:.4f}".format(label, v / r.S)
                if twin is not None:
                    v0 = getattr(twin, attr)
                    line += " (without reflection {:.4f}, ratio {:.3f})".format(
                        v0 / twin.S, (v / r.S) / (v0 / twin.S)
                        if v0 != 0 else float("nan"))
                print(line)

    out = plot(runs, directory)
    print("Wrote " + out)
    if n_checked == 0:
        print("No constant-table runs (r05, r05_y03) to check.")
    print("FAILED" if failed or n_checked == 0 else "All checks passed")
    sys.exit(1 if failed or n_checked == 0 else 0)


if __name__ == "__main__":
    main()
