#!/usr/bin/env python3
"""
Checks the anomalous diffusion regression cases
(reg_anom_diffusion_<variant>.nc, made by reg_anom_diffusion in
regression/) against the diffusion equation with absorbing walls, and
plots them.

Every particle is W+ at rest at the same point, with no collisions or
atomic physics, so only the diffusion moves it, and a face absorbs it.
Flan counts each particle once per time step in the cell it's in and the
time frame nearest its time (the Nz output). The expected counts are the
same sum over the run's time steps of the probability of being in each
cell:

  Straight slab (B along +X)
    radial (y) and binormal (z) are independent 1D diffusions between
    absorbing walls, solved as sine series; nothing moves along x.
  Bent slab (x = R, B toroidal)
    the probability per unit R, P, follows
        dP/dt = d/dR (D dP/dR - (D / R) P),
    the cylindrical diffusion equation (1/R) d/dR (R D dn/dR) with
    n = P / R. The last term is the geometric drift D / R. The checker
    solves this on a fine grid with the drift scaled by a factor alpha,
    fits alpha to the shape of the R profiles (1 is the geometric drift,
    0 none), and also reports how far the counts are from alpha = 0.

Absorption is only checked at the end of each step, so a walk can cross
a wall and come back unnoticed within a step. The model allows for this
the usual way, moving each wall out by 0.5826 sqrt(2 D dt) (Broadie,
Glasserman and Kou's correction for discretely monitored barriers).

For each time frame (but the first and last two, which the time
boundaries cut) and each cell, the share of the particles there is
compared with the model, in units of its counting error
sqrt(p (1 - p) / N) with a floor; a run passes if the largest deviation is
below MAX_DEV. That alone would let D be a few percent off, so D is also
fitted to each diffusing direction's profiles over every frame (least
squares in the same units), and must come out within FIT_TOL of the
input. Before any particle can reach a wall, the counts must be exactly
N per step, which checks the frame bookkeeping.

Usage:
    python check_anom_diffusion.py [directory with the .nc files]

Writes check_anom_diffusion.png to that directory, prints a table, and
exits with status 1 if a check failed or no output files were found.
"""

import glob
import math
import os
import sys

import numpy as np
import netCDF4
from scipy.linalg import solve_banded

BETA = 0.5826        # discrete-monitoring correction of the walls
MAX_DEV = 5.0        # largest allowed deviation, in counting errors
FLOOR = 1e-3         # floor on the error of a share (model accuracy)
ALPHA_TOL = 0.15     # fitted drift factor within this of 1
ALPHAS = (0.0, 0.5, 1.0, 1.5, 2.0)   # drift factors tried in its fit
FIT_TOL = 0.02       # fitted D within this share of the input
FIT_SCALES = (0.94, 0.97, 1.0, 1.03, 1.06)   # D scalings tried in the fit
N_MODES = 3000       # terms of the sine series
N_GRID = 1000        # cells of the fine grid for the bent slab
SUBSTEPS = 4         # implicit sub-steps per time step on that grid


# ----------------------------------------------------------------------
# Reading a run
# ----------------------------------------------------------------------
class Run:
    """Inputs, grid and counts of one run."""

    def __init__(self, path):
        self.path = path
        self.name = os.path.splitext(os.path.basename(path))[0]
        self.short = self.name.replace("reg_anom_diffusion_", "")
        with netCDF4.Dataset(path) as nc:
            inp = nc["input"]

            def scalar(key):
                return float(np.ravel(inp[key][:])[0])

            def string(key):
                v = inp[key][:]
                return str(v[0] if np.ndim(v) else v)

            self.D_r = scalar("imp_anom_diff_rad")
            self.D_b = scalar("imp_anom_diff_binorm")
            self.dt = scalar("imp_time_step")
            self.n_imp = int(scalar("imp_num"))
            self.r0 = scalar("slab_major_radius")
            self.wall = string("slab_wall")
            self.start = np.array([scalar("imp_xstart_val"),
                                   scalar("imp_ystart_val"),
                                   scalar("imp_zstart_val")])
            geo = nc["geometry"]
            self.times = np.array(geo["time"][:], dtype=float)
            self.edges = [np.array(geo[k][:], dtype=float)
                          for k in ("grid_x", "grid_y", "grid_z")]
            self.counts = np.array(nc["output"]["Nz"][:], dtype=float)

    @property
    def bent(self):
        return self.r0 > 0.0

    def step_times(self):
        """
        Time of every record: 0 (the start), then after each step,
        summed one step at a time as the particles' clocks are, up to the
        end of the background.
        """
        n = int(math.floor(self.times[-1] / self.dt)) + 2
        t = np.concatenate(([0.0], np.cumsum(np.full(n, self.dt))))
        return t[t <= self.times[-1]]

    def frame_of(self, t):
        """Nearest frame of each time, as Flan picks it."""
        i = np.clip(np.searchsorted(self.times, t), 1, len(self.times) - 1)
        lower = t - self.times[i - 1] <= self.times[i] - t
        return np.where(lower, i - 1, i)


# ----------------------------------------------------------------------
# Models: probability of each cell at each step time
# ----------------------------------------------------------------------
def start_cell(edges, x0):
    """Index of the cell holding x0."""
    return int(np.searchsorted(edges, x0) - 1)


def point_mass(edges, x0, nt):
    """No diffusion in this direction: all in the start cell."""
    p = np.zeros((nt, len(edges) - 1))
    p[:, start_cell(edges, x0)] = 1.0
    return p


def sine_series(edges, x0, D, dt, t):
    """
    Probability of each cell for a 1D diffusion between absorbing walls
    at the outer edges (moved out by BETA sqrt(2 D dt)), from x0 at
    t = 0: the integral over each cell of

        n(x, t) = (2 / W) sum_m sin(k_m (x - a)) sin(k_m (x0 - a))
                  exp(-k_m^2 D t),   k_m = m pi / W.
    """
    if D <= 0.0:
        return point_mass(edges, x0, len(t))
    shift = BETA * math.sqrt(2.0 * D * dt)
    a = edges[0] - shift
    W = edges[-1] - edges[0] + 2.0 * shift
    k = np.arange(1, N_MODES + 1) * math.pi / W
    # Integral of sin(k (x - a)) over each cell: (cos lo - cos hi) / k
    cell = (np.cos(np.outer(k, edges[:-1] - a))
            - np.cos(np.outer(k, edges[1:] - a))) / k[:, None]
    amp = (2.0 / W) * np.sin(k * (x0 - a))
    p = np.exp(-np.outer(t, k * k * D)) @ (amp[:, None] * cell)
    # The series converges slowly near t = 0: the start is exact
    p[t == 0.0] = point_mass(edges, x0, 1)[0]
    return p


def cylinder(edges, r0, D, dt, t, alpha=1.0):
    """
    Probability of each R cell for the radial diffusion in a cylinder,
    solved on a fine grid between the walls (moved out by BETA sqrt(2 D
    dt)) with implicit Euler sub-steps. The flux between grid cells is

        F = -D dP/dR + (D / R) P,

    the second term the geometric drift, scaled by alpha (0 leaves it
    out).
    Returns the cell probabilities at each of the times t, which must be
    0, dt, 2 dt, ...
    """
    shift = BETA * math.sqrt(2.0 * D * dt)
    lo, hi = edges[0] - shift, edges[-1] + shift
    h = (hi - lo) / N_GRID
    xc = lo + (np.arange(N_GRID) + 0.5) * h      # grid centers
    xf = lo + np.arange(N_GRID + 1) * h          # grid faces
    v = alpha * D / xf

    # Implicit Euler matrix (I - tau A) in banded form. A P is the
    # divergence of the flux, with P = 0 beyond the walls (absorbing).
    tau = dt / SUBSTEPS
    diff = D / (h * h)
    adv = v / (2.0 * h)
    main = np.full(N_GRID, 2.0 * diff)
    upper = np.full(N_GRID - 1, -diff)
    lower = np.full(N_GRID - 1, -diff)
    # Centered advection: flux at face j+1/2 has v (P_j + P_{j+1}) / 2
    main += adv[1:] - adv[:-1]
    upper += adv[1:-1]
    lower -= adv[1:-1]
    # P = 0 on the wall faces themselves: a ghost value of -P beyond
    # each, which triples the diffusion there and stops the advection
    main[0] += diff + adv[0]
    main[-1] += diff - adv[-1]
    ab = np.zeros((3, N_GRID))
    ab[0, 1:] = tau * upper
    ab[1, :] = 1.0 + tau * main
    ab[2, :-1] = tau * lower

    # Overlap of each grid cell with each output cell
    overlap = np.clip(np.minimum(xf[1:, None], edges[None, 1:])
                      - np.maximum(xf[:-1, None], edges[None, :-1]),
                      0.0, None) / h

    P = np.zeros(N_GRID)
    P[int((r0 - lo) / h)] = 1.0     # grid-cell probabilities
    out = np.zeros((len(t), len(edges) - 1))
    out[0] = point_mass(edges, r0, 1)[0]
    for n in range(1, len(t)):
        for _ in range(SUBSTEPS):
            P = solve_banded((1, 1), ab, P)
        out[n] = P @ overlap
    return out


# ----------------------------------------------------------------------
# Comparing
# ----------------------------------------------------------------------
def frame_sums(run, p_t):
    """Sum of per-step probabilities over the steps in each frame."""
    t = run.step_times()
    frames = run.frame_of(t)
    out = np.zeros((len(run.times),) + p_t.shape[1:])
    np.add.at(out, frames, p_t)
    steps = np.bincount(frames, minlength=len(run.times))
    return out, steps


def deviation(data, model, steps, n_imp, frames):
    """Largest |data - model| share over the frames, in counting errors."""
    d = data[frames] / (steps[frames, None] * n_imp)
    m = model[frames] / steps[frames, None]
    err = np.sqrt(np.clip(m * (1.0 - m), 0.0, None) / n_imp + FLOOR ** 2)
    return float(np.max(np.abs(d - m) / err))


class Check:
    def __init__(self, run):
        self.run = run
        self.rows = []      # (what, value, ok)
        self.series = {}    # for the plot

    def add(self, what, value, ok):
        self.rows.append((what, value, ok))

    @property
    def passed(self):
        return all(ok for _, _, ok in self.rows)


def cell_probs(run, t, D_r, D_b, alpha=1.0):
    """
    Probability of each cell of each direction at the step times t, for
    the given coefficients: a list of three (len(t), cells) arrays, each
    direction's own (its sum is its own survival).
    """
    if run.bent:
        return [cylinder(run.edges[0], run.start[0], D_r, run.dt, t,
                         alpha),
                point_mass(run.edges[1], run.start[1], len(t)),
                point_mass(run.edges[2], run.start[2], len(t))]
    return [point_mass(run.edges[0], run.start[0], len(t)),
            sine_series(run.edges[1], run.start[1], D_r, run.dt, t),
            sine_series(run.edges[2], run.start[2], D_b, run.dt, t)]


def marginal_models(run, p):
    """
    Expected counts per frame of each direction's cells (the cell
    probabilities times the other directions' survival, summed over the
    steps of each frame), the expected survival per frame, and the number
    of steps in each frame.
    """
    surv_t = np.prod([pi.sum(axis=1) for pi in p], axis=0)
    model = []
    for d in range(3):
        own = p[d].sum(axis=1)
        others = surv_t / np.where(own > 0, own, 1.0)
        m, steps = frame_sums(run, p[d] * others[:, None])
        model.append(m)
    surv, _ = frame_sums(run, surv_t[:, None])
    return model, surv, steps


def chi2(data, model, steps, n_imp, frames):
    """Sum of squared deviations of the shares, in counting errors."""
    d = data[frames] / (steps[frames, None] * n_imp)
    m = model[frames] / steps[frames, None]
    err2 = np.clip(m * (1.0 - m), 1e-12, None) / n_imp
    return float(np.sum((d - m) ** 2 / err2))


def fit_scale(run, t, marg, frames, d):
    """
    The factor on the coefficient of direction d (1: radial, 2:
    binormal; the radial R on the bent slab) that best fits that
    direction's profiles: chi2 at FIT_SCALES, and the minimum of a
    parabola through them.
    """
    k = 0 if run.bent else d
    chis = []
    for f in FIT_SCALES:
        D_r = run.D_r * (f if d == 1 or run.bent else 1.0)
        D_b = run.D_b * (f if d == 2 else 1.0)
        model, _, steps = marginal_models(run, cell_probs(run, t, D_r,
                                                          D_b))
        chis.append(chi2(marg[k], model[k], steps, run.n_imp, frames))
    a, b, _ = np.polyfit(FIT_SCALES, chis, 2)
    return -b / (2.0 * a) if a > 0 else float("nan")


def check(run):
    c = Check(run)
    t = run.step_times()
    marg = {d: run.counts.sum(axis=tuple(a for a in (1, 2, 3)
                                         if a != d + 1))
            for d in range(3)}

    p = cell_probs(run, t, run.D_r, run.D_b)
    model, surv, steps = marginal_models(run, p)

    frames = np.arange(1, len(run.times) - 2)
    names = ("x", "y", "z") if not run.bent else ("R", "Z", "phi")
    for d in range(3):
        dev = deviation(marg[d], model[d], steps, run.n_imp, frames)
        c.add(f"{names[d]} profile, max deviation", dev, dev < MAX_DEV)

    # D fitted to each diffusing direction
    for d, D, name in ((1, run.D_r, "D_r"), (2, run.D_b, "D_b")):
        if D <= 0.0 or (run.bent and d == 2):
            continue
        scale = fit_scale(run, t, marg, frames, d)
        c.add(f"{name} fitted / input", scale,
              abs(scale - 1.0) < FIT_TOL)

    data_surv = run.counts.sum(axis=(1, 2, 3))
    dev = deviation(data_surv[:, None], surv, steps, run.n_imp, frames)
    c.add("survival, max deviation", dev, dev < MAX_DEV)

    # Before anything can be absorbed, every particle counts every step
    early = frames[(surv[frames, 0] / steps[frames]) > 1.0 - 1e-12]
    exact = bool(np.all(data_surv[early] == steps[early] * run.n_imp))
    c.add(f"exact counts in the {len(early)} frames before any can be "
          "absorbed", float(exact), exact)

    final = data_surv[frames[-1]] / (steps[frames[-1]] * run.n_imp)
    c.add("surviving at the end (data)", final, True)
    c.add("surviving at the end (model)",
          surv[frames[-1], 0] / steps[frames[-1]], True)

    if run.bent:
        # The drift factor: fitted to the shape of the R profiles, the
        # shares of the survivors in each cell, with their counting
        # error among the survivors (the survival depends on alpha too,
        # but the shape is where the drift shows)
        n_surv = run.n_imp * surv[frames, 0] / steps[frames]
        d = marg[0][frames] / marg[0][frames].sum(axis=1, keepdims=True)
        err2 = d * (1.0 - d) / n_surv[:, None] + 1e-12

        def shape_fit(alpha):
            p_a = cell_probs(run, t, run.D_r, run.D_b, alpha)
            m = marginal_models(run, p_a)[0][0][frames]
            share = m / m.sum(axis=1, keepdims=True)
            dev = np.abs(d - share) / np.sqrt(err2 + FLOOR ** 2)
            return float(np.sum((d - share) ** 2 / err2)), \
                float(np.max(dev)), m

        fits = [shape_fit(a) for a in ALPHAS]
        a2, a1, _ = np.polyfit(ALPHAS, [f[0] for f in fits], 2)
        alpha = -a1 / (2.0 * a2) if a2 > 0 else float("nan")
        c.add("geometric drift factor fitted (1 expected)", alpha,
              abs(alpha - 1.0) < ALPHA_TOL)
        c.add("R shape without the drift, max deviation",
              fits[ALPHAS.index(0.0)][1], True)
        c.series["nodrift"] = np.zeros_like(model[0])
        c.series["nodrift"][frames] = fits[ALPHAS.index(0.0)][2]

    c.series.update(dict(marg=marg, model=model, steps=steps,
                         frames=frames, surv=surv, data_surv=data_surv))
    return c


# ----------------------------------------------------------------------
# Plot and main
# ----------------------------------------------------------------------
def plot(checks, directory):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(len(checks), 2, squeeze=False,
                             figsize=(10, 3.2 * len(checks)))
    for row, c in zip(axes, checks):
        run, s = c.run, c.series
        steps, frames = s["steps"], s["frames"]
        t_us = run.times * 1e6
        ax = row[0]
        ax.plot(t_us[frames], s["data_surv"][frames]
                / (steps[frames] * run.n_imp), "k.", ms=3, label="Flan")
        ax.plot(t_us[frames], s["surv"][frames, 0] / steps[frames], "C3-",
                label="diffusion equation")
        ax.set_xlabel("t (µs)")
        ax.set_ylabel("surviving")
        ax.set_title(run.short)
        ax.legend(fontsize=8)

        ax = row[1]
        d = 0 if run.bent else (1 if run.D_r > 0 else 2)
        edges = run.edges[d]
        centers = 0.5 * (edges[1:] + edges[:-1]) * 1e3
        for f, col in zip(frames[[len(frames) // 8, len(frames) // 2,
                                  -1]], ("C0", "C1", "C2")):
            share = s["marg"][d][f] / (steps[f] * run.n_imp)
            ax.plot(centers, share, "o", color=col, ms=4,
                    label=f"{t_us[f]:.0f} µs")
            ax.plot(centers, s["model"][d][f] / steps[f], "-", color=col)
            if "nodrift" in s:
                ax.plot(centers, s["nodrift"][f] / steps[f], ":",
                        color=col)
        ax.set_xlabel(("R" if run.bent else "yz"[d - 1]) + " (mm)")
        ax.set_ylabel("share of particles")
        ax.legend(fontsize=8, loc="best", title="dots Flan, lines model"
                  + (", dotted no drift" if run.bent else ""))
    fig.tight_layout()
    out = os.path.join(directory, "check_anom_diffusion.png")
    fig.savefig(out, dpi=120)
    print(f"Wrote {out}")


def main():
    directory = sys.argv[1] if len(sys.argv) > 1 else "."
    paths = sorted(glob.glob(os.path.join(directory,
                                          "reg_anom_diffusion_*.nc")))
    if not paths:
        print(f"No reg_anom_diffusion_*.nc files in {directory}")
        return 1

    checks = [check(Run(p)) for p in paths]
    ok = True
    for c in checks:
        print(f"\n{c.run.short}: D_r = {c.run.D_r}, D_b = {c.run.D_b} "
              f"m2/s, {'bent' if c.run.bent else 'straight'} slab"
              + (f", wall {c.run.wall}" if c.run.wall != "none" else ""))
        for what, value, good in c.rows:
            print(f"  {'ok  ' if good else 'FAIL'} {what}: {value:.4g}")
        ok &= c.passed
    plot(checks, directory)
    print("\nAll passed" if ok else "\nSome checks FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
