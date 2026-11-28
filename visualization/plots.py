"""Matplotlib figures for the MAGSHIELD experiments.

Design rules used throughout (so the figures read as one system):
  * fixed categorical hue order for series (never cycled), with distinct line
    styles as a secondary encoding for colour-vision deficiency;
  * a reserved status colour for "hit" (critical) that is never reused;
  * SI units on every axis label, a legend whenever there are >= 2 series,
    recessive grid, equal aspect ratio for geometric plots.
"""

from __future__ import annotations

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]
LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1, 1, 1)), (0, (3, 1)), (0, (1, 1))]
STATUS_HIT = "#d03b3b"
STATUS_GOOD = "#0ca30c"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
SURFACE = "#fcfcfb"
GRID = "#e4e3df"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": INK_SOFT, "axes.labelcolor": INK, "xtick.color": INK_SOFT, "ytick.color": INK_SOFT,
    "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "font.size": 10, "axes.titlesize": 11, "figure.dpi": 150, "lines.linewidth": 1.6,
})


def _fmt_b(b: float) -> str:
    return f"B = {b:g} T"


# ---------------------------------------------------------------------------
# 1. Trajectories for several field strengths (experiment 1)
# ---------------------------------------------------------------------------
def plot_trajectories_xy(result, path: str) -> None:
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    for i, (bz, traj, rl) in enumerate(zip(result.b_values, result.trajectories, result.analytical_larmor_radius)):
        _, pos, _ = traj.sample(1500)
        label = _fmt_b(bz) + ("  (straight line)" if bz == 0 else f"  r_L = {rl:.3g} m")
        ax.plot(pos[:, 0], pos[:, 1], color=SERIES[i % len(SERIES)], ls=LINESTYLES[i % len(LINESTYLES)], label=label)
        ax.plot(pos[-1, 0], pos[-1, 1], "o", ms=5, color=SERIES[i % len(SERIES)], mec=SURFACE, mew=1)
    ax.plot(0, 0, "s", ms=6, color=INK, label="start (0, 0), v along +x")
    ax.annotate("B along +z (out of page)", xy=(0.02, 0.98), xycoords="axes fraction", va="top", color=INK_SOFT)
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"{result.kinetic_energy_mev:g} MeV proton in a uniform magnetic field "
                 f"(arc length {result.path_length:g} m each)")
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend(loc="lower left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 2. Field lines of the current loop (meridional plane)
# ---------------------------------------------------------------------------
def _loops(field):
    return list(field.fields) if hasattr(field, "fields") else [field]


def plot_field_lines(field, path: str, extent: float | None = None, region=None, n: int = 161, title: str = "") -> None:
    """Streamlines of B in the plane y = 0 (containing the coil axis) + |B| as colour.

    Works for any assembly of z-axis loops (single loop, Helmholtz pair, solenoid)."""
    loops = _loops(field)
    R = max(l.radius for l in loops)
    extent = extent or 3.0 * R
    xs = np.linspace(-extent, extent, n)
    zs = np.linspace(-extent, extent, n)
    X, Z = np.meshgrid(xs, zs)
    pts = np.column_stack([X.ravel(), np.zeros(X.size), Z.ravel()])
    B = field.B(pts)
    Bx, Bz = B[:, 0].reshape(X.shape), B[:, 2].reshape(X.shape)
    Bmag = np.hypot(Bx, Bz)

    fig, ax = plt.subplots(figsize=(7.5, 6.8))
    pcm = ax.pcolormesh(X, Z, Bmag, cmap="Blues", shading="auto",
                        norm=matplotlib.colors.LogNorm(vmin=max(Bmag.min(), 1e-5 * Bmag.max()), vmax=Bmag.max()))
    ax.streamplot(xs, zs, Bx, Bz, color=INK_SOFT, linewidth=0.7, density=1.4, arrowsize=0.8)
    cb = fig.colorbar(pcm, ax=ax, pad=0.02)
    cb.set_label("|B| [T] (log scale)")
    cx = [s * l.radius for l in loops for s in (-1, 1)]
    cz = [l.center[2] for l in loops for _ in (0, 1)]
    ax.plot(cx, cz, "o", color=SERIES[1], ms=7, mec=SURFACE, label="coil conductor (cross-section)")
    if region is not None:
        ax.add_patch(Circle((region.center[0], region.center[2]), region.radius, fill=False, ec=STATUS_HIT, lw=1.6,
                            ls="--", label="protected region"))
    ax.set_xlabel("x [m]")
    ax.set_ylabel("z [m]  (coil axis)")
    b0 = float(np.linalg.norm(field.B([0.0, 0.0, 0.0])))
    total_I = sum(l.current for l in loops)
    ax.set_title((title or f"{len(loops)} loop(s), R = {R:g} m, {total_I:.3g} A-turns total") +
                 f": field lines in the plane y = 0\nB(centre) = {b0:.3g} T  (Biot-Savart, {loops[0].n_segments} segments per loop)")
    ax.set_aspect("equal")
    ax.grid(False)
    ax.legend(loc="upper right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 3. 2D particle distribution for the coil experiment (experiment 3)
# ---------------------------------------------------------------------------
def plot_particle_distribution(result, path: str) -> None:
    cfg, region = result.config, result.region
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 6.3), gridspec_kw={"width_ratios": [1.35, 1]})

    # (a) trajectories in the mid-plane z = 0 of the Helmholtz pair
    for traj in result.trajectories:
        _, pos, _ = traj.sample(800)
        hit = traj.status == "hit"
        ax.plot(pos[:, 0], pos[:, 1], color=STATUS_HIT if hit else SERIES[0], lw=1.0 if hit else 0.7,
                alpha=1.0 if hit else 0.75)
    ax.add_patch(Circle((0, 0), cfg.coil_radius, fill=False, ec=SERIES[1], lw=2.0, ls="--",
                        label=f"Helmholtz pair R = {cfg.coil_radius:g} m (coils at z = ±{cfg.coil_radius / 2:g} m, projected)"))
    ax.add_patch(Circle(region.center[:2], region.radius, fc=STATUS_HIT, alpha=0.18, ec=STATUS_HIT, lw=1.4,
                        label=f"protected sphere, r = {region.radius:g} m"))
    ax.add_patch(Circle((0, 0), cfg.boundary_radius, fill=False, ec=INK_SOFT, lw=0.8, ls=":", label="simulation boundary"))
    ax.plot([], [], color=SERIES[0], lw=1.2, label="deflected / escaped")
    ax.plot([], [], color=STATUS_HIT, lw=1.2, label="hit (protected region)")
    ax.set_xlim(-cfg.boundary_radius * 1.05, cfg.boundary_radius * 1.05)
    ax.set_ylim(-cfg.boundary_radius * 1.05, cfg.boundary_radius * 1.05)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    s = result.summary
    ax.set_title(f"{cfg.kinetic_energy_mev:g} MeV protons, I = {cfg.coil_current:.3g} A-turns per coil, plane z = 0\n"
                 f"hits {s.hits}/{s.total_particles} (field off: {s.baseline_hits}), "
                 f"efficiency = {s.efficiency:.3f}, incremental = {s.incremental_efficiency:.3f}", fontsize=10)
    ax.legend(loc="upper left", fontsize=8)

    # (b) impact parameter vs. minimum distance
    b = np.asarray(cfg.impact_parameters)
    dmin_on = np.array([m.min_distance_to_region_m for m in result.per_particle])
    dmin_off = np.array([m.min_distance_to_region_m for m in result.baseline_per_particle])
    hits_on = np.array([m.status == "hit" for m in result.per_particle])
    ax2.axhline(0, color=STATUS_HIT, lw=1, ls="--")
    ax2.plot(b, dmin_off, color=INK_SOFT, ls=":", marker=".", ms=5, label="field off (baseline)")
    ax2.plot(b, dmin_on, color=SERIES[0], marker="o", ms=4, mec=SURFACE, label="field on")
    ax2.scatter(b[hits_on], dmin_on[hits_on], s=55, color=STATUS_HIT, zorder=5, label="hit with field on")
    ax2.set_xlabel("impact parameter b [m]  (launch at x = %g m, v along +x)" % (-cfg.launch_distance))
    ax2.set_ylabel("minimum signed distance to protected sphere [m]")
    ax2.set_title("Closest approach per particle (negative = inside region)")
    ax2.legend(loc="upper left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 4. Analytical vs. simulated Larmor radius + convergence
# ---------------------------------------------------------------------------
def plot_larmor_comparison(result, convergence, path: str) -> None:
    from simulation import physics

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12.5, 5))
    p0 = result.trajectories[0].particle
    b_curve = np.logspace(-3, 1, 200)
    ax.loglog(b_curve, physics.larmor_radius(p0.momentum_magnitude, p0.charge, b_curve), color=INK_SOFT, lw=1.2,
              label="analytical  r_L = p / (|q| B)")
    bs = [b for b in result.b_values if b > 0]
    rs = [r for b, r in zip(result.b_values, result.simulated_larmor_radius) if b > 0]
    errs = [e for b, e in zip(result.b_values, result.larmor_relative_error) if b > 0]
    ax.loglog(bs, rs, "o", ms=7, color=SERIES[0], mec=SURFACE, label="simulated (circle fit to trajectory)")
    for b, r, e in zip(bs, rs, errs):
        ax.annotate(f"rel. err {e:.1e}", (b, r), textcoords="offset points", xytext=(8, 6), fontsize=8, color=INK_SOFT)
    ax.set_xlabel("B [T]")
    ax.set_ylabel("Larmor radius r_L [m]")
    ax.set_title(f"{result.kinetic_energy_mev:g} MeV proton: gyro-radius vs. field (B = 0 omitted, r_L = inf)")
    ax.legend(fontsize=8.5)

    ax2.loglog(convergence.rtols, convergence.larmor_relative_error, "o-", color=SERIES[0], mec=SURFACE,
               label="|r_sim - r_L| / r_L")
    ax2.loglog(convergence.rtols, convergence.energy_drift, "s--", color=SERIES[1], mec=SURFACE,
               label="max |T(t) - T0| / T0")
    ax2.set_xlabel("relative tolerance rtol  (atol_p = rtol * p0, atol_r = 1e-2 rtol m)")
    ax2.set_ylabel("relative error")
    ax2.set_title(f"Convergence with tolerance, B = {convergence.bz:g} T, one gyro-period (DOP853)")
    ax2.invert_xaxis()
    for r, n in zip(convergence.rtols, convergence.n_rhs_evaluations):
        ax2.annotate(f"{n} evals", (r, convergence.larmor_relative_error[convergence.rtols.index(r)]),
                     textcoords="offset points", xytext=(0, -14), fontsize=7.5, ha="center", color=INK_SOFT)
    ax2.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 5. Metrics summary
# ---------------------------------------------------------------------------
def plot_metrics_summary(result, sweep, path: str) -> None:
    """Left: table of experiment-1 metrics. Right: shielding metrics vs. coil current."""
    fig, (ax_t, ax) = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"width_ratios": [1.25, 1]})
    ax_t.axis("off")
    cols = ["B [T]", "r_L exact [m]", "r_L sim. [m]", "rel. err.", "defl. [deg]", "T_final [MeV]", "|dT/T| max", "evals"]
    rows = []
    for bz, ra, rs, e, m in zip(result.b_values, result.analytical_larmor_radius, result.simulated_larmor_radius,
                                result.larmor_relative_error, result.metrics):
        rows.append([f"{bz:g}", "inf" if not np.isfinite(ra) else f"{ra:.5f}", "inf" if not np.isfinite(rs) else f"{rs:.5f}",
                     "-" if np.isnan(e) else f"{e:.1e}", f"{m.deflection_angle_deg:.2f}", f"{m.final_kinetic_energy_mev:.9f}",
                     f"{m.relative_energy_drift:.1e}", f"{m.n_rhs_evaluations}"])
    widths = [0.08, 0.15, 0.15, 0.11, 0.12, 0.16, 0.13, 0.08]
    tbl = ax_t.table(cellText=rows, colLabels=cols, loc="center", cellLoc="center", colWidths=widths)
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8)
    tbl.scale(1.0, 1.6)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor(GRID)
        if r == 0:
            cell.set_text_props(weight="bold", color=INK)
    ax_t.set_title(f"Experiment 1: {result.kinetic_energy_mev:g} MeV proton, uniform B, arc length {result.path_length:g} m",
                   fontsize=10)

    currents = [r.config.coil_current for r in sweep]
    eff = [r.summary.efficiency for r in sweep]
    inc = [r.summary.incremental_efficiency for r in sweep]
    ax.plot(currents, eff, "o-", color=SERIES[0], mec=SURFACE, label="efficiency = 1 - hits/total")
    ax.plot(currents, inc, "s--", color=SERIES[1], mec=SURFACE, label="incremental = 1 - hits/hits(field off)")
    for I, r in zip(currents, sweep):
        ax.annotate(f"{r.summary.hits} hits", (I, r.summary.efficiency), textcoords="offset points", xytext=(0, 8),
                    ha="center", fontsize=7.5, color=INK_SOFT)
    ax.axhline(0, color=GRID, lw=0.8)
    ax.set_xlabel("current per coil I [A-turns]  (Helmholtz pair)")
    ax.set_ylabel("shielding efficiency (dimensionless)")
    c0 = sweep[0].config
    ax.set_title(f"Experiment 3: Helmholtz R = {c0.coil_radius:g} m, sphere r = {c0.protected_radius:g} m, "
                 f"{len(c0.impact_parameters)} protons x {c0.kinetic_energy_mev:g} MeV", fontsize=10)
    ax.set_ylim(min(-0.05, min(v for v in inc if np.isfinite(v)) - 0.05), 1.08)
    ax.legend(loc="lower right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 6. Energy sweep (isotropic 3D flux)
# ---------------------------------------------------------------------------
def _errbars(fracs, cis):
    lo = np.array([max(f - c[0], 0.0) for f, c in zip(fracs, cis)])
    hi = np.array([max(c[1] - f, 0.0) for f, c in zip(fracs, cis)])
    return np.vstack([lo, hi])


def plot_energy_sweep(sweep, path: str) -> None:
    from simulation.experiments import hit_latitudes

    cfg, base = sweep.config, sweep.baseline
    E = [r.kinetic_energy_mev for r in sweep.runs]
    hit = [r.hit_fraction for r in sweep.runs]
    coil = [r.coil_hit_fraction for r in sweep.runs]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={"width_ratios": [1.3, 1]})
    ax.axhline(cfg.geometric_hit_fraction, color=INK_SOFT, lw=1.0, ls=":",
               label=f"analytical field-off fraction (r_p/R_launch)² = {cfg.geometric_hit_fraction:.4f}")
    ax.axhspan(*base.hit_fraction_ci, color=INK_SOFT, alpha=0.12,
               label=f"field off, Monte-Carlo: {base.summary.hits}/{base.summary.total_particles} (95 % CI)")
    ax.errorbar(E, hit, yerr=_errbars(hit, [r.hit_fraction_ci for r in sweep.runs]), fmt="o-", color=STATUS_HIT,
                mec=SURFACE, capsize=3, label="hit protected sphere (field on)")
    ax.errorbar(E, coil, yerr=_errbars(coil, [r.coil_hit_fraction_ci for r in sweep.runs]), fmt="s--", color=SERIES[1],
                mec=SURFACE, capsize=3, label="absorbed in coil conductor")
    for r in sweep.runs:
        ax.annotate(f"{r.rigidity_tm:.2f} T·m", (r.kinetic_energy_mev, r.hit_fraction), textcoords="offset points",
                    xytext=(0, -16), ha="center", fontsize=7.5, color=INK_SOFT)
    ax.set_xscale("log")
    ax.set_xlabel("proton kinetic energy [MeV]  (labels: magnetic rigidity p/q)")
    ax.set_ylabel("fraction of launched protons")
    ax.set_ylim(bottom=0)
    ax.set_title(f"Experiment 4: isotropic flux, {sweep.geometry} coil, R = {cfg.coil_radius:g} m, "
                 f"{cfg.total_ampere_turns:.3g} A-turns, sphere r = {cfg.protected_radius:g} m, "
                 f"N = {cfg.n_particles} per energy", fontsize=10)
    ax.legend(fontsize=8.5, loc="upper left")

    # (b) where do the hits land? latitude on the protected sphere, field off vs. lowest energy on
    bins = np.linspace(-90, 90, 19)
    lat_off = hit_latitudes(base)
    ax2.hist(lat_off, bins=bins, color=INK_SOFT, alpha=0.35, label=f"field off ({len(lat_off)} hits)")
    for r, col, ls in zip(sweep.runs[:2], (STATUS_HIT, SERIES[1]), ("-", "--")):
        lat = hit_latitudes(r)
        ax2.hist(lat, bins=bins, histtype="step", lw=1.8, color=col, ls=ls,
                 label=f"{r.kinetic_energy_mev:g} MeV, field on ({len(lat)} hits)")
    ax2.set_xlabel("latitude of hit point on protected sphere [deg]  (90 = coil axis +z)")
    ax2.set_ylabel("hits per 10 deg bin")
    ax2.set_title("Where hits land: an exclusion band would reveal forbidden (Störmer) cones", fontsize=10)
    ax2.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 7. 3D trajectories (subset) for one isotropic run
# ---------------------------------------------------------------------------
def plot_trajectories_3d(result, path: str, n_show: int = 60, seed: int = 0) -> None:
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    rng = np.random.default_rng(seed)
    trajs = result.trajectories
    hits = [t for t in trajs if t.status == "hit"]
    coil = [t for t in trajs if t.status == "coil_hit"]
    esc = [t for t in trajs if t.status == "escaped"]
    pick = lambda lst, k: [lst[i] for i in rng.choice(len(lst), size=min(k, len(lst)), replace=False)] if lst else []
    shown = pick(esc, n_show // 2) + pick(coil, n_show // 4) + pick(hits, n_show // 4)

    fig = plt.figure(figsize=(8.5, 7.5))
    ax = fig.add_subplot(111, projection="3d")
    colors = {"escaped": SERIES[0], "coil_hit": SERIES[1], "hit": STATUS_HIT}
    for t in shown:
        pos = t.positions
        ax.plot(pos[:, 0], pos[:, 1], pos[:, 2], color=colors[t.status], lw=0.8, alpha=0.8)
    th = np.linspace(0, 2 * np.pi, 200)
    for l in _loops(result.field):
        ax.plot(l.radius * np.cos(th) + l.center[0], l.radius * np.sin(th) + l.center[1], np.full_like(th, l.center[2]),
                color=SERIES[1], lw=2.5)
    u, v = np.mgrid[0:2 * np.pi:30j, 0:np.pi:15j]
    rp = result.region.radius
    ax.plot_wireframe(rp * np.cos(u) * np.sin(v), rp * np.sin(u) * np.sin(v), rp * np.cos(v), color=STATUS_HIT, lw=0.4, alpha=0.5)
    for s, lab in (("escaped", "deflected / escaped"), ("coil_hit", "absorbed in coil"), ("hit", "hit protected sphere")):
        ax.plot([], [], [], color=colors[s], label=lab)
    ax.plot([], [], [], color=SERIES[1], lw=2.5, label="coil conductor")
    L = result.region.radius * 0 + max(l.radius for l in _loops(result.field)) * 2.2
    ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_zlim(-L, L)
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]"); ax.set_zlabel("z [m]")
    ax.set_box_aspect((1, 1, 1))
    s = result.summary
    ax.set_title(f"{result.kinetic_energy_mev:g} MeV protons, {result.geometry} coil: {len(shown)} of {s.total_particles} trajectories\n"
                 f"hits {s.hits}, coil {s.coil_hits}, escaped {s.deflected}", fontsize=10)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 8. Geometry comparison
# ---------------------------------------------------------------------------
def plot_geometry_comparison(comp, path: str) -> None:
    cfg = comp.config
    names = ["field off"] + [r.geometry for r in comp.runs]
    runs = [comp.baseline] + comp.runs
    hit = [r.hit_fraction for r in runs]
    coil = [r.coil_hit_fraction for r in runs]
    x = np.arange(len(names))
    w = 0.36
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    ax.bar(x - w / 2, hit, w, color=STATUS_HIT, label="hit protected sphere",
           yerr=_errbars(hit, [r.hit_fraction_ci for r in runs]), capsize=3, ecolor=INK_SOFT)
    ax.bar(x + w / 2, coil, w, color=SERIES[1], label="absorbed in coil conductor",
           yerr=_errbars(coil, [r.coil_hit_fraction_ci for r in runs]), capsize=3, ecolor=INK_SOFT)
    for xi, r in zip(x, runs):
        ax.annotate(f"{r.summary.hits}", (xi - w / 2, r.hit_fraction), textcoords="offset points", xytext=(0, 4), ha="center", fontsize=8)
        ax.annotate(f"{r.summary.coil_hits}", (xi + w / 2, r.coil_hit_fraction), textcoords="offset points", xytext=(0, 4), ha="center", fontsize=8)
    ax.axhline(cfg.geometric_hit_fraction, color=INK_SOFT, ls=":", lw=1, label="analytical field-off fraction")
    ax.set_xticks(x, names)
    ax.set_ylabel("fraction of launched protons")
    ax.set_title(f"Experiment 5: {comp.kinetic_energy_mev:g} MeV protons, R = {cfg.coil_radius:g} m, "
                 f"{cfg.total_ampere_turns:.3g} A-turns total, N = {cfg.n_particles} (95 % Wilson CI)", fontsize=10)
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 9. Stormer validation
# ---------------------------------------------------------------------------
def plot_stormer_validation(val, path: str) -> None:
    GV = 0.299792458
    fig = plt.figure(figsize=(13.5, 5.6))
    ax = fig.add_subplot(1, 2, 1)
    lat_fine = np.linspace(0, 85, 200)
    from simulation.magnetic_field import DipoleField
    d = DipoleField.along_z(8.0e22)
    ax.plot(lat_fine, [d.stormer_cutoff_rigidity(6.371e6, np.radians(l)) * GV for l in lat_fine], color=INK_SOFT,
            label="Störmer cone, vertical arrival (lower bound on the cutoff)")
    ax.errorbar(val.latitudes_deg, val.simulated_cutoff_tm * GV, yerr=val.simulated_cutoff_tm * GV * val.bracket_rel_width / 2,
                fmt="o", color=SERIES[0], mec=SURFACE, capsize=3, label="time-reversal solver (bisection bracket)")
    ax.set_xlabel("magnetic latitude [deg]")
    ax.set_ylabel("vertical cutoff rigidity [GV]")
    ax.set_title("Dipole M = 8e22 A m², r = 6371 km: cutoff vs. latitude", fontsize=10)
    ax.legend(fontsize=8.5)

    dm = val.direction_map
    ax2 = fig.add_subplot(1, 2, 2, projection="polar")
    th = np.radians(np.concatenate([dm.azimuth_deg - 180 / len(dm.azimuth_deg), [dm.azimuth_deg[-1] + 180 / len(dm.azimuth_deg)]]))
    rr = np.concatenate([dm.zenith_deg - 45 / len(dm.zenith_deg), [dm.zenith_deg[-1] + 45 / len(dm.zenith_deg)]])
    TH, RR = np.meshgrid(th, rr)
    cmap = matplotlib.colors.ListedColormap([STATUS_HIT, SERIES[2]])
    ax2.pcolormesh(TH, RR, dm.allowed.astype(int), cmap=cmap, vmin=0, vmax=1, shading="flat")
    # analytic boundary: contour of (predicted allowed) at 0.5
    A2, Z2 = np.meshgrid(np.radians(dm.azimuth_deg), dm.zenith_deg)
    ax2.contour(A2, Z2, val.map_predicted.astype(float), levels=[0.5], colors=INK, linewidths=1.5)
    ax2.set_theta_zero_location("E")
    ax2.set_rlim(0, 90)
    ax2.set_rlabel_position(225)
    ax2.set_xticks(np.radians([0, 90, 180, 270]), ["E", "N (axis)", "W", "S"])
    ax2.set_title(f"Arrival directions (from) at the equator, R = {val.map_rigidity_tm * GV:.1f} GV\n"
                  f"radius = zenith angle; green allowed, red forbidden, black = Störmer cone\n"
                  f"{val.map_violations} violations, {val.map_penumbra} penumbra cells of {val.direction_map.allowed.size}", fontsize=9.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 10. Transmission curves at equal stored energy
# ---------------------------------------------------------------------------
GEOMETRY_LABEL = {"loop": "single loop", "helmholtz": "Helmholtz pair", "toroid": "toroidal ring (8 coils)",
                  "capped_toroid": "toroidal ring + end caps"}


def plot_transmission_curves(study, path: str) -> None:
    from simulation import gcr

    cfg = study.config
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14, 5.6), gridspec_kw={"width_ratios": [1.4, 1]})
    for i, g in enumerate(cfg.geometries):
        p = study.reference(g)
        R, T = p.curve
        lo = np.array([t.transmission_ci95[0] for t in p.transmission])
        hi = np.array([t.transmission_ci95[1] for t in p.transmission])
        ax.fill_between(R, lo, hi, color=SERIES[i], alpha=0.15, lw=0)
        ax.plot(R, T, marker="o", ms=4, mec=SURFACE, color=SERIES[i], ls=LINESTYLES[i],
                label=f"{GEOMETRY_LABEL[g]}: GCR-weighted {p.gcr['weighted_transmission']:.3f}, peak {p.peak_conductor_field_t:.1f} T")
    ax.set_xscale("log")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("proton rigidity p/q [T m]")
    ax.set_ylabel("transmission (allowed fraction of omnidirectional flux)")
    ax.set_title(f"Experiment 7: protected sphere r = {cfg.protected_radius:g} m, stored energy {cfg.reference_energy_mj:g} MJ, "
                 f"{cfg.n_samples} samples per point (95 % CI bands)", fontsize=10)
    for R, T_mev in ((0.4582, 10), (1.483, 100), (5.657, 1000)):
        ax.axvline(R, color=GRID, lw=0.8)
        ax.annotate(f"{T_mev} MeV", (R, 1.01), fontsize=7.5, color=INK_SOFT, ha="center")
    ax.set_ylim(0, 1.08)
    ax.legend(fontsize=8, loc="lower right")

    T_gev = np.logspace(-2, 2, 400)
    J = gcr.modulated_proton_flux(T_gev, cfg.phi_gv)
    ax2.plot(T_gev, J * T_gev, color=INK_SOFT, label=f"GCR protons, force-field φ = {cfg.phi_gv:g} GV")
    p0 = study.reference(cfg.geometries[0])
    R0, T0 = p0.curve
    Rtm = gcr.rigidity_gv(T_gev) / gcr.GV_PER_TM
    Tint = np.interp(np.log(Rtm), np.log(R0), T0, left=T0[0], right=T0[-1])
    ax2.fill_between(T_gev, 0, J * T_gev * Tint, color=SERIES[0], alpha=0.25, label=f"transmitted, {GEOMETRY_LABEL[cfg.geometries[0]]}")
    ax2.set_xscale("log")
    ax2.set_xlabel("proton kinetic energy [GeV]")
    ax2.set_ylabel("flux per log energy  T·J(T)  [m⁻² s⁻¹ sr⁻¹]")
    ax2.set_title("Why rigidity matters: most GCR protons sit at 0.3–3 GeV", fontsize=10)
    ax2.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 11. Pareto: flux reduction vs. stored energy
# ---------------------------------------------------------------------------
def plot_pareto(study, path: str) -> None:
    cfg = study.config
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.8), sharey=True)
    for ax, metric, title in ((axes[0], "flux", "GCR proton flux (force-field, φ = %g GV)" % cfg.phi_gv),
                              (axes[1], "dose", "dose-equivalent proxy: H, He, C, O, Fe × LET × Q(L)")):
        for i, g in enumerate(cfg.geometries):
            pts = study.by_geometry(g)
            E = np.array([p.energy_j for p in pts]) / 1e6
            val = lambda p: p.gcr["weighted_transmission"] if metric == "flux" else p.dose["weighted_transmission"]
            red = np.array([1 - val(p) for p in pts])
            ax.plot(E, red, marker="o", ms=5, mec=SURFACE, color=SERIES[i], ls=LINESTYLES[i], label=GEOMETRY_LABEL[g])
            for p, e, r in zip(pts, E, red):
                if p.peak_conductor_field_t > 5:
                    ax.plot(e, r, "o", ms=11, mfc="none", mec=STATUS_HIT, mew=1.2)
                if metric == "flux":
                    ax.annotate(f"{p.peak_conductor_field_t:.0f} T", (e, r), textcoords="offset points", xytext=(6, -10), fontsize=7, color=INK_SOFT)
                if p.transparent is not None:
                    key = "flux_weighted_transmission" if metric == "flux" else "dose_weighted_transmission"
                    ax.plot([e, e], [r, 1 - p.transparent[key]], color=SERIES[i], lw=3, alpha=0.35, solid_capstyle="butt")
        ax.plot([], [], color=INK_SOFT, lw=3, alpha=0.35, label="coil absorbing → transparent (bracket, at %g MJ)" % cfg.reference_energy_mj)
        ax.plot([], [], "o", ms=11, mfc="none", mec=STATUS_HIT, mew=1.2, label="peak conductor field > 5 T (beyond what multi-metre coils can hold)")
        ax.set_xscale("log")
        ax.set_xlabel("stored magnetic energy [MJ]   (built magnets: 60-250 kg per MJ; virial floor %.0f kg/MJ steel)"
                      % (1e6 / cfg.specific_strength_steel))
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=8, loc="upper left")
    axes[0].set_ylabel("reduction  1 − weighted transmission")
    axes[0].set_ylim(bottom=0)
    fig.suptitle(f"Experiment 8: protected sphere r = {cfg.protected_radius:g} m, four topologies at equal stored energy", fontsize=11)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 12. Coil radius scan: near-field leakage vs. the ideal dipole
# ---------------------------------------------------------------------------
def plot_radius_scan(scan, path: str) -> None:
    cfg = scan.config
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14, 5.6), gridspec_kw={"width_ratios": [1.3, 1]})
    eq_e = scan.series("equal_energy")
    for i, p in enumerate(eq_e):
        R, T = p.curve
        ax.plot(R, T, marker="o", ms=4, mec=SURFACE, color=SERIES[i % len(SERIES)], ls=LINESTYLES[i % len(LINESTYLES)],
                label=f"loop R = {p.coil_radius:g} m  (I = {p.current / 1e6:.1f} MA, peak {p.peak_conductor_field_t:.0f} T)")
    dip = scan.series("ideal_dipole")[0]
    R, T = dip.curve
    ax.plot(R, T, color=INK, lw=2.0, ls="--", label=f"ideal point dipole, same moment as the {cfg.reference_coil_radius:g} m loop")
    ax.set_xscale("log")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("proton rigidity p/q [T m]")
    ax.set_ylabel("transmission (allowed fraction of omnidirectional flux)")
    ax.set_title(f"Experiment 9: single loop around a {cfg.protected_radius:g} m sphere at {cfg.energy_mj:g} MJ: "
                 f"coil radius vs. transmission", fontsize=10)
    ax.legend(fontsize=8, loc="lower right")

    R_low = cfg.rigidities_tm[0]
    for mode, col, ls, lab in (("equal_energy", SERIES[0], "-", f"equal stored energy ({cfg.energy_mj:g} MJ)"),
                               ("equal_moment", SERIES[1], "--", "equal dipole moment (same far field)")):
        s = scan.series(mode)
        ax2.plot([p.coil_radius for p in s], [p.gcr["weighted_transmission"] for p in s], marker="o", ms=5, mec=SURFACE,
                 color=col, ls=ls, label=f"GCR-weighted, {lab}")
        ax2.plot([p.coil_radius for p in s], [p.transmission[0].transmission for p in s], marker="s", ms=5, mec=SURFACE,
                 color=col, ls=ls, alpha=0.6, label=f"at {R_low:.1f} T m, {lab}")
    ax2.axhline(dip.gcr["weighted_transmission"], color=INK, ls=":", lw=1.2,
                label=f"ideal dipole, GCR-weighted: {dip.gcr['weighted_transmission']:.3f}")
    ax2.axhline(dip.transmission[0].transmission, color=INK, ls="-.", lw=1.2,
                label=f"ideal dipole at {R_low:.1f} T m: {dip.transmission[0].transmission:.3f}")
    ax2.axvline(cfg.protected_radius, color=STATUS_HIT, lw=1, ls="--")
    ax2.annotate("protected sphere", (cfg.protected_radius, 0.02), rotation=90, fontsize=8, color=STATUS_HIT, va="bottom", ha="right")
    ax2.set_xlabel("coil radius [m]")
    ax2.set_ylabel("transmission (protons; GCR weighting at φ = %g GV)" % cfg.phi_gv)
    ax2.set_ylim(0, 1.05)
    ax2.set_title("Near-field leakage: loops transmit far more low-rigidity flux than the ideal dipole", fontsize=10)
    ax2.legend(fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 13. Topology optimisation
# ---------------------------------------------------------------------------
def plot_optimization(result: dict, path: str) -> None:
    hist = [h for h in result["history"] if h["curve"]]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4))
    obj = [h["objective"] for h in hist]
    feas = [(h["feasible"] == "True") if isinstance(h["feasible"], str) else bool(h["feasible"]) for h in hist]
    running = np.minimum.accumulate(obj)
    ax.plot(range(len(obj)), obj, "o", ms=4, color=SERIES[0], mec=SURFACE, label="evaluation (feasible)")
    bad = [i for i, fz in enumerate(feas) if not fz]
    ax.plot(bad, [obj[i] for i in bad], "o", ms=7, mfc="none", mec=STATUS_HIT, label="constraint violated (penalised)")
    ax.step(range(len(obj)), running, where="post", color=INK, lw=1.4, label="best so far")
    ax.axvline(result["config"]["n_screen"] + 0.5, color=GRID, lw=1)
    feas_obj = [o for o, fz in zip(obj, feas) if fz] or obj
    top = min(max(obj), max(feas_obj) + 0.25 * (max(feas_obj) - min(obj) + 1e-3))
    n_off = sum(o > top for o in obj)
    ax.set_ylim(min(obj) - 0.02 * (top - min(obj) + 1e-3), top)
    ax.annotate("screening | Nelder-Mead" + (f"   ({n_off} penalised point{'s' if n_off != 1 else ''} above the frame)" if n_off else ""),
                (result["config"]["n_screen"] + 1, top), fontsize=8, color=INK_SOFT, va="top")
    spe = result["config"].get("objective") == "spe_bfo"
    ax.set_xlabel("evaluation")
    ax.set_ylabel("objective: Oct 1989 BFO-dose transmission (deflection only) + penalty" if spe else "objective: dose-proxy transmission + penalty")
    ax.set_title(f"Capped toroid, {result['config']['n_coils']} coils, E = {result['config']['energy_mj']:g} MJ, "
                 f"B_peak ≤ {result['config']['b_max_t']:g} T", fontsize=10)
    ax.legend(fontsize=8.5)

    br = result.get("transparent_bracket", {})
    for key, col, ls, lab in (("reference", INK_SOFT, "--", "reference design (exp. 7-8)"), ("best", SERIES[0], "-", "optimised")):
        d = result[key]
        R = [c[0] for c in d["curve"]]
        T = [c[1] for c in d["curve"]]
        x = d["x"]
        extra = f", transparent-coil bound {br[key]['dose_weighted_transmission']:.3f}" if key in br else ""
        if spe:
            metric = f"SPE BFO-T {d['spe_dose_weighted_transmission']:.3f}, |B| habitat {d['habitat_field_max_t']:.2f} T"
        else:
            metric = f"dose-T {d['dose_weighted_transmission']:.3f}, flux-T {d['flux_weighted_transmission']:.3f}"
        ax2.plot(R, T, marker="o", ms=4, mec=SURFACE, color=col, ls=ls,
                 label=f"{lab}: ring {x[0]:.2f} m, coil {x[1]:.2f} m, caps ±{x[2]:.2f} m, ratio {x[3]:.2f}\n"
                       f"   {metric}, peak {d['peak_field_t']:.1f} T{extra}")
        if key in br:
            Rt = [c[0] for c in br[key]["transmission"]]
            Tt = [c[1] for c in br[key]["transmission"]]
            ax2.fill_between(Rt, T, Tt, color=col, alpha=0.12, lw=0)
    ax2.set_xscale("log")
    ax2.set_ylim(0, 1.05)
    ax2.set_xlabel("rigidity [T m]")
    ax2.set_ylabel("transmission")
    ax2.set_title("Transmission curves: reference vs. optimised" + (" (transparent conductor)" if spe else ""), fontsize=10)
    ax2.legend(fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 14-15. SPE shelter: magnets vs. polyethylene at habitat scale
# ---------------------------------------------------------------------------
def plot_spe_shelter(result, path: str) -> None:
    from simulation.experiments import spe_reduction

    cfg = result.config
    ev, d = cfg.reference_event, cfg.reference_depth_g_cm2
    from simulation.gcr import SPE_BAND_EVENTS
    radii = list(cfg.habitat_radii_m)[:4]
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.5), sharex=True, sharey=True)
    actives = [g for g in ("helmholtz", "toroid", "capped_toroid") if g in cfg.geometries][:3]
    for ax, s in zip(axes.ravel(), radii):
        for i, mat in enumerate(cfg.materials):
            ser = result.passive_series(mat, s)
            m = np.array([p.mass_kg for p in ser]) / 1e3
            r = np.array([spe_reduction(p, ev, d) for p in ser])
            ax.plot(m, r, marker="s", ms=4, mec=SURFACE, color=SERIES[i], ls=LINESTYLES[i], label=f"{mat} shell")
            for p, x, y in zip(ser, m, r):
                if i == 0 and p.thickness_g_cm2 in (2.0, 10.0, 30.0):
                    ax.annotate(f"{p.thickness_g_cm2:g} g/cm²", (x, y), textcoords="offset points", xytext=(5, -11), fontsize=7, color=INK_SOFT)
        for j, g in enumerate(actives):
            ser = result.active_series(g, s, "transparent")
            m = np.array([p.magnet_mass_kg[cfg.magnet_mass_class] for p in ser]) / 1e3
            r = np.array([spe_reduction(p, ev, d) for p in ser])
            col = SERIES[len(cfg.materials) + j]
            ax.plot(m, r, marker="o", ms=4, mec=SURFACE, color=col, ls=LINESTYLES[len(cfg.materials) + j],
                    label=f"{GEOMETRY_LABEL.get(g, g)}, deflection only")
            for p, x, y in zip(ser, m, r):
                if p.habitat_field_max_t > 2.0:
                    ax.plot(x, y, "o", ms=10, mfc="none", mec=STATUS_HIT, mew=1.1)
                if abs(np.log10(p.energy_j / 1e6) - round(np.log10(p.energy_j / 1e6))) < 1e-6 and j == 0:
                    ax.annotate(f"{p.energy_j / 1e6:g} MJ", (x, y), textcoords="offset points", xytext=(4, 5), fontsize=7, color=INK_SOFT)
        ax.set_xscale("log")
        ax.set_title(f"habitat radius {s:g} m", fontsize=10)
        ax.set_ylim(-0.02, 1.02)
    axes[1, 1].plot([], [], "o", ms=10, mfc="none", mec=STATUS_HIT, mew=1.1, label="|B| in habitat > 2 T (ICNIRP ceiling)")
    axes[1, 1].legend(fontsize=8, loc="upper right", bbox_to_anchor=(1.0, 0.74))
    for ax in axes[1]:
        ax.set_xlabel(f"shelter mass [t]   (magnets at {dict(conventional_lts=4, tfmc_class_hts=11, best_design_hts=17.5)[cfg.magnet_mass_class]:g} MJ/t, "
                      "the best built-magnet figure; virial floor is 2-3x lighter)")
    for ax in axes[:, 0]:
        ax.set_ylabel(f"reduction of the SPE dose proxy at {d:g} g/cm² tissue depth")
    fig.suptitle(f"Experiment 10: SPE shelter, {SPE_BAND_EVENTS[ev]['label']} - closed material shell vs. coils scaled to the habitat", fontsize=11)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_spe_spectra(result, path: str) -> None:
    from simulation import gcr, passive
    from simulation.experiments import spe_reduction

    cfg = result.config
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 5.8))
    E = np.logspace(1, 3, 400)
    ax1.plot(E, 7.9e9 * np.exp((30 - E) / 26.5), color=INK_SOFT, ls=":", label="Aug 1972, King (1974) exponential fit")
    for i, ev in enumerate(gcr.SPE_BAND_EVENTS):
        ax1.plot(E, gcr.spe_event_integral_fluence(E, ev), color=SERIES[i], ls=LINESTYLES[i], label=gcr.SPE_BAND_EVENTS[ev]["label"])
    e_bfo = float(passive.energy_from_range(5.0, "water"))
    for x, txt in ((e_bfo, "stopped by 5 g/cm² tissue"), (passive.energy_from_range(10.0), "10 g/cm² CH₂"), (passive.energy_from_range(20.0), "20 g/cm² CH₂")):
        ax1.axvline(x, color=GRID, lw=1.2)
        ax1.annotate(txt, (x, 2e10), rotation=90, fontsize=7, color=INK_SOFT, textcoords="offset points", xytext=(3, 0), va="top")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_ylim(1e6, 1e11)
    ax1.set_xlabel("proton kinetic energy [MeV]   (rigidity: 47 MeV = 1 T m, 103 MeV = 1.5 T m, 183 MeV = 2 T m)")
    ax1.set_ylabel("event-integrated fluence N(>E) [cm$^{-2}$]")
    ax1.set_title("Band-function fits (Raukunen et al. 2018, Tylka-Dietrich analysis)", fontsize=10)
    ax1.legend(fontsize=8)
    g = "helmholtz" if "helmholtz" in cfg.geometries else cfg.geometries[0]
    s = cfg.habitat_radii_m[0]
    for i, ev in enumerate(cfg.events):
        ser = result.active_series(g, s, "transparent")
        Em = np.array([p.energy_j for p in ser]) / 1e6
        for d, ls, tag in ((cfg.tissue_depths_g_cm2[-1], "-", "BFO depth"), (cfg.tissue_depths_g_cm2[0], "--", "skin")):
            ax2.plot(Em, [spe_reduction(p, ev, d) for p in ser], color=SERIES[i], ls=ls, marker="o" if ls == "-" else None, ms=4,
                     mec=SURFACE, label=f"{gcr.SPE_BAND_EVENTS[ev]['label']}, {tag} ({d:g} g/cm²)")
    ax2.set_xscale("log")
    ax2.set_ylim(-0.02, 1.02)
    ax2.set_xlabel("stored magnetic energy [MJ]")
    ax2.set_ylabel("reduction of the SPE dose proxy, deflection only")
    ax2.set_title(f"{GEOMETRY_LABEL.get(g, g)} around a {s:g} m habitat: the skin proxy flatters the magnet", fontsize=10)
    ax2.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_material_response(result, path: str) -> None:
    """Figure 17: absolute dose equivalent vs. shield depth for the reference events, polyethylene and
    aluminium, skin and BFO depth: primary-only (experiment-10 physics), with nuclear removal, and
    the band spanned by the secondary-neutron bracket; published transport-code values as markers."""
    cfg = result.config
    mats = list(cfg.materials)
    fig, axes = plt.subplots(len(cfg.events), len(mats), figsize=(7.2 * len(mats), 5.4 * len(cfg.events)), squeeze=False)
    En_lo, En_hi = min(cfg.neutron_energies_mev), max(cfg.neutron_energies_mev)
    for i, ev in enumerate(cfg.events):
        for j, mat in enumerate(mats):
            ax = axes[i, j]
            for d, color, tag in ((cfg.tissue_depths_g_cm2[0], SERIES[1], "skin"), (cfg.tissue_depths_g_cm2[-1], SERIES[0], "BFO depth")):
                ser = [p for p in result.series(ev, mat, d) if p.thickness_g_cm2 > 0]
                t = np.array([p.thickness_g_cm2 for p in ser])
                ax.plot(t, [p.primary_sv for p in ser], color=color, ls=":", lw=1.4, label=f"{tag}: primaries, Bethe only")
                ax.plot(t, [p.primary_nuclear_sv for p in ser], color=color, ls="-", lw=1.8, label=f"{tag}: + inelastic removal")
                ax.fill_between(t, [p.total_sv(En_lo) for p in ser], [p.total_sv(En_hi) for p in ser], color=color, alpha=0.18, lw=0,
                                label=f"{tag}: + secondary neutrons ({En_lo:g}-{En_hi:g} MeV coefficient)")
            bench = [b for b in result.benchmarks if b["kind"] == "slab_level" and b["event"] == ev and b["material"] == mat]
            for k, b in enumerate(bench):
                ax.plot(b["thickness_g_cm2"], b["protons_h_sv"], marker="D", ms=7, color=SURFACE, mec=SERIES[0], mew=1.8, ls="none",
                        label="BRYNTRN slab, 5 cm tissue, protons incl. secondaries (Townsend 1988)" if k == 0 else None)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel(f"{mat} areal density [g/cm²]")
            ax.set_ylabel("dose equivalent [Sv]")
            ax.set_title(f"{result.event_label(ev)}, {mat}", fontsize=10)
            ax.grid(True, which="both", color=GRID, lw=0.6)
            if i == 0 and j == 0:
                ax.legend(fontsize=7.5, loc="lower left")
    fig.suptitle("Experiment 11: what the straight-ahead Bethe model misses (lines/bands: this code; diamonds: published full transport, slab geometry)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path)
    plt.close(fig)


def plot_coil_pack_credit(result, path: str) -> None:
    """Figure 18: per geometry, the fraction of the habitat's phase space intercepted by the coil pack,
    the neutrons returned per intercepted proton, and the interception credit left after secondaries."""
    cfg = result.config
    coil = result.coil_pack
    if not coil:
        return
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
    En_lo, En_hi = min(cfg.neutron_energies_mev), max(cfg.neutron_energies_mev)
    for i, g in enumerate(coil):
        rho = np.array([e["rho_tm"] for e in g["per_rho"]])
        color = SERIES[i % len(SERIES)]
        label = GEOMETRY_LABEL.get(g["geometry"], g["geometry"])
        axes[0].plot(rho, [e["intercepted_fraction"] for e in g["per_rho"]], color=color, ls=LINESTYLES[i % len(LINESTYLES)], marker="o", ms=4, mec=SURFACE, label=label)
        axes[1].plot(rho, [e["neutrons_returned_per_proton"] for e in g["per_rho"]], color=color, ls=LINESTYLES[i % len(LINESTYLES)], marker="o", ms=4, mec=SURFACE, label=label)
        axes[2].fill_between(rho, [e[f"credit_{En_lo:g}MeV"] for e in g["per_rho"]], [e[f"credit_{En_hi:g}MeV"] for e in g["per_rho"]],
                             color=color, alpha=0.25, lw=0)
        axes[2].plot(rho, [e[f"credit_{En_lo:g}MeV"] for e in g["per_rho"]], color=color, ls=LINESTYLES[i % len(LINESTYLES)], lw=1.4, label=label)
    axes[2].axhline(1.0, color=INK_SOFT, lw=1, ls=":")
    axes[2].axhline(0.0, color=STATUS_HIT, lw=1, ls="--")
    axes[2].annotate("1 = interception is free shielding", (rho[0], 1.0), fontsize=7.5, color=INK_SOFT, textcoords="offset points", xytext=(4, 4))
    axes[2].annotate("0 = neutrons give back the dose removed", (rho[0], 0.0), fontsize=7.5, color=STATUS_HIT, textcoords="offset points", xytext=(4, 4))
    for ax, yl, title in ((axes[0], "intercepted fraction of the habitat flux", "how much the coil pack stops"),
                          (axes[1], f"neutrons re-entering the habitat per intercepted proton ({coil[0]['material']}, isotropic)", "thick-target yield x view fraction"),
                          (axes[2], "interception credit after secondaries", f"band: H*(10) coefficient at {En_lo:g}-{En_hi:g} MeV")):
        ax.set_xscale("log")
        ax.set_xlabel("proton rigidity at the reference current [T m]")
        ax.set_ylabel(yl, fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.grid(True, which="both", color=GRID, lw=0.6)
    axes[0].legend(fontsize=8)
    fig.suptitle("Experiment 11: is interception by the coil pack free shielding?", fontsize=11)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


FAMILY_LABEL = {"capped_toroid": "ring + caps (8+2 coils, simulated)", "toroid": "ring of 8 coils (simulated)",
                "helmholtz": "Helmholtz pair (simulated)", "loop": "single loop (simulated)"}


def _toroid_label(name: str, base: dict) -> str:
    b = base[name]
    return f"spherical toroid, shell {b['thickness_ratio']:g} r, openings {b['opening_deg']:g} deg (field only)"


def plot_crossover(result, path: str, designs=("capped_toroid", "sph_toroid_L1_open20"), mass_classes=("best_design_hts", "virial_cfrp_x3")) -> None:
    """Figure 19: mass against habitat radius for a fixed GCR dose reduction - shells grow as r^2, coil systems as r
    (exact scaling law) - with the peak-field floor of each coil design, and the crossover radius against the target."""
    cfg = result.config
    targets = [t for t in cfg.reduction_targets if abs(t - 0.25) < 1e-9 or abs(t - 0.4) < 1e-9] or list(cfg.reduction_targets[:2])
    fig, axes = plt.subplots(1, len(targets) + 1, figsize=(6.0 * (len(targets) + 1), 5.4))
    s = np.logspace(0, np.log10(max(cfg.habitat_radii_m)), 60)
    for ax, target in zip(axes, targets):
        for j, mat in enumerate(cfg.materials):
            rows = [r for r in result.crossover if r["quantity"] == cfg.passive_quantity and r["target"] == target]
            t_need = rows[0]["passive_thickness_g_cm2"][mat] if rows else float("nan")
            if np.isfinite(t_need):
                from simulation import passive
                m = [passive.shell_mass_kg(x, t_need, mat) for x in s]
                ax.plot(s, np.array(m) / 1e3, color=INK_SOFT, ls=LINESTYLES[j], lw=1.8, label=f"{mat} shell, {t_need:.0f} g/cm2")
            else:
                ax.annotate(f"{mat}: {target * 100:.0f} % not reachable (dose floor)", (0.03, 0.08 + 0.05 * j), xycoords="axes fraction", fontsize=8, color=INK_SOFT)
        for i, name in enumerate(designs):
            row = result.crossover_row(target, name)
            if row is None or not row["reachable"]:
                ax.annotate(f"{name}: not reachable on the current grid", (0.03, 0.2 + 0.05 * i), xycoords="axes fraction", fontsize=8, color=SERIES[i])
                continue
            masses = row["active_mass_per_metre_kg"]
            lo = min(masses[c] for c in mass_classes) * s / 1e3
            hi = max(masses[c] for c in mass_classes) * s / 1e3
            label = FAMILY_LABEL.get(name) or _toroid_label(name, result.base)
            ax.fill_between(s, lo, hi, color=SERIES[i], alpha=0.18, lw=0)
            ax.plot(s, hi, color=SERIES[i], lw=1.6, label=f"{label}: {ind_label(mass_classes[0])}  [{row['estimate'].replace('anchored_', '')}]")
            ax.plot(s, lo, color=SERIES[i], lw=1.0, ls="--", label=f"    ... {ind_label(mass_classes[1])}")
            smin = row["s_min_field_m"]
            ax.axvline(smin, color=SERIES[i], lw=0.9, ls=":")
            ax.annotate(f"peak field > {cfg.peak_field_limit_t:g} T\nbelow {smin:.0f} m", (smin, lo[0] * (0.5 if i == 0 else 0.15)), fontsize=7.5, color=SERIES[i],
                        textcoords="offset points", xytext=(3, 0))
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("habitat radius [m]")
        ax.set_ylabel("mass [t]")
        ax.set_title(f"{target * 100:.0f} % GCR reduction, {cfg.passive_quantity.replace('_', ' ')} (solar minimum)", fontsize=10)
        ax.grid(True, which="both", color=GRID, lw=0.6)
        ax.legend(fontsize=7.2, loc="upper left")
        ax.set_ylim(bottom=max(ax.get_ylim()[0], 0.05))
    # crossover radius vs target for the designs
    ax = axes[-1]
    for i, name in enumerate(designs):
        for j, cls in enumerate(mass_classes):
            xs, ys = [], []
            for row in sorted((r for r in result.crossover if r["quantity"] == cfg.passive_quantity and r["estimate"] == result.headline(name) and r["geometry"] == name), key=lambda r: r["target"]):
                if row["reachable"]:
                    v = row["crossover_radius_m"][cls]["polyethylene"]
                    xs.append(row["target"] * 100)
                    ys.append(v if np.isfinite(v) else np.nan)
            label = (FAMILY_LABEL.get(name) or _toroid_label(name, result.base)) if j == 0 else None
            ax.plot(xs, ys, color=SERIES[i], ls=LINESTYLES[j], marker="o", ms=5, mec=SURFACE, label=label)
    for f in (x for x in result.floors if x["quantity"] == cfg.passive_quantity):
        ax.axvline(f["max_reduction"] * 100, color=INK_SOFT, lw=0.9, ls="--")
        ax.annotate(f"{f['material']} floor\n{f['max_reduction'] * 100:.0f} %", (f["max_reduction"] * 100, 1.0), xycoords=("data", "axes fraction"),
                    fontsize=7.5, color=INK_SOFT, textcoords="offset points", xytext=(3, -22))
    ax.set_yscale("log")
    ax.set_xlabel("target GCR dose reduction [%]")
    ax.set_ylabel("crossover habitat radius vs polyethylene [m]")
    ax.set_title("where the coil system becomes lighter than the shell\n(solid: best built-magnet MJ/t; dashed: 3 x virial bound)", fontsize=9.5)
    ax.grid(True, which="both", color=GRID, lw=0.6)
    ax.legend(fontsize=7.2, loc="lower left")
    fig.suptitle("Experiment 12: the crossover - coil systems scale as r, shells as r^2; dose floors cap what shells can do", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path)
    plt.close(fig)


def ind_label(cls: str) -> str:
    from simulation import inductance as ind
    if cls in ind.MAGNET_SPECIFIC_ENERGY_MJ_PER_T:
        return f"{ind.MAGNET_SPECIFIC_ENERGY_MJ_PER_T[cls]:g} MJ/t"
    return cls.replace("virial_cfrp_x", "virial bound x").replace("virial_cfrp", "virial bound (CFRP)")


def plot_energy_efficiency(result, path: str) -> None:
    """Figure 20: stored energy per metre of habitat radius against the equivalent sharp-cutoff rigidity and against
    the GCR dose reduction, for the simulated coil topologies and the spherical toroids; MAARSS as a literature point."""
    cfg = result.config
    names = list(result.base)
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.4))
    for i, name in enumerate(names):
        ser = result.active_series(name)
        est = result.headline(name)
        R = np.array([r["equivalent_cutoff_tm"] for r in ser])
        E = np.array([r["energy_per_metre_j"] for r in ser]) / 1e9
        ok = R > 0.8
        fam = result.base[name]["family"]
        color = SERIES[i % len(SERIES)]
        ls = "-" if fam == "toroid" else "--"
        label = FAMILY_LABEL.get(name) or _toroid_label(name, result.base)
        axes[0].plot(R[ok], E[ok], color=color, ls=ls, lw=1.5, label=label)
        axes[1].plot([r[est] * 100 for r in ser], E, color=color, ls=ls, lw=1.5, label=label)
        axes[1].plot([r["proxy_transparent"] * 100 for r in ser], E, color=color, ls=ls, lw=0.7, alpha=0.5)
        if fam == "toroid":
            bl = np.array([r["bending_power_tm"] for r in ser])
            ratio = np.array([r["cutoff_to_bending_power"] for r in ser])
            axes[2].plot(bl[bl >= 0.5], ratio[bl >= 0.5], color=color, lw=1.5, label=label)
    # MAARSS literature point: 6 x 410 MJ at 8 T m around a 3 m habitat (6 m x 10 m), proton cutoff 0.915 GeV -> 5.3 T m
    from simulation import gcr
    R_m = gcr.rigidity_gv(0.915) / gcr.GV_PER_TM
    axes[0].plot([R_m], [6 * 410e6 / 3.0 / 1e9], marker="*", ms=12, color=INK, ls="none", label="MAARSS 6+1 array, 8 T m, 2.46 GJ / 3 m habitat")
    axes[1].plot([(1 - 488 / 737.4) * 100], [6 * 410e6 / 3.0 / 1e9], marker="*", ms=12, color=INK, ls="none")
    axes[2].axhline(R_m / 8.0, color=INK, lw=1, ls=":")
    axes[2].annotate("MAARSS: 0.915 GeV cutoff / 8 T m = 0.66", (0.6, R_m / 8.0), fontsize=7.5, textcoords="offset points", xytext=(3, 3))
    axes[2].set_ylim(0, 1.6)
    axes[0].set_xlabel("equivalent sharp-cutoff rigidity of the design [T m]")
    axes[0].set_ylabel("stored energy per metre of habitat radius [GJ / m]")
    axes[0].set_title("energy cost of a cutoff (exact scaling: E = k^2 s E_1)", fontsize=10)
    axes[1].set_xlabel("GCR dose reduction [%]  (bold: transport anchor of the family - SR2S Geant4 for toroids, HZETRN cutoff table for rings; thin: field-only proxy)", fontsize=8.5)
    axes[1].set_ylabel("stored energy per metre of habitat radius [GJ / m]")
    axes[1].set_title("energy cost of a dose reduction", fontsize=10)
    axes[2].set_xlabel("equatorial bending power of the spherical toroid [T m]")
    axes[2].set_ylabel("equivalent cutoff rigidity / bending power")
    axes[2].set_title("how much of the bending power the isotropic flux feels", fontsize=10)
    axes[0].set_xscale("log")
    for ax in axes[:2]:
        ax.set_yscale("log")
    axes[1].set_ylim(bottom=1e-3)
    axes[2].set_xscale("log")
    for ax in axes:
        ax.grid(True, which="both", color=GRID, lw=0.6)
    axes[0].legend(fontsize=6.8, loc="upper left")
    axes[2].legend(fontsize=6.8)
    for f in (x for x in result.floors if x["quantity"] == cfg.passive_quantity):
        axes[1].axvline(f["max_reduction"] * 100, color=INK_SOFT, lw=0.9, ls="--")
        axes[1].annotate(f"{f['material']}\nfloor", (f["max_reduction"] * 100, axes[1].get_ylim()[0] * 3), fontsize=7.5, color=INK_SOFT, textcoords="offset points", xytext=(3, 0))
    fig.suptitle("Experiment 12: what a cutoff costs - simulated coil rings vs. an enclosing toroidal field", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path)
    plt.close(fig)


def plot_energy_floor(bounds, crossover, path: str, target: float = 0.25) -> None:
    """Figure 21: the energy floor of a static magnetic shield (experiment 13) - energy per metre against the equivalent
    cutoff for the floor, the Stormer-simulated spherical profiles, the rings and MAARSS; the softness of the cutoff for
    isotropic incidence (shell profiles vs the ideal slab); and the mass-vs-radius picture at one dose target with the
    floor, the attainable spherical field, the engineered toroid and the shells, with three habitat scenarios."""
    from simulation import bounds as bd, passive
    cfg = bounds.config
    ccfg = crossover.config
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.6))
    # --- A: energy per metre vs equivalent cutoff
    ax = axes[0]
    R = np.logspace(-0.1, 1.5, 100)
    ax.plot(R, bd.radial_energy_floor_j(R, 1.0, cfg.envelope_thickness_ratio) / 1e9, color=INK, lw=2.2,
            label=f"floor: any static field, bending power on every ray, shell {cfg.envelope_thickness_ratio:g} r (Cauchy-Schwarz)")
    ax.plot(R, bd.asymptotic_energy_floor_j(R, 1.0) / 1e9, color=INK, lw=1.0, ls=":", label="floor, unbounded shell (L -> infinity)")
    style = {"ampere": ("-", 0), "graded": ("--", 1), "uniform": ("-", 2)}
    for name, p in bounds.profiles.items():
        rows = p["rows"]
        Rq = np.array([r["equivalent_cutoff_tm"] for r in rows]); E = np.array([r["energy_per_metre_j"] for r in rows]) / 1e9
        ok = Rq > 0.8
        ls, ci = style[p["profile"]]
        lw = 1.9 if p["profile"] == "uniform" and p["opening_deg"] == min(q["opening_deg"] for q in bounds.profiles.values() if q["profile"] == "uniform") else 1.3
        ax.plot(Rq[ok], E[ok], color=SERIES[ci], ls=ls, lw=lw, alpha=1.0 if lw > 1.5 else 0.8,
                label=f"spherical {p['profile']} profile, openings {p['opening_deg']:g} deg (Stormer, field only)")
    for j, name in enumerate(("capped_toroid", "toroid")):
        if name in crossover.base:
            ser = crossover.active_series(name)
            Rq = np.array([r["equivalent_cutoff_tm"] for r in ser]); E = np.array([r["energy_per_metre_j"] for r in ser]) / 1e9
            ok = Rq > 0.8
            ax.plot(Rq[ok], E[ok], color=INK_SOFT, ls=LINESTYLES[j + 1], lw=1.1, label=FAMILY_LABEL[name])
    m = bd.MAARSS_LITERATURE_POINT
    ax.plot([m["cutoff_tm"]], [m["energy_j"] / m["r_in_m"] / 1e9], marker="*", ms=12, color=INK, ls="none", label="MAARSS 6+1 array (literature)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("equivalent sharp-cutoff rigidity [T m]")
    ax.set_ylabel("stored energy per metre of habitat radius [GJ / m]")
    ax.set_title("how far above the floor every design sits", fontsize=10)
    ax.legend(fontsize=6.6, loc="upper left")
    ax.set_ylim(1e-3, 1e3)
    # --- B: softness of the cutoff
    ax = axes[1]
    for name, p in bounds.profiles.items():
        c = p["curve"]
        ls, ci = style[p["profile"]]
        ax.plot(c.rho_tm / p["bending_power_tm"], c.transmission, color=SERIES[ci], ls=ls, marker="o", ms=3.5, mec=SURFACE, lw=1.3,
                label=f"{p['profile']} profile, openings {p['opening_deg']:g} deg")
    ax.plot(bounds.slab["x"], bounds.slab["transmission"], color=INK, lw=1.4, ls="-.", label="infinite uniform slab, isotropic flux (exact)")
    ax.axvline(1.0, color=INK_SOFT, lw=0.9, ls=":")
    ax.annotate("R = bending power", (1.0, 0.5), fontsize=7.5, color=INK_SOFT, rotation=90, textcoords="offset points", xytext=(-9, 0), va="center")
    best = min((p for p in bounds.profiles.values() if p["profile"] == "uniform"), key=lambda p: p["opening_deg"], default=None)
    if best is not None:
        ratios = [r["cutoff_to_bending_power"] for r in best["rows"] if r["equivalent_cutoff_tm"] > 1.0]
        if ratios:
            ax.annotate(f"dose-equivalent cutoff / bending power:\nspherical uniform field {min(ratios):.2f}-{max(ratios):.2f}\n"
                        f"ideal slab {min(r['cutoff_to_bending_power'] for r in bounds.slab['rows'] if r['bending_power_tm'] > 2):.2f}-"
                        f"{max(r['cutoff_to_bending_power'] for r in bounds.slab['rows'] if r['bending_power_tm'] > 2):.2f}",
                        (0.03, 0.62), xycoords="axes fraction", fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xlim(0.05, 30)
    ax.set_xlabel("rigidity / equatorial bending power")
    ax.set_ylabel("transmission to the habitat (fraction of the field-off flux)")
    ax.set_title("the cutoff is soft: convex target, isotropic flux", fontsize=10)
    ax.legend(fontsize=6.8, loc="lower right")
    # --- C: mass vs radius at one target
    ax = axes[2]
    fr = bounds.floor_row(target)
    s = np.logspace(0, 2.3, 80)
    classes = ("best_design_hts", "virial_cfrp_x3")
    def band(masses, color, label, lw=1.6):
        lo = min(masses[c] for c in classes) * s / 1e3; hi = max(masses[c] for c in classes) * s / 1e3
        ax.fill_between(s, lo, hi, color=color, alpha=0.15, lw=0)
        ax.plot(s, hi, color=color, lw=lw, label=f"{label}: {ind_label(classes[0])}")
        ax.plot(s, lo, color=color, lw=lw * 0.6, ls="--", label=f"    ... {ind_label(classes[1])}")
    band(fr["active_mass_per_metre_kg"], INK, "floor (ideal field, sharp cutoff on every ray)", lw=2.0)
    if fr["spherical"]["active_mass_per_metre_kg"]:
        band(fr["spherical"]["active_mass_per_metre_kg"], SERIES[2], f"attainable spherical field ({fr['spherical']['design'].replace('_', ', ')} deg, Stormer)")
    ref = crossover.crossover_row(target, cfg.reference_design)
    if ref is not None and ref["reachable"]:
        band(ref["active_mass_per_metre_kg"], SERIES[0], f"toroid as in exp. 12, {ref['estimate'].replace('anchored_', '')}")
        ax.axvline(ref["s_min_field_m"], color=SERIES[0], lw=0.9, ls=":")
    ax.axvline(fr["s_min_field_m"], color=INK, lw=0.9, ls=":")
    ax.annotate(f"peak field > {ccfg.peak_field_limit_t:g} T to the left of the dotted lines", (0.03, 0.02), xycoords="axes fraction", fontsize=7.2, color=INK_SOFT)
    for j, mat in enumerate(cfg.materials):
        t = fr["passive_thickness_g_cm2"][mat]
        if np.isfinite(t):
            ax.plot(s, np.array([passive.shell_mass_kg(x, t, mat) for x in s]) / 1e3, color=INK_SOFT, ls=LINESTYLES[j], lw=1.8, label=f"{mat} shell, {t:.0f} g/cm2")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylim(0.3, 3e5)
    for label, r_s in cfg.scenarios:
        ax.axvline(r_s, color=GRID, lw=6, alpha=0.9, zorder=0)
        ax.annotate(f"{label} ({r_s:g} m)", (r_s, 0.4), xycoords="data", fontsize=7.2, color=INK_SOFT, rotation=90, textcoords="offset points", xytext=(-9, 0), va="bottom")
    ax.set_xlabel("habitat radius [m]")
    ax.set_ylabel("mass [t]")
    ax.set_title(f"{target * 100:.0f} % GCR point-dose reduction: floor, attainable field,\nengineered toroid and shells", fontsize=10)
    ax.legend(fontsize=6.6, loc="upper left")
    for a in axes:
        a.grid(True, which="both", color=GRID, lw=0.6)
    fig.suptitle("Experiment 13: the energy floor - what any static magnetic shield must store, and how close the toroid gets", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path)
    plt.close(fig)


def plot_belts(result, path: str, main_orbit: str | None = None, targets=(0.5, 0.9), mass_classes=("ams02_class", "best_design_hts")) -> None:
    """Figure 22: trapped protons (experiment 14) - the orbit spectra and the dose weight behind the hull; dose reduction
    against added mass at 1 m for aluminium and for the toroids; mass against satellite radius for two reduction targets
    with the small-scale crossover."""
    from simulation import passive
    cfg = result.config
    names = list(result.orbits)
    if not names:
        return
    main_orbit = main_orbit or names[0]
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.6))
    # --- A: spectra and dose weight
    ax = axes[0]
    for i, n in enumerate(names):
        o = result.orbits[n]
        E, J = o["E_mev"], o["J_cm2_s_mev"]
        ok = J > 0
        ax.plot(E[ok], J[ok], color=SERIES[i % len(SERIES)], ls=LINESTYLES[i % len(LINESTYLES)], lw=1.6, label=f"{o['label']} [{o['model'].split(' (')[0]}]")
    o = result.orbits[main_orbit]
    ax2 = ax.twinx()
    w = np.convolve(o["dose_weight"], np.ones(25) / 25, mode="same")          # display smoothing of the sub-layer Bragg structure
    ax2.fill_between(o["E_mev"], 0, w / w.max(), color=INK_SOFT, alpha=0.12, lw=0)
    ax2.plot(o["E_mev"], w / w.max(), color=INK_SOFT, lw=1.0, ls=":", label=f"dose weight behind {cfg.hull_g_cm2:g} g/cm2 (main orbit, normalised, smoothed)")
    ax2.set_ylim(0, 1.05); ax2.set_ylabel("dose-equivalent weight J x H (normalised)", color=INK_SOFT); ax2.grid(False)
    ax2.spines["right"].set_visible(True)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(2, 1000)
    ax.set_xlabel("proton kinetic energy [MeV]")
    ax.set_ylabel("omnidirectional differential flux [cm^-2 s^-1 MeV^-1]")
    ax.set_title("trapped-proton spectra and where the dose sits", fontsize=10)
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=6.6, loc="upper right")
    ax.axvline(o["median_dose_energy_mev"], color=INK_SOFT, lw=0.8, ls="--")
    ax.annotate(f"median dose energy (main orbit)\n{o['median_dose_energy_mev']:.0f} MeV = {o['median_dose_rigidity_tm']:.2f} T m", (0.03, 0.03), xycoords="axes fraction",
                fontsize=7.2, color=INK_SOFT)
    # --- B: reduction vs added mass at 1 m (main orbit)
    ax = axes[1]
    ps = result.passive_series(main_orbit)
    ax.plot([r["mass_kg"]["1"] for r in ps if r["thickness_g_cm2"] > 0], [r["reduction"] * 100 for r in ps if r["thickness_g_cm2"] > 0], color=INK_SOFT, lw=2.0, marker="s", ms=4, mec=SURFACE,
            label="aluminium shell added to the hull")
    for i, (dname, d) in enumerate(result.curves.items()):
        ser = result.active_series(main_orbit, dname)
        for j, cls in enumerate(mass_classes):
            m = np.array([r["energy_per_metre_j"] for r in ser]) / (cfg.mass_classes[cls] * 1e6) * 1e3
            ax.plot(m, [r["reduction"] * 100 for r in ser], color=SERIES[i], ls=LINESTYLES[j], lw=1.6 if j == 0 else 1.1,
                    label=f"{d['label']}, {cfg.mass_classes[cls]:g} MJ/t" if j == 0 else f"    ... {cfg.mass_classes[cls]:g} MJ/t")
    ax.set_xscale("log")
    ax.set_xlim(1, 1e5)
    ax.set_ylim(0, 100)
    ax.set_xlabel("added mass at 1 m radius [kg]")
    ax.set_ylabel(f"reduction of the proton dose equivalent behind {cfg.hull_g_cm2:g} g/cm2 [%]")
    ax.set_title(f"{o['label'].split(' (')[0]}: what a kilogram buys at 1 m\n(field only vs. aluminium)", fontsize=10)
    ax.legend(fontsize=6.6, loc="lower right")
    # --- C: mass vs radius
    ax = axes[2]
    dname = next(iter(result.curves))
    s_star = [result.crossover_row(main_orbit, t, dname)["crossover_radius_m"][mass_classes[0]] for t in targets
              if (result.crossover_row(main_orbit, t, dname) or {}).get("reachable")]
    s_max = max([max(cfg.radii_m)] + [2.0 * v for v in s_star if np.isfinite(v)])
    s = np.logspace(np.log10(min(cfg.radii_m)), np.log10(s_max), 80)
    for j, target in enumerate(targets):
        row = result.crossover_row(main_orbit, target, dname)
        if row is None or not row["reachable"]:
            ax.annotate(f"{target * 100:.0f} %: not reached", (0.03, 0.9 - 0.05 * j), xycoords="axes fraction", fontsize=8)
            continue
        t = row["al_thickness_g_cm2"]
        if np.isfinite(t):
            ax.plot(s, [passive.shell_mass_kg(x, t, "aluminium") for x in s], color=INK_SOFT, ls=LINESTYLES[j], lw=1.8, label=f"{target * 100:.0f} %: aluminium {t:.1f} g/cm2")
        masses = row["active_mass_per_metre_kg"]
        lo = min(masses[c] for c in mass_classes) * s; hi = max(masses[c] for c in mass_classes) * s
        ax.fill_between(s, lo, hi, color=SERIES[j], alpha=0.15, lw=0)
        ax.plot(s, hi, color=SERIES[j], lw=1.6, label=f"{target * 100:.0f} %: {result.curves[dname]['label'].split(',')[0]}, {cfg.mass_classes[mass_classes[0]]:g} MJ/t ({row['bending_power_tm']:.2f} T m)")
        ax.plot(s, lo, color=SERIES[j], lw=1.0, ls="--", label=f"    ... {cfg.mass_classes[mass_classes[1]]:g} MJ/t")
        v = row["crossover_radius_m"][mass_classes[0]]
        if np.isfinite(v):
            ax.axvline(v, color=SERIES[j], lw=0.8, ls=":")
            ax.annotate(f"s* = {v:.0f} m", (v, lo[0]), fontsize=7.2, color=SERIES[j], rotation=90, textcoords="offset points", xytext=(-9, 0), va="bottom")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("satellite / habitat radius [m]")
    ax.set_ylabel("mass [kg]")
    ax.set_title("magnet ~ r, shell ~ r^2: where the magnet gets lighter\n(dotted: at the lower MJ/t)", fontsize=10)
    ax.legend(fontsize=6.6, loc="upper left")
    for a in axes:
        a.grid(True, which="both", color=GRID, lw=0.6)
    fig.suptitle("Experiment 14: trapped protons - a small toroidal field against aluminium for a satellite in the radiation belts", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path)
    plt.close(fig)
