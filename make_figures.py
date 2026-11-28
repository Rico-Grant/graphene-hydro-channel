"""Generate publication-quality figures from study_results.json and saved field snapshots.

Produces 5 figures at 300 DPI in ./figures/:
  fig1_geometry_mesh.png       - Channel layouts A/B & uniform vs throat-clustered mesh zoom
  fig2_convergence.png         - Mesh convergence (R, ||div j||, flux error, Delta, D*)
  fig3_flow_vortices.png       - 2D current density |j| and recirculation streamlines in A vs B
  fig4_crossover_mechanism.png - Full D=0..inf contrast curve, Ohmic/viscous split & segment breakdown
  fig5_parametric_mid.png      - Medium-constriction width sweep (Delta, D*) & fabrication sensitivity
"""
from __future__ import annotations

import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.tri import Triangulation
import numpy as np

from mixed_fem_v2 import build_mesh, wall, LAYOUT

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(exist_ok=True)

# Publication typography & style
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.6,
    "lines.markersize": 5.5,
    "savefig.dpi": 300,
    "mathtext.fontset": "stix",
})

C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_DARK = "#222222"
C_GRAY = "#777777"


def make_fig1():
    fig = plt.figure(figsize=(10.5, 5.4), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.25])

    # Top row: full modular region [2.6, 5.8] of Layout A and Layout B
    xs_full = np.linspace(2.6, 5.8, 1200)
    for col, (name, title, color) in enumerate([
        ("A", "(a) Layout A: M–_–S–S–_–M (symmetric)", C_BLUE),
        ("B", "(b) Layout B: S–M–S–M–_–_ (asymmetric)", C_ORANGE),
    ]):
        ax = fig.add_subplot(gs[0, col])
        h, _ = wall(xs_full, name, 0.675)
        ax.fill_between(xs_full, -h, h, color=color, alpha=0.14)
        ax.plot(xs_full, h, color=color, lw=1.6)
        ax.plot(xs_full, -h, color=color, lw=1.6)
        ax.axhline(0, color=C_GRAY, lw=0.7, ls="--", alpha=0.7)
        for xe in np.r_[3.0 + np.arange(7) * 0.4]:
            ax.axvline(xe, color="#bbbbbb", lw=0.6, ls=":")
        for i, ch in enumerate(LAYOUT[name]):
            xc = 3.2 + 0.4 * i
            lbl = {"S": "S\n(0.35W)", "M": "M\n(0.675W)", "_": "Str\n(1.0W)"}[ch]
            ax.text(xc, 0.0, lbl, ha="center", va="center", fontsize=7.5,
                    color=C_DARK, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.78))
        ax.set_title(title, pad=6)
        ax.set_xlim(2.6, 5.8)
        ax.set_ylim(-0.60, 0.60)
        ax.set_xlabel(r"$x / W$")
        if col == 0:
            ax.set_ylabel(r"$y / W$")
        ax.set_aspect("equal")

    # Bottom row: Zoom on S-S throat comparing Uniform vs Clustered mesh (16x10 for visual clarity)
    for col, (label, cx, cz, lc, color) in enumerate([
        ("(c) Baseline uniform mesh ($16\\times 10$, $\\Delta x / r_c = 2.00$)", 0.0, 0.0, 0.0, "#666666"),
        ("(d) Throat-clustered mesh ($16\\times 10$, $\\Delta x_{\\min} / r_c = 0.56$)", 0.72, 0.40, 0.75, C_GREEN),
    ]):
        ax = fig.add_subplot(gs[1, col])
        tri, _, verts, _, _ = build_mesh(16, 10, cx=cx, cz=cz, lead_cluster=lc)
        xp, z = verts.T
        y = z * wall(xp, "A", 0.675)[0]
        for sgn in (-1, 1):
            ax.triplot(Triangulation(xp, sgn * y, tri), lw=0.45, color=color)
        # Mark throat tip curvature circle r_c = 0.01247 at x=4.0, y=0.175+r_c
        ax.scatter([4.0, 4.4], [0.175, 0.175], s=18, color=C_ORANGE, zorder=5, label=r"Throat tips ($r_c=0.0125W$)")
        ax.set_title(label, pad=6)
        ax.set_xlim(3.75, 4.65)
        ax.set_ylim(-0.53, 0.53)
        ax.set_xlabel(r"$x / W$")
        if col == 0:
            ax.set_ylabel(r"$y / W$")
            ax.legend(loc="lower right", frameon=True, framealpha=0.9)
        ax.set_aspect("equal")

    fig.savefig(FIGS / "fig1_geometry_mesh.png")
    plt.close(fig)


def make_fig2(res: dict):
    conv = res["convergence"]
    u_data = conv["uniform"]
    c_data = conv["clustered"]
    gd_data = conv["clustered_gd"]
    ds_data = res["dstar_convergence"]
    ext = res["extrapolation_D_inf"]

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), layout="constrained")

    # (a) Absolute resistance R_A convergence vs 1/sqrt(ndof)
    ax = axes[0, 0]
    hu = [1.0 / np.sqrt(r["ndof"]) for r in u_data[1:]]
    hc = [1.0 / np.sqrt(r["ndof"]) for r in c_data[1:]]
    hgd = [1.0 / np.sqrt(r["ndof"]) for r in gd_data]
    ax.plot(hu, [r["RA"] for r in u_data[1:]], "o--", color=C_GRAY, label=r"Uniform ($|\nabla j|^2$)")
    ax.plot(hu, [r["RA_sym"] for r in u_data[1:]], "^:", color="#999999", label=r"Uniform ($2|\varepsilon|^2$)")
    ax.plot(hc, [r["RA"] for r in c_data[1:]], "s-", color=C_BLUE, label=r"Clustered ($|\nabla j|^2$)")
    ax.plot(hc, [r["RA_sym"] for r in c_data[1:]], "d-", color=C_GREEN, alpha=0.85, label=r"Clustered ($2|\varepsilon|^2$)")
    ax.plot(hgd, [r["RA"] for r in gd_data], "x-", color=C_ORANGE, ms=6.5, mew=1.6, label=r"Clustered + grad-div ($\gamma=2$)")
    if ext["RA"]["value"] is not None:
        ax.axhline(ext["RA"]["value"], color=C_DARK, ls="-.", lw=1.0,
                   label=f"Extrapolated $R_A^\\infty = {ext['RA']['value']:.3f}$")
    ax.set_xlabel(r"Effective mesh size $h_{\mathrm{eff}} = N_{\mathrm{dof}}^{-1/2}$")
    ax.set_ylabel(r"Normalized resistance $R_A$ ($D=\infty$)")
    ax.set_title("(a) Viscous resistance convergence ($R_A$)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.8)
    ax.grid(True, alpha=0.25)

    # (b) Mass conservation errors: ||div j||_L2 & flux_max_error
    ax = axes[0, 1]
    dof_u = [r["ndof"] for r in u_data[1:]]
    dof_c = [r["ndof"] for r in c_data[1:]]
    dof_gd = [r["ndof"] for r in gd_data]
    ax.loglog(dof_u, [r["flux_A"] for r in u_data[1:]], "o--", color=C_GRAY, label="Uniform: max flux err")
    ax.loglog(dof_c, [r["flux_A"] for r in c_data[1:]], "s-", color=C_BLUE, label="Clustered: max flux err")
    ax.loglog(dof_gd, [r["flux_A"] for r in gd_data], "x-", color=C_ORANGE, ms=6.5, mew=1.6, label=r"Clust+GD ($\gamma=2$): max flux err")
    ax.loglog(dof_u, [r["div_A"] for r in u_data[1:]], "^:", color="#999999", label=r"Uniform: $\|\nabla\cdot j\|_{L^2}$")
    ax.loglog(dof_c, [r["div_A"] for r in c_data[1:]], "d-", color=C_GREEN, label=r"Clustered: $\|\nabla\cdot j\|_{L^2}$")
    ax.set_xlabel(r"Total degrees of freedom $N_{\mathrm{dof}}$")
    ax.set_ylabel("Continuity error")
    ax.set_title(r"(b) Mass conservation & divergence error ($D=\infty$)")
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), frameon=True, framealpha=0.94, fontsize=7.6)
    ax.grid(True, which="both", alpha=0.22)

    # (c) Contrast Delta(D=inf) convergence
    ax = axes[1, 0]
    ax.plot(hu, [r["delta"] for r in u_data[1:]], "o--", color=C_GRAY, label="Uniform P2/P1")
    ax.plot(hc, [r["delta"] for r in c_data[1:]], "s-", color=C_BLUE, label="Clustered P2/P1")
    ax.plot(hgd, [r["delta"] for r in gd_data], "x-", color=C_ORANGE, ms=6.5, mew=1.6, label=r"Clustered + grad-div ($\gamma=2$)")
    ax.axhline(-0.09926, color=C_PURPLE, ls=":", lw=1.4, label="Prior streamfunction (-0.09926%)")
    if ext["delta"]["value"] is not None:
        ax.axhline(ext["delta"]["value"], color=C_DARK, ls="-.", lw=1.0,
                   label=f"Extrapolated $\\Delta_\\infty = {ext['delta']['value']:.4f}\\%$")
    ax.set_xlabel(r"Effective mesh size $h_{\mathrm{eff}} = N_{\mathrm{dof}}^{-1/2}$")
    ax.set_ylabel(r"Relative contrast $\Delta = 100(R_A/R_B - 1)$ (%)")
    ax.set_title(r"(c) Pure viscous contrast $\Delta(D=\infty)$ convergence")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.8)
    ax.grid(True, alpha=0.25)

    # (d) Crossover D* convergence (Uniform vs Clustered)
    ax = axes[1, 1]
    # Uniform D* values from earlier analysis: 24x16=0.39279, 36x22=0.38699, 48x28=0.38529
    h_u_ds = [1.0 / np.sqrt(35843), 1.0 / np.sqrt(73193), 1.0 / np.sqrt(123503)]
    ds_u = [0.39279, 0.38699, 0.38529]
    cl_ds = [r for r in ds_data if r["gamma"] == 0.0]
    gd_ds = [r for r in ds_data if r["gamma"] > 0.0]
    ax.plot(h_u_ds, ds_u, "o--", color=C_GRAY, label="Uniform (linear interp)")
    ax.plot([1.0 / np.sqrt(r["ndof"]) for r in cl_ds], [r["D_star"] for r in cl_ds],
            "s-", color=C_BLUE, label="Clustered (exact Brent root)")
    if gd_ds:
        ax.scatter([1.0 / np.sqrt(r["ndof"]) for r in gd_ds], [r["D_star"] for r in gd_ds],
                   marker="x", s=55, lw=1.8, color=C_ORANGE, zorder=6, label=r"Clustered + grad-div ($\gamma=2$)")
    ds_ext = res["dstar_extrap"]["value"]
    if ds_ext is not None:
        ax.axhline(ds_ext, color=C_DARK, ls="-.", lw=1.0, label=f"Extrapolated $D^*_\\infty = {ds_ext:.5f}$")
    ax.set_xlabel(r"Effective mesh size $h_{\mathrm{eff}} = N_{\mathrm{dof}}^{-1/2}$")
    ax.set_ylabel(r"Crossover Gurzhi length $D^* = D_\nu^* / W$")
    ax.set_title(r"(d) Crossover $D^*$ convergence")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.8)
    ax.grid(True, alpha=0.25)

    fig.savefig(FIGS / "fig2_convergence.png")
    plt.close(fig)


def make_fig3():
    fig = plt.figure(figsize=(10.5, 6.2), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 0.03], hspace=0.18, wspace=0.04)

    fA = np.load(DATA / "field_A_48x28_inf.npz")
    fB = np.load(DATA / "field_B_48x28_inf.npz")

    # Compute common vmax
    vmax = max(np.hypot(fA["ux"], fA["uy"]).max(), np.hypot(fB["ux"], fB["uy"]).max())
    c_handle = None

    for row, (name, f, title, xlim) in enumerate([
        ("A", fA, "(a) Layout A (M–_–S–S–_–M): Strong symmetric S–S cavity vortex (0.69% recirculation)", (2.9, 5.5)),
        ("B", fB, "(b) Layout B (S–M–S–M–_–_): Separated weaker cavities (0.20–0.23% recirculation)", (2.9, 5.5)),
    ]):
        ax = fig.add_subplot(gs[row, 0])
        t = f["t6"]
        x, y = f["xy"].T
        mag = np.hypot(f["ux"], f["uy"])
        t4 = np.concatenate([t[:, ids] for ids in ([0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5])])
        for sgn in (-1, 1):
            c_handle = ax.tripcolor(
                Triangulation(x, sgn * y, t4), mag, shading="gouraud",
                cmap="viridis", vmin=0.0, vmax=vmax
            )

        # Overlay exact streamfunction contours (main flow + recirculation vortices!)
        xs = f["xs"]
        z_col = f["z_col"]
        psi = f["psi_grid"]  # shape (nx, nz), 0 at centerline, 0.5 at wall, >0.5 in vortices
        XX = np.broadcast_to(xs[:, None], psi.shape)
        HH = wall(xs, name, 0.675)[0][:, None]
        YY = HH * z_col[None, :]

        main_levels = [0.05, 0.15, 0.25, 0.35, 0.45, 0.495]
        eddy_levels = [0.5002, 0.5006, 0.5012, 0.5020, 0.5030]
        for sgn in (-1, 1):
            ax.contour(XX, sgn * YY, psi, levels=main_levels, colors="white", linewidths=0.55, alpha=0.65)
            ax.contour(XX, sgn * YY, psi, levels=eddy_levels, colors="#ff6b6b", linewidths=0.95, alpha=0.95)
            ax.plot(xs, sgn * wall(xs, name, 0.675)[0], color="#111111", lw=1.0)

        # Highlight backflow eddy centers
        if name == "A":
            ax.annotate("S–S cavity eddy\n(0.69% of $I$)", xy=(4.20, 0.33), xytext=(4.55, 0.39),
                        color="white", fontsize=8.2, fontweight="bold",
                        arrowprops=dict(arrowstyle="->", color="#ff6b6b", lw=1.2),
                        bbox=dict(boxstyle="round,pad=0.2", fc="#111111", ec="#ff6b6b", alpha=0.75))
        else:
            ax.annotate("Weaker separated eddies\n(0.20–0.23% of $I$)", xy=(4.21, 0.41), xytext=(4.58, 0.36),
                        color="white", fontsize=8.2, fontweight="bold",
                        arrowprops=dict(arrowstyle="->", color="#ff6b6b", lw=1.2),
                        bbox=dict(boxstyle="round,pad=0.2", fc="#111111", ec="#ff6b6b", alpha=0.75))

        ax.set_title(title, pad=6)
        ax.set_xlim(*xlim)
        ax.set_ylim(-0.54, 0.54)
        ax.set_ylabel(r"$y / W$")
        if row == 1:
            ax.set_xlabel(r"$x / W$")
        ax.set_aspect("equal")

    cax = fig.add_subplot(gs[:, 1])
    cb = fig.colorbar(c_handle, cax=cax)
    cb.set_label(r"Normalized current density $|\mathbf{j}| / (I/W)$")

    fig.savefig(FIGS / "fig3_flow_vortices.png")
    plt.close(fig)


def make_fig4(res: dict):
    sweep = res["D_sweep"]
    # Separate D=0, finite D, D=inf
    ohmic = sweep[0]
    visc = sweep[-1]
    fin = sweep[1:-1]
    Ds = np.array([r["D"] for r in fin])
    deltas = np.array([r["delta"] for r in fin])
    dR_tot = np.array([r["dR_tot"] for r in fin])
    dR_drag = np.array([r["dR_drag"] for r in fin])
    dR_visc = np.array([r["dR_visc"] for r in fin])
    ds_ext = res["dstar_extrap"]["value"]

    fig = plt.figure(figsize=(11.0, 7.2), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.0])

    # (a) Full D-sweep of Delta(D) on symlog/log x-axis with D=0 and D=inf markers
    ax = fig.add_subplot(gs[0, :])
    ax.semilogx(Ds, deltas, "o-", color=C_BLUE, lw=1.9, ms=5, label=r"Stokes–Brinkman ($36\times 22$ clustered)")
    ax.axhline(0.0, color=C_DARK, lw=0.9, ls="--")
    ax.axhline(ohmic["delta"], color=C_ORANGE, lw=1.1, ls=":", label=f"Exact Ohmic Laplace limit $D=0$: $\\Delta = {ohmic['delta']:+.4f}\\%$")
    ax.axhline(visc["delta"], color=C_GREEN, lw=1.1, ls="-.", label=f"Pure viscous limit $D\\to\\infty$: $\\Delta = {visc['delta']:+.4f}\\%$")
    if ds_ext is not None:
        ax.axvline(ds_ext, color="#aa2222", lw=1.1, ls="--", alpha=0.8)
        ax.scatter([ds_ext], [0.0], s=60, color="#aa2222", zorder=6)
        ax.annotate(f"Crossover $D^* \\approx {ds_ext:.4f}$", xy=(ds_ext, 0.0),
                    xytext=(ds_ext * 1.45, 0.038), fontsize=9, fontweight="bold", color="#aa2222",
                    arrowprops=dict(arrowstyle="->", color="#aa2222", lw=1.2))
    # Annotate non-monotonic peak!
    ipk = int(np.argmax(deltas))
    ax.annotate(f"No-slip boundary-layer peak\n$D \\approx {Ds[ipk]:.2f},\\ \\Delta = {deltas[ipk]:+.3f}\\%$",
                xy=(Ds[ipk], deltas[ipk]), xytext=(Ds[ipk] * 1.9, deltas[ipk] - 0.015),
                fontsize=8.5, color=C_BLUE,
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.1))
    ax.fill_between(Ds, 0, deltas, where=(deltas >= 0), color=C_ORANGE, alpha=0.10, interpolate=True)
    ax.fill_between(Ds, 0, deltas, where=(deltas <= 0), color=C_GREEN, alpha=0.10, interpolate=True)
    ax.text(0.052, 0.025, r"$R_A > R_B$ (Ohmic-dominated)", color=C_ORANGE, fontsize=8.8, fontweight="bold")
    ax.text(1.3, -0.045, r"$R_A < R_B$ (Viscous-dominated)", color=C_GREEN, fontsize=8.8, fontweight="bold")
    ax.set_xlabel(r"Dimensionless Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"Relative resistance contrast $\Delta = 100(R_A/R_B - 1)$ (%)")
    ax.set_title(r"(a) Non-monotonic Ohmic-to-viscous contrast curve $\Delta(D)$ from $D=0$ to $D\to\infty$")
    ax.set_xlim(0.035, 6.0)
    ax.set_ylim(-0.12, 0.195)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.2)
    ax.grid(True, which="both", alpha=0.22)

    # (b) Physical decomposition: dR_tot = dR_drag + dR_visc (focusing on crossover range D <= 0.75)
    ax = fig.add_subplot(gs[1, 0])
    m_sub = Ds <= 0.80
    ax.plot(Ds[m_sub], dR_drag[m_sub], "s-", color=C_ORANGE, label=r"$\Delta R_{\mathrm{drag}} = R_{\mathrm{drag}}^A - R_{\mathrm{drag}}^B > 0$")
    ax.plot(Ds[m_sub], dR_visc[m_sub], "d-", color=C_GREEN, label=r"$\Delta R_{\mathrm{visc}} = R_{\mathrm{visc}}^A - R_{\mathrm{visc}}^B < 0$")
    ax.plot(Ds[m_sub], dR_tot[m_sub], "o-", color=C_DARK, lw=2.0, label=r"$\Delta R_{\mathrm{tot}} = \Delta R_{\mathrm{drag}} + \Delta R_{\mathrm{visc}}$")
    ax.axhline(0.0, color=C_GRAY, lw=0.8, ls="--")
    if ds_ext is not None:
        ax.axvline(ds_ext, color="#aa2222", lw=1.0, ls="--", alpha=0.75)
    ax.set_xlabel(r"Dimensionless Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"Resistance difference $R_A - R_B$")
    ax.set_title("(b) Competition between Ohmic penalty & viscous saving")
    ax.set_xlim(0.03, 0.78)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.0)
    ax.grid(True, alpha=0.25)

    # (c) Grouped viscous dissipation redistribution (48x28 clustered, D=inf)
    ax = fig.add_subplot(gs[1, 1])
    cl48 = [r for r in res["convergence"]["clustered"] if r["n"] == 48][0]
    sA, sB = cl48["seg_A"], cl48["seg_B"]
    # A: LeadL(0), M(1), _(2), S(3), S(4), _(5), M(6), LeadR(7)
    # B: LeadL(0), S(1), M(2), S(3), M(4), _(5), _(6), LeadR(7)
    labels = ["2× Strong\n(S)", "2× Medium\n(M)", "2× Straight\n(_)", "2× Leads\n(3W each)", "Net Total\n(A − B)"]
    diffs = [
        (sA[3] + sA[4]) - (sB[1] + sB[3]),
        (sA[1] + sA[6]) - (sB[2] + sB[4]),
        (sA[2] + sA[5]) - (sB[5] + sB[6]),
        (sA[0] + sA[7]) - (sB[0] + sB[7]),
        sum(sA) - sum(sB),
    ]
    bar_colors = [C_ORANGE if v > 0 else C_GREEN for v in diffs[:-1]] + [C_BLUE]
    x_pos = np.arange(len(labels))
    bars = ax.bar(x_pos, diffs, color=bar_colors, width=0.58, edgecolor="#222222", lw=0.7)
    ax.axhline(0.0, color=C_DARK, lw=0.8)
    for b, v in zip(bars, diffs):
        va = "bottom" if v >= 0 else "top"
        off = 0.25 if v >= 0 else -0.25
        ax.text(b.get_x() + b.get_width() / 2, v + off, f"{v:+.2f}", ha="center", va=va, fontsize=8.2, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=8.3)
    ax.set_ylabel(r"Viscous dissipation difference $P_A - P_B$ ($D=\infty$)")
    ax.set_title("(c) Inter-module dissipation redistribution (48×28)")
    ax.set_ylim(-8.5, 11.2)
    ax.grid(True, axis="y", alpha=0.25)

    fig.savefig(FIGS / "fig4_crossover_mechanism.png")
    plt.close(fig)


def make_fig5(res: dict):
    ms = res["mid_sweep"]
    mw = res.get("mid_window", [])
    wb = res.get("window_bounds", {})
    fab = res["fabrication_sensitivity"]
    mids = np.array([r["mid"] for r in ms])
    dl0 = np.array([r["delta_0"] for r in ms])
    dl12 = np.array([r["delta_012"] for r in ms])
    dlinf = np.array([r["delta_inf"] for r in ms])

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3), layout="constrained")

    # (a) Full mid sweep showing large ordering contrast and narrow sign-reversal window
    ax = axes[0]
    w_min = wb.get("w_min_visc", 0.670)
    w_max = wb.get("w_max_ohmic", 0.703)
    ax.axvspan(w_min, w_max, color="#ffd966", alpha=0.35, label=f"Sign-reversal window\n$w_M \\in [{w_min:.3f}, {w_max:.3f}]$")
    ax.plot(mids, dl0, "o--", color=C_ORANGE, label=r"Ohmic limit ($D=0$)")
    ax.plot(mids, dl12, "^-", color=C_PURPLE, label=r"Boundary-layer regime ($D=0.12$)")
    ax.plot(mids, dlinf, "s-", color=C_GREEN, label=r"Pure viscous limit ($D=\infty$)")
    ax.axhline(0.0, color=C_DARK, lw=0.8, ls=":")
    ax.axvline(0.675, color="#aa2222", lw=0.9, ls="--", alpha=0.8)
    ax.set_xlabel(r"Medium constriction width $w_M / W$")
    ax.set_ylabel(r"Relative resistance contrast $\Delta$ (%)")
    ax.set_title(r"(a) Ordering contrast vs. medium-neck width $w_M$")
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.6)
    ax.grid(True, alpha=0.25)

    # (b) Zoomed (w_M, D) phase diagram inside the sign-reversal window
    ax = axes[1]
    w_pts = [r["mid"] for r in mw if r["D_star"] is not None]
    d_pts = [r["D_star"] for r in mw if r["D_star"] is not None]
    if w_pts:
        w_arr = np.array(w_pts)
        d_arr = np.array(d_pts)
        ax.semilogy(w_arr, d_arr, "D-", color=C_BLUE, lw=1.9, ms=5.5, label=r"Zero-crossing boundary $D^*(w_M)$")
        ax.fill_between(w_arr, 0.03, d_arr, color=C_ORANGE, alpha=0.12)
        ax.fill_between(w_arr, d_arr, 3.5, color=C_GREEN, alpha=0.12)
        ax.text(0.688, 0.068, r"$\Delta > 0$ ($R_A > R_B$)", color=C_ORANGE, fontsize=8.8, fontweight="bold")
        ax.text(0.682, 0.72, r"$\Delta < 0$ ($R_A < R_B$)", color=C_GREEN, fontsize=8.8, fontweight="bold")
    ax.axvline(w_min, color=C_GREEN, lw=1.0, ls=":", label=f"$\\Delta(\\infty)=0$: $w_M={w_min:.4f}$")
    ax.axvline(w_max, color=C_ORANGE, lw=1.0, ls=":", label=f"$\\Delta(0)=0$: $w_M={w_max:.4f}$")
    ax.scatter([0.675], [0.3847], s=65, color="#aa2222", zorder=6, label=r"Ref. geometry ($w_M=0.675, D^*=0.384$)")
    ax.set_xlabel(r"Medium constriction width $w_M / W$")
    ax.set_ylabel(r"Crossover Gurzhi length $D^* = D_\nu^* / W$")
    ax.set_title(r"(b) Phase diagram inside the sign-reversal window")
    ax.set_xlim(0.666, 0.706)
    ax.set_ylim(0.05, 3.0)
    ax.grid(True, which="both", alpha=0.22)

    s_oh = abs(fab["ohmic"]["dlnR_dlnwS"])
    s_vi = abs(fab["viscous"]["dlnR_dlnwS"])
    txt = (
        "Strong-throat sensitivity $|\\partial \\ln R / \\partial \\ln w_S|$:\n"
        f"Ohmic: {s_oh:.2f} | Viscous: {s_vi:.2f}\n"
        f"0.1% $\\Delta$ equiv. to $\\delta w_S/w_S \\approx {0.10/s_vi:.3f}\\%$"
    )
    ax.text(0.97, 0.96, txt, transform=ax.transAxes, fontsize=7.3,
            va="top", ha="right",
            bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#cccccc", alpha=0.95))
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.2)

    fig.savefig(FIGS / "fig5_parametric_mid.png")
    plt.close(fig)


def main():
    with (DATA / "study_results.json").open("r", encoding="utf-8") as f:
        res = json.load(f)
    make_fig1()
    make_fig2(res)
    make_fig3()
    make_fig4(res)
    make_fig5(res)
    print("Generated all 5 figures in", FIGS)


if __name__ == "__main__":
    main()
