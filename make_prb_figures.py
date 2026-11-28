"""Generate publication-ready APS Physical Review B figures (vector PDF + 400 DPI PNG).

Produces 6 figures in ./figures_prb/:
  prb_fig1_geometry.(pdf|png)     - Modular layouts A/B & uniform vs throat-clustered mesh
  prb_fig2_convergence.(pdf|png)  - Mesh convergence, continuity error scaling, Delta(inf) & D*
  prb_fig3_vortices.(pdf|png)     - 2D current density |j| and cavity vortices in A vs B
  prb_fig4_mechanism.(pdf|png)    - Smooth D->0+ bridge, variance decomposition & module spillover
  prb_fig5_slip_phase.(pdf|png)   - 2D (D, lambda_b) map, (lambda_b, w_M) polarity inversion & Type-I/II curves
  prb_fig6_permutations.(pdf|png) - 48-permutation spectrum, boundary inversion & NN pairwise law
"""
from __future__ import annotations

import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors as mcolors
from matplotlib.tri import Triangulation
import numpy as np

from mixed_fem_v3 import build_mesh, wall, NAMED_LAYOUTS

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "figures_prb"
OUT.mkdir(exist_ok=True)

# Authentic APS / Physical Review B style (Times/STIX serif + inward ticks on all 4 sides)
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.2,
    "axes.titlesize": 9.6,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 7.8,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 3.8,
    "ytick.major.size": 3.8,
    "xtick.minor.size": 2.1,
    "ytick.minor.size": 2.1,
    "xtick.major.width": 0.75,
    "ytick.major.width": 0.75,
    "xtick.minor.width": 0.55,
    "ytick.minor.width": 0.55,
    "lines.linewidth": 1.5,
    "lines.markersize": 4.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Refined cohesive APS colorblind-safe palette
C_NAVY = "#1B4F72"
C_BLUE = "#0072B2"
C_VERM = "#C0392B"
C_AMBER = "#D35400"
C_TEAL = "#117A65"
C_PURPLE = "#7D3C98"
C_SLATE = "#566573"
C_INK = "#1C2833"


def _save(fig, stem: str):
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=400, bbox_inches="tight")
    plt.close(fig)


def make_fig1():
    fig = plt.figure(figsize=(7.0, 4.35), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.28])

    xs_full = np.linspace(2.65, 5.75, 1400)
    for col, (key, tag, title, col_fill, col_line) in enumerate([
        ("A", "(a)", "Layout A: M–_–S–S–_–M (symmetric)", "#D6EAF8", C_BLUE),
        ("B", "(b)", "Layout B: S–M–S–M–_–_ (asymmetric)", "#FADBD8", C_VERM),
    ]):
        ax = fig.add_subplot(gs[0, col])
        h, _ = wall(xs_full, key, 0.675)
        ax.fill_between(xs_full, -h, h, color=col_fill, alpha=0.55)
        ax.plot(xs_full, h, color=col_line, lw=1.45)
        ax.plot(xs_full, -h, color=col_line, lw=1.45)
        ax.axhline(0, color=C_SLATE, lw=0.55, ls="--", alpha=0.65)
        for xe in 3.0 + np.arange(7) * 0.4:
            ax.axvline(xe, color="#AEB6BF", lw=0.55, ls=":")
        seq = NAMED_LAYOUTS[key]
        for i, ch in enumerate(seq):
            xc = 3.2 + 0.4 * i
            lbl = {"S": "S\n0.35", "M": "M\n0.675", "_": "Str\n1.00"}[ch]
            ax.text(xc, 0.0, lbl, ha="center", va="center", fontsize=6.6, color=C_INK,
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82))
        ax.set_title(f"{tag} {title}", pad=4.5, fontsize=8.8)
        ax.set_xlim(2.65, 5.75)
        ax.set_ylim(-0.58, 0.58)
        ax.set_xlabel(r"$x / W$")
        if col == 0:
            ax.set_ylabel(r"$y / W$")
        ax.set_aspect("equal")
        ax.minorticks_on()

    for col, (tag, title, cx, cz, lc, color) in enumerate([
        ("(c)", r"Uniform mesh ($16\times 10$, $\Delta x/r_c = 2.00$)", 0.0, 0.0, 0.0, "#5D6D7E"),
        ("(d)", r"Throat-clustered mesh ($16\times 10$, $\Delta x_{\min}/r_c = 0.56$)", 0.72, 0.40, 0.75, C_TEAL),
    ]):
        ax = fig.add_subplot(gs[1, col])
        tri, _, verts, _, _, _ = build_mesh(16, 10, cx=cx, cz=cz, lead_cluster=lc)
        xp, z = verts.T
        y = z * wall(xp, "A", 0.675)[0]
        for sgn in (-1, 1):
            ax.triplot(Triangulation(xp, sgn * y, tri), lw=0.38, color=color)
        ax.scatter([4.0, 4.4], [0.175, 0.175], s=16, color=C_VERM, zorder=6,
                   label=r"Throat tips ($r_c = 0.0125W$)")
        ax.set_title(f"{tag} {title}", pad=4.5, fontsize=8.6)
        ax.set_xlim(3.76, 4.64)
        ax.set_ylim(-0.52, 0.52)
        ax.set_xlabel(r"$x / W$")
        if col == 0:
            ax.set_ylabel(r"$y / W$")
            ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#D5D8DC", framealpha=0.95, fontsize=7.2)
        ax.set_aspect("equal")
        ax.minorticks_on()

    _save(fig, "prb_fig1_geometry")


def make_fig2(res: dict):
    conv = res["convergence"]
    u_data = conv["uniform"]
    c_data = conv["clustered"]
    gd_data = conv["clustered_gd"]
    ds_data = res["dstar_convergence"]
    ext = res["extrapolation_D_inf"]

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.4), layout="constrained")

    # (a) R_A convergence
    ax = axes[0, 0]
    hu = np.array([1.0 / np.sqrt(r["ndof"]) for r in u_data[1:]]) * 1e3
    hc = np.array([1.0 / np.sqrt(r["ndof"]) for r in c_data[1:]]) * 1e3
    hgd = np.array([1.0 / np.sqrt(r["ndof"]) for r in gd_data]) * 1e3
    ax.plot(hu, [r["RA"] for r in u_data[1:]], "o--", color=C_SLATE, lw=1.25, label=r"Uniform ($|\nabla\mathbf{j}|^2$)")
    ax.plot(hu, [r["RA_sym"] for r in u_data[1:]], "^:", color="#95A5A6", lw=1.15, label=r"Uniform ($2|\varepsilon|^2$)")
    ax.plot(hc, [r["RA"] for r in c_data[1:]], "s-", color=C_BLUE, label=r"Clustered ($|\nabla\mathbf{j}|^2$)")
    ax.plot(hc, [r["RA_sym"] for r in c_data[1:]], "d-", color=C_TEAL, lw=1.25, label=r"Clustered ($2|\varepsilon|^2$)")
    ax.plot(hgd, [r["RA"] for r in gd_data], "x-", color=C_AMBER, ms=5.5, mew=1.4, label=r"Clustered + GD ($\gamma=2$)")
    ax.axhline(ext["RA"]["value"], color=C_INK, ls="-.", lw=0.9, label=f"$R_A^\\infty = {ext['RA']['value']:.3f}$")
    ax.set_xlabel(r"$10^3\,N_{\mathrm{dof}}^{-1/2}$")
    ax.set_ylabel(r"$R_A(D=\infty)$")
    ax.set_title(r"(a) Viscous resistance convergence", fontsize=9.0)
    ax.legend(loc="upper left", frameon=True, edgecolor="#D5D8DC", fontsize=6.8)
    ax.minorticks_on()
    ax.grid(True, alpha=0.16, lw=0.45)

    # (b) Mass conservation errors
    ax = axes[0, 1]
    dof_u = np.array([r["ndof"] for r in u_data[1:]])
    dof_c = np.array([r["ndof"] for r in c_data[1:]])
    dof_gd = np.array([r["ndof"] for r in gd_data])
    ax.loglog(dof_u, [r["flux_A"] for r in u_data[1:]], "o--", color=C_SLATE, lw=1.25, label="Uniform: flux err.")
    ax.loglog(dof_c, [r["flux_A"] for r in c_data[1:]], "s-", color=C_BLUE, label="Clustered: flux err.")
    ax.loglog(dof_gd, [r["flux_A"] for r in gd_data], "x-", color=C_AMBER, ms=5.5, mew=1.4, label=r"Clust.+GD: flux err.")
    ax.loglog(dof_u, [r["div_A"] for r in u_data[1:]], "^:", color="#95A5A6", lw=1.15, label=r"Uniform: $\|\nabla\cdot\mathbf{j}\|_{L^2}$")
    ax.loglog(dof_c, [r["div_A"] for r in c_data[1:]], "d-", color=C_TEAL, lw=1.25, label=r"Clustered: $\|\nabla\cdot\mathbf{j}\|_{L^2}$")
    from matplotlib.ticker import NullFormatter, FixedLocator
    ax.xaxis.set_major_locator(FixedLocator([2e4, 5e4, 1e5, 2e5]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"Degrees of freedom $N_{\mathrm{dof}}$")
    ax.set_ylabel(r"Continuity error")
    ax.set_title(r"(b) Mass conservation scaling ($D=\infty$)", fontsize=9.0)
    ax.legend(loc="center left", bbox_to_anchor=(0.015, 0.53), frameon=True, facecolor="white", framealpha=0.95, edgecolor="#D5D8DC", fontsize=6.4)
    ax.grid(True, which="both", alpha=0.14, lw=0.4)

    # (c) Delta(D=inf)
    ax = axes[1, 0]
    ax.plot(hu, [r["delta"] for r in u_data[1:]], "o--", color=C_SLATE, lw=1.25, label="Uniform P2/P1")
    ax.plot(hc, [r["delta"] for r in c_data[1:]], "s-", color=C_BLUE, label="Clustered P2/P1")
    ax.plot(hgd, [r["delta"] for r in gd_data], "x-", color=C_AMBER, ms=5.5, mew=1.4, label=r"Clustered + GD ($\gamma=2$)")
    ax.axhline(-0.09926, color=C_PURPLE, ls=":", lw=1.2, label="Streamfunction (-0.0993%)")
    ax.axhline(ext["delta"]["value"], color=C_INK, ls="-.", lw=0.9, label=f"$\\Delta_\\infty = {ext['delta']['value']:.4f}\\%$")
    ax.set_xlabel(r"$10^3\,N_{\mathrm{dof}}^{-1/2}$")
    ax.set_ylabel(r"$\Delta(D=\infty)$ (%)")
    ax.set_title(r"(c) Pure viscous contrast convergence", fontsize=9.0)
    ax.legend(loc="upper left", frameon=True, edgecolor="#D5D8DC", fontsize=6.8)
    ax.minorticks_on()
    ax.grid(True, alpha=0.16, lw=0.45)

    # (d) D* convergence
    ax = axes[1, 1]
    h_u_ds = np.array([1.0 / np.sqrt(35843), 1.0 / np.sqrt(73193), 1.0 / np.sqrt(123503)]) * 1e3
    ds_u = [0.39279, 0.38699, 0.38529]
    cl_ds = [r for r in ds_data if r["gamma"] == 0.0]
    gd_ds = [r for r in ds_data if r["gamma"] > 0.0]
    ax.plot(h_u_ds, ds_u, "o--", color=C_SLATE, lw=1.25, label="Uniform (interp.)")
    ax.plot(np.array([1.0 / np.sqrt(r["ndof"]) for r in cl_ds]) * 1e3, [r["D_star"] for r in cl_ds],
            "s-", color=C_BLUE, label="Clustered (Brent root)")
    ax.scatter(np.array([1.0 / np.sqrt(r["ndof"]) for r in gd_ds]) * 1e3, [r["D_star"] for r in gd_ds],
               marker="x", s=42, lw=1.6, color=C_AMBER, zorder=6, label=r"Clustered + GD ($\gamma=2$)")
    ds_ext = res["dstar_extrap"]["value"]
    ax.axhline(ds_ext, color=C_INK, ls="-.", lw=0.9, label=f"$D^*_\\infty = {ds_ext:.5f}$")
    ax.set_xlabel(r"$10^3\,N_{\mathrm{dof}}^{-1/2}$")
    ax.set_ylabel(r"Crossover $D^* = D_\nu^* / W$")
    ax.set_title(r"(d) Crossover $D^*$ convergence", fontsize=9.0)
    ax.legend(loc="upper left", frameon=True, edgecolor="#D5D8DC", fontsize=6.8)
    ax.minorticks_on()
    ax.grid(True, alpha=0.16, lw=0.45)

    _save(fig, "prb_fig2_convergence")


def make_fig3():
    fig = plt.figure(figsize=(7.0, 4.35), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 0.028], wspace=0.03)

    fA = np.load(DATA / "field_A_48x28_inf.npz")
    fB = np.load(DATA / "field_B_48x28_inf.npz")
    vmax = max(np.hypot(fA["ux"], fA["uy"]).max(), np.hypot(fB["ux"], fB["uy"]).max())
    c_handle = None

    for row, (name, f, title) in enumerate([
        ("A", fA, "(a) Layout A (M–_–S–S–_–M): Symmetric S–S cavity vortex (0.69% recirculation)"),
        ("B", fB, "(b) Layout B (S–M–S–M–_–_): Separated weaker eddies (0.20–0.23% recirculation)"),
    ]):
        ax = fig.add_subplot(gs[row, 0])
        ax.set_rasterization_zorder(2)
        t = f["t6"]
        x, y = f["xy"].T
        mag = np.hypot(f["ux"], f["uy"])
        t4 = np.concatenate([t[:, ids] for ids in ([0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5])])
        for sgn in (-1, 1):
            c_handle = ax.tripcolor(
                Triangulation(x, sgn * y, t4), mag, shading="gouraud",
                cmap="viridis", vmin=0.0, vmax=vmax, zorder=1
            )

        xs = f["xs"]
        z_col = f["z_col"]
        psi = f["psi_grid"]
        XX = np.broadcast_to(xs[:, None], psi.shape)
        HH = wall(xs, name, 0.675)[0][:, None]
        YY = HH * z_col[None, :]
        main_levels = [0.05, 0.15, 0.25, 0.35, 0.45, 0.495]
        eddy_levels = [0.5002, 0.5006, 0.5012, 0.5020, 0.5030]
        for sgn in (-1, 1):
            ax.contour(XX, sgn * YY, psi, levels=main_levels, colors="white", linewidths=0.5, alpha=0.68, zorder=3)
            ax.contour(XX, sgn * YY, psi, levels=eddy_levels, colors="#FF6B6B", linewidths=0.88, alpha=0.96, zorder=4)
            ax.plot(xs, sgn * wall(xs, name, 0.675)[0], color="#111111", lw=0.95, zorder=5)

        if name == "A":
            ax.annotate(r"Cavity vortex" + "\n" + r"(0.69% of $I$)", xy=(4.20, 0.33), xytext=(4.56, 0.37),
                        color="white", fontsize=7.4, fontweight="bold", zorder=6,
                        arrowprops=dict(arrowstyle="->", color="#FF6B6B", lw=1.05),
                        bbox=dict(boxstyle="round,pad=0.2", fc="#17202A", ec="#FF6B6B", lw=0.7, alpha=0.85))
        else:
            ax.annotate(r"Separated eddies" + "\n" + r"(0.20–0.23% of $I$)", xy=(4.21, 0.41), xytext=(4.56, 0.35),
                        color="white", fontsize=7.4, fontweight="bold", zorder=6,
                        arrowprops=dict(arrowstyle="->", color="#FF6B6B", lw=1.05),
                        bbox=dict(boxstyle="round,pad=0.2", fc="#17202A", ec="#FF6B6B", lw=0.7, alpha=0.85))

        ax.set_title(title, pad=4.5, fontsize=8.7)
        ax.set_xlim(2.9, 5.5)
        ax.set_ylim(-0.53, 0.53)
        ax.set_ylabel(r"$y / W$")
        if row == 1:
            ax.set_xlabel(r"$x / W$")
        ax.set_aspect("equal")
        ax.minorticks_on()

    cax = fig.add_subplot(gs[:, 1])
    cb = fig.colorbar(c_handle, cax=cax)
    cb.set_label(r"$|\mathbf{j}| / (I / W)$")
    cb.ax.tick_params(direction="in")

    _save(fig, "prb_fig3_vortices")


def make_fig4(res: dict, ext: dict, chk: dict):
    sweep = res["D_sweep"]
    ohmic = sweep[0]
    visc = sweep[-1]
    fin = sweep[1:-1]

    # Merge ultra-small D checks (48x28, D=0.01..0.03) with 36x22 D_sweep (D>=0.04)
    sm48 = [r for r in chk["small_D"] if r["n"] == 48 and 0.0 < r["D"] < 0.04]
    Ds_all = np.array([r["D"] for r in sm48] + [r["D"] for r in fin])
    dls_all = np.array([r["delta"] for r in sm48] + [r["delta"] for r in fin])
    ds_ext = res["dstar_extrap"]["value"]

    vd = [r for r in ext["variance_decomposition"] if r["D"] is not None and 0 < r["D"] <= 0.80]
    vd0 = ext["variance_decomposition"][0]
    Dv = np.array([0.0] + [r["D"] for r in vd])
    dR_var_u = np.array([vd0["dR_var_u"]] + [r["dR_var_u"] for r in vd])
    dR_trans_v = np.array([vd0["dR_trans_v"]] + [r["dR_trans_v"] for r in vd])
    dR_visc = np.array([0.0] + [r["dR_visc"] for r in vd])
    dR_tot = dR_var_u + dR_trans_v + dR_visc

    fig = plt.figure(figsize=(7.0, 5.25), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.0])

    # (a) Full D-sweep from D=0.01 to 5.0 smoothly approaching Ohmic limit
    ax = fig.add_subplot(gs[0, :])
    ax.semilogx(Ds_all, dls_all, "o-", color=C_BLUE, lw=1.6, ms=4.3, label=r"Stokes–Brinkman ($\lambda_b = 0$)")
    ax.axhline(0.0, color=C_INK, lw=0.75, ls="--")
    ax.axhline(ohmic["delta"], color=C_AMBER, lw=1.05, ls=":", label=f"Ohmic Laplace limit ($D=0$): ${ohmic['delta']:+.4f}\\%$")
    ax.axhline(visc["delta"], color=C_TEAL, lw=1.05, ls="-.", label=f"Pure viscous limit ($D\\to\\infty$): ${visc['delta']:+.4f}\\%$")
    ax.axvline(ds_ext, color=C_VERM, lw=1.0, ls="--", alpha=0.85)
    ax.scatter([ds_ext], [0.0], s=46, color=C_VERM, zorder=6)
    ax.annotate(f"$D^*_\\infty = {ds_ext:.4f}$", xy=(ds_ext, 0.0), xytext=(ds_ext * 1.48, 0.042),
                fontsize=8.2, fontweight="bold", color=C_VERM,
                arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.0))
    ipk = int(np.argmax(dls_all))
    ax.annotate(f"Boundary-layer peak\n($D \\approx {Ds_all[ipk]:.2f}$, ${dls_all[ipk]:+.3f}\\%$)",
                xy=(Ds_all[ipk], dls_all[ipk]), xytext=(Ds_all[ipk] * 1.85, dls_all[ipk] - 0.022),
                fontsize=7.8, color=C_BLUE, arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.95))
    ax.fill_between(Ds_all, 0, dls_all, where=(dls_all >= 0), color=C_AMBER, alpha=0.09, interpolate=True)
    ax.fill_between(Ds_all, 0, dls_all, where=(dls_all <= 0), color=C_TEAL, alpha=0.09, interpolate=True)
    ax.text(0.013, 0.026, r"$R_A > R_B$ (Ohmic / boundary-layer)", color=C_AMBER, fontsize=7.9, fontweight="bold")
    ax.text(1.15, -0.048, r"$R_A < R_B$ (Viscous-dominated)", color=C_TEAL, fontsize=7.9, fontweight="bold")
    ax.set_xlabel(r"Dimensionless Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"Contrast $\Delta = 100(R_A/R_B - 1)$ (%)")
    ax.set_title(r"(a) Non-monotonic Ohmic-to-viscous crossover ($\lambda_b = 0$, $w_M = 0.675W$)", fontsize=9.1)
    ax.set_xlim(0.009, 6.0)
    ax.set_ylim(-0.122, 0.20)
    ax.legend(loc="upper right", frameon=True, edgecolor="#D5D8DC", fontsize=7.2)
    ax.grid(True, which="both", alpha=0.14, lw=0.4)

    # (b) Exact variance decomposition
    ax = fig.add_subplot(gs[1, 0])
    ax.plot(Dv, dR_var_u, "s-", color=C_AMBER, ms=4.0, label=r"$\Delta R_{\mathrm{var},u}$ (axial variance)")
    ax.plot(Dv, dR_trans_v, "^--", color=C_PURPLE, ms=4.0, label=r"$\Delta R_{\mathrm{trans},v}$ (transverse $v^2$)")
    ax.plot(Dv, dR_visc, "d-", color=C_TEAL, ms=4.0, label=r"$\Delta R_{\mathrm{visc}}$ (viscous shear)")
    ax.plot(Dv, dR_tot, "o-", color=C_INK, lw=1.7, ms=4.0, label=r"$\Delta R_{\mathrm{tot}}$ ($\Delta R_{\mathrm{1D}}\equiv 0$)")
    ax.axhline(0.0, color=C_SLATE, lw=0.7, ls="--")
    ax.axvline(ds_ext, color=C_VERM, lw=0.9, ls="--", alpha=0.8)
    ax.set_xlabel(r"Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"$R_A - R_B$")
    ax.set_title(r"(b) Exact variance & viscous split", fontsize=9.0)
    ax.set_xlim(-0.015, 0.78)
    ax.legend(loc="lower left", frameon=True, edgecolor="#D5D8DC", fontsize=6.6)
    ax.minorticks_on()
    ax.grid(True, alpha=0.16, lw=0.45)

    # (c) Module-grouped dissipation redistribution
    ax = fig.add_subplot(gs[1, 1])
    cl48 = [r for r in res["convergence"]["clustered"] if r["n"] == 48][0]
    sA, sB = cl48["seg_A"], cl48["seg_B"]
    labels = ["2×S", "2×M", "2×Str", "Leads", "Net"]
    diffs = [
        (sA[3] + sA[4]) - (sB[1] + sB[3]),
        (sA[1] + sA[6]) - (sB[2] + sB[4]),
        (sA[2] + sA[5]) - (sB[5] + sB[6]),
        (sA[0] + sA[7]) - (sB[0] + sB[7]),
        sum(sA) - sum(sB),
    ]
    bar_colors = [C_AMBER if v > 0 else C_TEAL for v in diffs[:-1]] + [C_BLUE]
    x_pos = np.arange(len(labels))
    bars = ax.bar(x_pos, diffs, color=bar_colors, width=0.56, edgecolor=C_INK, lw=0.65)
    ax.axhline(0.0, color=C_INK, lw=0.75)
    for b, v in zip(bars, diffs):
        va = "bottom" if v >= 0 else "top"
        off = 0.28 if v >= 0 else -0.28
        ax.text(b.get_x() + b.get_width() / 2, v + off, f"{v:+.2f}", ha="center", va=va, fontsize=7.4, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel(r"$P_A - P_B$ ($D=\infty$)")
    ax.set_title(r"(c) Module spillover ($48\times 28$)", fontsize=9.0)
    ax.set_ylim(-8.6, 11.4)
    ax.minorticks_on()
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.grid(True, axis="y", alpha=0.16, lw=0.45)

    _save(fig, "prb_fig4_mechanism")


def make_fig5(res: dict, ext: dict, chk: dict):
    sw = ext["slip_windows"]
    wb = res.get("window_bounds", {})
    lam_c = chk["lambda_c"]
    lam_star = chk["lambda_star"]
    w_ohm = chk["w_ohm"]
    demos = chk["type2_demos"]
    mp = chk["map"]

    fig = plt.figure(figsize=(7.0, 5.45), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig)

    # (a) 2D phase map Delta(D, lambda_b) at w_M = 0.675W
    ax = fig.add_subplot(gs[0, 0])
    D_vals = np.array([6.0 if d == "inf" else float(d) for d in mp["D"]])
    L_vals = np.array([2e-3 if l == 0 else (3.0 if l == "inf" else float(l)) for l in mp["lambda_b"]])
    Z = np.array(mp["delta"])
    norm = mcolors.TwoSlopeNorm(vmin=-0.12, vcenter=0.0, vmax=2.9)
    pcm = ax.pcolormesh(D_vals, L_vals, Z, cmap="RdBu_r", norm=norm, shading="gouraud", rasterized=True)
    ax.contour(D_vals, L_vals, Z, levels=[0.0], colors=C_INK, linewidths=1.55)
    ax.text(0.46, 0.019, r"$\Delta = 0$", color=C_INK, fontsize=7.5, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.78))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.text(1.5, 3.3e-3, r"$\Delta < 0$", color="white", fontsize=8.0, fontweight="bold")
    ax.text(0.18, 0.25, r"$\Delta > 0$", color=C_INK, fontsize=8.2, fontweight="bold")
    cb = fig.colorbar(pcm, ax=ax, pad=0.02)
    cb.set_label(r"$\Delta$ (%)", fontsize=8.2)
    cb.ax.tick_params(labelsize=7.4, direction="in")
    ax.set_xlabel(r"Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"Slip length $\lambda_b = \ell_b / W$")
    ax.set_title(r"(a) Phase map $\Delta(D, \lambda_b)$ at $w_M = 0.675W$", fontsize=8.9)

    # (b) Window shift & Type-I -> Type-II polarity inversion with lambda_b
    ax = fig.add_subplot(gs[0, 1])
    sw_pts = [(3e-3 if r["lambda_b"] == 0 else (3.0 if r["lambda_b"] is None else r["lambda_b"]), r["w_min_visc"])
              for r in sw if r["w_min_visc"] is not None]
    lb_arr = np.array([p[0] for p in sw_pts])
    wm_arr = np.array([p[1] for p in sw_pts])
    ax.semilogx(lb_arr, wm_arr, "D-", color=C_BLUE, lw=1.6, ms=4.5, label=r"$w_M^{\mathrm{visc}}(\lambda_b)$ ($\Delta_\infty=0$)")
    ax.axhline(w_ohm, color=C_AMBER, lw=1.35, ls="--", label=f"$w_M^{{\\mathrm{{ohm}}}} = {w_ohm:.4f}$ ($\\Delta_0=0$)")
    ax.fill_between(lb_arr, wm_arr, w_ohm, where=(wm_arr <= w_ohm), color=C_TEAL, alpha=0.16, interpolate=True)
    ax.fill_between(lb_arr, w_ohm, wm_arr, where=(wm_arr >= w_ohm), color=C_VERM, alpha=0.15, interpolate=True)
    ax.scatter([lam_star], [w_ohm], s=48, color=C_INK, zorder=6)
    ax.annotate(f"$\\lambda_b^* = {lam_star:.3f}$", xy=(lam_star, w_ohm), xytext=(lam_star * 0.14, w_ohm + 0.022),
                fontsize=7.6, fontweight="bold", color=C_INK, arrowprops=dict(arrowstyle="->", color=C_INK, lw=0.95))
    ax.text(5.2e-3, 0.684, "Type-I\n($+\\to -$)", color=C_TEAL, fontsize=7.6, fontweight="bold")
    ax.text(0.36, 0.716, "Type-II\n($-\\to +$)", color=C_VERM, fontsize=7.6, fontweight="bold")
    ax.set_xlabel(r"Dimensionless slip length $\lambda_b = \ell_b / W$")
    ax.set_ylabel(r"Critical neck width $w_M / W$")
    ax.set_title(r"(b) Slip-induced polarity switch", fontsize=8.9)
    ax.set_xlim(2.5e-3, 3.5)
    ax.set_ylim(0.665, 0.762)
    ax.legend(loc="lower right", frameon=True, edgecolor="#D5D8DC", fontsize=6.7)
    ax.grid(True, which="both", alpha=0.14, lw=0.4)

    # (c) Direct demonstration of Type-I vs Type-II sign-reversal curves Delta(D)!
    ax = fig.add_subplot(gs[1, 0])
    fin_ref = res["D_sweep"][1:-1]
    ax.semilogx([r["D"] for r in fin_ref], [r["delta"] for r in fin_ref], "o-", color=C_TEAL, ms=3.8,
                label=r"Type-I ($\lambda_b=0, w_M=0.675$)")
    colors_t2 = [C_VERM, C_PURPLE]
    markers_t2 = ["s-", "^--"]
    for dm, col, mk in zip(demos, colors_t2, markers_t2):
        Ds_d = [float(d) for d, v in zip(dm["D"], dm["delta"]) if d not in (0.0, "inf")]
        vs_d = [v for d, v in zip(dm["D"], dm["delta"]) if d not in (0.0, "inf")]
        lb_lbl = r"\infty" if dm["lambda_b"] == "inf" else f"{dm['lambda_b']}"
        ax.semilogx(Ds_d, vs_d, mk, color=col, ms=3.8,
                    label=f"Type-II ($\\lambda_b={lb_lbl}, w_M={dm['mid']}$)")
        # Mark D=0 Ohmic negative start with open symbol at left edge
        ax.axhline(dm["delta"][0], color=col, lw=0.75, ls=":", alpha=0.7)
    ax.axhline(0.0, color=C_INK, lw=0.8, ls="--")
    ax.set_xlabel(r"Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"Contrast $\Delta(D)$ (%)")
    ax.set_title(r"(c) Direct Type-I ($+\to -$) vs. Type-II ($-\to +$) curves", fontsize=8.8)
    ax.set_xlim(0.035, 6.0)
    ax.legend(loc="upper left", frameon=True, edgecolor="#D5D8DC", fontsize=6.6)
    ax.grid(True, which="both", alpha=0.14, lw=0.4)

    # (d) Wide w_M sweep comparing Ohmic, no-slip viscous, and specular viscous
    ax = fig.add_subplot(gs[1, 1])
    ms = res["mid_sweep"]
    mids = np.array([r["mid"] for r in ms])
    w_min = wb.get("w_min_visc", 0.6701)
    ax.axvspan(w_min, w_ohm, color=C_TEAL, alpha=0.16, label=r"Type-I window ($\lambda_b=0$)")
    ax.axvspan(w_ohm, 0.7549, color=C_VERM, alpha=0.14, label=r"Type-II window ($\lambda_b=\infty$)")
    ax.plot(mids, [r["delta_0"] for r in ms], "o--", color=C_AMBER, ms=4.2, label=r"Ohmic ($D=0$)")
    ax.plot(mids, [r["delta_inf"] for r in ms], "s-", color=C_TEAL, ms=4.2, label=r"Viscous ($\lambda_b=0$)")
    # Add specular endpoints & zero point (0.50, 0.7549, 0.85) + 0.675
    spec_x = np.array([0.50, 0.675, 0.7549, 0.85])
    sw_dict = {r["lambda_b"]: r for r in sw}
    spec_y = np.array([
        sw_dict[None]["delta_inf_050"],
        ext["slip_sweep"][-1]["delta_inf"],
        0.0,
        sw_dict[None]["delta_inf_085"],
    ])
    ax.plot(spec_x, spec_y, "D-.", color=C_VERM, ms=4.2, label=r"Viscous ($\lambda_b=\infty$)")
    ax.axhline(0.0, color=C_INK, lw=0.75, ls=":")
    ax.set_xlabel(r"Medium constriction width $w_M / W$")
    ax.set_ylabel(r"Contrast $\Delta$ (%)")
    ax.set_title(r"(d) Contrast vs. $w_M$ across regimes", fontsize=8.9)
    ax.legend(loc="upper right", frameon=True, edgecolor="#D5D8DC", fontsize=6.4)
    ax.minorticks_on()
    ax.grid(True, alpha=0.16, lw=0.45)

    _save(fig, "prb_fig5_slip_phase")


def make_fig6(ext: dict):
    rows = ext["permutations_48"]
    summ = ext["permutation_summary"]
    fits = summ["pairwise_fits"]

    seqs = [r["seq"] for r in rows]
    R0 = np.array([r["R_0"] for r in rows])
    Rinf = np.array([r["R_inf"] for r in rows])
    Rfs = np.array([r["R_inf_freeslip"] for r in rows])
    nSS = np.array([r["pairs"]["SS"] for r in rows])

    dR0 = 100.0 * (R0 / R0.mean() - 1.0)
    dRinf = 100.0 * (Rinf / Rinf.mean() - 1.0)
    dRfs = 100.0 * (Rfs / Rfs.mean() - 1.0)

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.4), layout="constrained")

    # (a) Ohmic vs No-slip viscous
    ax = axes[0, 0]
    for val, col, mk, lbl in [(0, C_BLUE, "o", r"$n_{SS}=0$ (32 configs)"),
                              (1, C_AMBER, "s", r"$n_{SS}=1$ (16 configs)")]:
        m = nSS == val
        ax.scatter(dR0[m], dRinf[m], c=col, marker=mk, s=26, alpha=0.88, edgecolors=C_INK, lw=0.4, label=lbl)
    iA, iB = seqs.index("M_SS_M"), seqs.index("SMSM__")
    ax.scatter([dR0[iA]], [dRinf[iA]], s=78, facecolors="none", edgecolors=C_VERM, lw=1.6, zorder=7)
    ax.scatter([dR0[iB]], [dRinf[iB]], s=78, facecolors="none", edgecolors=C_TEAL, lw=1.6, zorder=7)
    ax.annotate("A", xy=(dR0[iA], dRinf[iA]), xytext=(dR0[iA] + 0.14, dRinf[iA] - 0.62),
                fontsize=8.0, fontweight="bold", color=C_VERM, arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.95))
    ax.annotate("B", xy=(dR0[iB], dRinf[iB]), xytext=(dR0[iB] - 0.30, dRinf[iB] + 0.55),
                fontsize=8.0, fontweight="bold", color=C_TEAL, arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.95))
    ax.axhline(0, color=C_SLATE, lw=0.6, ls=":")
    ax.axvline(0, color=C_SLATE, lw=0.6, ls=":")
    ax.text(0.04, 0.95, f"Spearman $\\rho = {summ['spearman_0_inf']:+.3f}$\n50/1128 reversals (4.4%)",
            transform=ax.transAxes, fontsize=7.0, va="top",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D5D8DC", alpha=0.94))
    ax.set_xlabel(r"Ohmic deviation $100(R/\bar{R}-1)$ (%)")
    ax.set_ylabel(r"No-slip viscous deviation (%)")
    ax.set_title(r"(a) 48-state spectrum: Ohmic vs. viscous", fontsize=8.9)
    ax.legend(loc="lower right", frameon=True, edgecolor="#D5D8DC", fontsize=6.8)
    ax.minorticks_on()
    ax.grid(True, alpha=0.15, lw=0.4)

    # (b) No-slip vs Specular viscous
    ax = axes[0, 1]
    for val, col, mk, lbl in [(0, C_BLUE, "o", r"$n_{SS}=0$"), (1, C_AMBER, "s", r"$n_{SS}=1$")]:
        m = nSS == val
        ax.scatter(dRinf[m], dRfs[m], c=col, marker=mk, s=26, alpha=0.88, edgecolors=C_INK, lw=0.4, label=lbl)
    ax.scatter([dRinf[iA]], [dRfs[iA]], s=78, facecolors="none", edgecolors=C_VERM, lw=1.6, zorder=7)
    ax.scatter([dRinf[iB]], [dRfs[iB]], s=78, facecolors="none", edgecolors=C_TEAL, lw=1.6, zorder=7)
    ax.annotate("A", xy=(dRinf[iA], dRfs[iA]), xytext=(dRinf[iA] + 0.45, dRfs[iA] + 0.55),
                fontsize=8.0, fontweight="bold", color=C_VERM, arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.95))
    ax.annotate("B", xy=(dRinf[iB], dRfs[iB]), xytext=(dRinf[iB] + 0.45, dRfs[iB] - 1.05),
                fontsize=8.0, fontweight="bold", color=C_TEAL, arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.95))
    ax.axhline(0, color=C_SLATE, lw=0.6, ls=":")
    ax.axvline(0, color=C_SLATE, lw=0.6, ls=":")
    ax.text(0.04, 0.95, f"Spearman $\\rho = {summ['spearman_ns_fs']:+.3f}$\n36/1128 reversals (3.2%)",
            transform=ax.transAxes, fontsize=7.0, va="top",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D5D8DC", alpha=0.94))
    ax.set_xlabel(r"No-slip viscous deviation (%)")
    ax.set_ylabel(r"Specular viscous deviation (%)")
    ax.set_title(r"(b) Slip inversion ($\lambda_b=0$ vs. $\infty$)", fontsize=8.9)
    ax.legend(loc="lower right", frameon=True, edgecolor="#D5D8DC", fontsize=6.8)
    ax.minorticks_on()
    ax.grid(True, alpha=0.15, lw=0.4)

    # (c) Nearest-neighbor parity plot across all 3 regimes
    ax = axes[1, 0]
    indep_keys = ["SS", "SM", "MM", "SL", "ML"]
    X_ind = np.column_stack([np.ones(len(seqs))] + [[r["pairs"][k] for r in rows] for k in indep_keys])
    for rkey, arr, col, mk, lbl in [
        ("D=inf_freeslip", Rfs, C_TEAL, "d", f"Specular ($R^2={fits['D=inf_freeslip']['r2']:.4f}$)"),
        ("D=inf", Rinf, C_BLUE, "o", f"No-slip ($R^2={fits['D=inf']['r2']:.4f}$)"),
        ("D=0", R0, C_AMBER, "^", f"Ohmic ($R^2={fits['D=0']['r2']:.4f}$)"),
    ]:
        coef = np.array([fits[rkey]["indep_intercept"]] + [fits[rkey]["indep_couplings"][k] for k in indep_keys])
        pred = 100.0 * ((X_ind @ coef) / arr.mean() - 1.0)
        exact_dev = 100.0 * (arr / arr.mean() - 1.0)
        ax.scatter(exact_dev, pred, color=col, marker=mk, s=22, alpha=0.85, edgecolors=C_INK, lw=0.3, label=lbl)
    lim = 6.9
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.85, alpha=0.7)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(r"Exact FEM deviation (%)")
    ax.set_ylabel(r"5-parameter NN model (%)")
    ax.set_title(r"(c) Pairwise Hamiltonian accuracy", fontsize=8.9)
    ax.legend(loc="upper left", frameon=True, edgecolor="#D5D8DC", fontsize=6.7)
    ax.minorticks_on()
    ax.grid(True, alpha=0.15, lw=0.4)

    # (d) Coupling constants & R = J_SS / J_SM ratio
    ax = axes[1, 1]
    x_pos = np.arange(len(indep_keys))
    w_bar = 0.25
    for k_idx, (rkey, rmean, col, lbl) in enumerate([
        ("D=0", R0.mean(), C_AMBER, r"Ohmic ($\mathcal{R}=2.74$)"),
        ("D=inf", Rinf.mean(), C_BLUE, r"No-slip ($\mathcal{R}=3.14$)"),
        ("D=inf_freeslip", Rfs.mean(), C_TEAL, r"Specular ($\mathcal{R}=2.21$)"),
    ]):
        vals = [100.0 * fits[rkey]["indep_couplings"][pk] / rmean for pk in indep_keys]
        ax.bar(x_pos + (k_idx - 1) * w_bar, vals, width=w_bar, color=col, edgecolor=C_INK, lw=0.5, label=lbl)
    ax.axhline(0.0, color=C_INK, lw=0.75)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"$J_{{\\mathrm{{{k}}}}}$" for k in indep_keys], fontsize=8.6)
    ax.set_ylabel(r"$100\,J_{\alpha\beta} / \bar{R}$ (%)")
    ax.set_title(r"(d) Nearest-neighbor couplings ($\mathcal{R}=J_{SS}/J_{SM}$)", fontsize=8.8)
    ax.legend(loc="lower right", frameon=True, edgecolor="#D5D8DC", fontsize=6.6)
    ax.minorticks_on()
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.grid(True, axis="y", alpha=0.15, lw=0.4)

    _save(fig, "prb_fig6_permutations")


def main():
    with (DATA / "study_results.json").open(encoding="utf-8") as f:
        res = json.load(f)
    with (DATA / "pre_extensions.json").open(encoding="utf-8") as f:
        ext = json.load(f)
    with (DATA / "prb_checks.json").open(encoding="utf-8") as f:
        chk = json.load(f)
    make_fig1()
    make_fig2(res)
    make_fig3()
    make_fig4(res, ext, chk)
    make_fig5(res, ext, chk)
    make_fig6(ext)
    print("Generated all 6 PRB figures (PDF + PNG) in", OUT)


if __name__ == "__main__":
    main()
