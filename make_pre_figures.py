"""Generate upgraded PRE publication figures (Fig. 4, Fig. 5, Fig. 6) combining
study_results.json and pre_extensions.json.
"""
from __future__ import annotations

import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.3,
    "axes.labelsize": 9.8,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "legend.fontsize": 8.0,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.6,
    "lines.markersize": 5.2,
    "savefig.dpi": 300,
    "mathtext.fontset": "stix",
})

C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_RED = "#AA2222"
C_DARK = "#222222"
C_GRAY = "#777777"


def make_fig4_variance(res: dict, ext: dict):
    """Fig. 4: Full D-sweep, exact Ohmic variance decomposition, and segment breakdown."""
    sweep = res["D_sweep"]
    ohmic = sweep[0]
    visc = sweep[-1]
    fin = sweep[1:-1]
    Ds = np.array([r["D"] for r in fin])
    deltas = np.array([r["delta"] for r in fin])
    ds_ext = res["dstar_extrap"]["value"]

    vd = [r for r in ext["variance_decomposition"] if r["D"] is not None and r["D"] > 0 and r["D"] <= 0.80]
    vd0 = ext["variance_decomposition"][0]
    Dv = np.array([r["D"] for r in vd])
    dR_var_u = np.array([r["dR_var_u"] for r in vd])
    dR_trans_v = np.array([r["dR_trans_v"] for r in vd])
    dR_drag = np.array([r["dR_drag"] for r in vd])
    dR_visc = np.array([r["dR_visc"] for r in vd])
    dR_tot = dR_drag + dR_visc

    fig = plt.figure(figsize=(11.2, 7.3), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.0])

    # (a) Full non-monotonic contrast curve
    ax = fig.add_subplot(gs[0, :])
    ax.semilogx(Ds, deltas, "o-", color=C_BLUE, lw=1.9, ms=5, label=r"Stokes–Brinkman ($36\times 22$ clustered, $\lambda_b=0$)")
    ax.axhline(0.0, color=C_DARK, lw=0.9, ls="--")
    ax.axhline(ohmic["delta"], color=C_ORANGE, lw=1.1, ls=":", label=f"Exact Ohmic limit $D=0$: $\\Delta = {ohmic['delta']:+.4f}\\%$")
    ax.axhline(visc["delta"], color=C_GREEN, lw=1.1, ls="-.", label=f"Pure viscous limit $D\\to\\infty$: $\\Delta = {visc['delta']:+.4f}\\%$")
    ax.axvline(ds_ext, color=C_RED, lw=1.1, ls="--", alpha=0.8)
    ax.scatter([ds_ext], [0.0], s=60, color=C_RED, zorder=6)
    ax.annotate(f"Crossover $D^*_\\infty = {ds_ext:.4f}$", xy=(ds_ext, 0.0),
                xytext=(ds_ext * 1.48, 0.042), fontsize=9, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.2))
    ipk = int(np.argmax(deltas))
    ax.annotate(f"No-slip boundary-layer peak\n$D \\approx {Ds[ipk]:.2f},\\ \\Delta = {deltas[ipk]:+.3f}\\%$",
                xy=(Ds[ipk], deltas[ipk]), xytext=(Ds[ipk] * 1.9, deltas[ipk] - 0.015),
                fontsize=8.5, color=C_BLUE,
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.1))
    ax.fill_between(Ds, 0, deltas, where=(deltas >= 0), color=C_ORANGE, alpha=0.10, interpolate=True)
    ax.fill_between(Ds, 0, deltas, where=(deltas <= 0), color=C_GREEN, alpha=0.10, interpolate=True)
    ax.text(0.052, 0.025, r"$R_A > R_B$ (Ohmic / boundary-layer dominated)", color=C_ORANGE, fontsize=8.6, fontweight="bold")
    ax.text(1.25, -0.045, r"$R_A < R_B$ (Viscous-dominated)", color=C_GREEN, fontsize=8.6, fontweight="bold")
    ax.set_xlabel(r"Dimensionless Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"Relative contrast $\Delta = 100(R_A/R_B - 1)$ (%)")
    ax.set_title(r"(a) Non-monotonic Ohmic-to-viscous contrast curve $\Delta(D)$ ($\lambda_b = 0$, $w_M = 0.675W$)")
    ax.set_xlim(0.035, 6.0)
    ax.set_ylim(-0.12, 0.198)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.1)
    ax.grid(True, which="both", alpha=0.22)

    # (b) Exact variance decomposition of Ohmic drag + viscous saving
    ax = fig.add_subplot(gs[1, 0])
    ax.plot(Dv, dR_var_u, "s-", color=C_ORANGE, label=r"$\Delta R_{\mathrm{var},u} = \Delta\!\int(u - I/2h)^2 dA$")
    ax.plot(Dv, dR_trans_v, "^--", color=C_PURPLE, label=r"$\Delta R_{\mathrm{trans},v} = \Delta\!\int v^2 dA$")
    ax.plot(Dv, dR_visc, "d-", color=C_GREEN, label=r"$\Delta R_{\mathrm{visc}} = D^2 \Delta\!\int|\nabla\mathbf{j}|^2 dA$")
    ax.plot(Dv, dR_tot, "o-", color=C_DARK, lw=2.0, label=r"$\Delta R_{\mathrm{tot}}$ ($\Delta R_{\mathrm{1D}} \equiv 0$)")
    # Mark D=0 exact values on y-axis
    ax.scatter([0.0], [vd0["dR_var_u"]], color=C_ORANGE, marker="s", s=38, zorder=5)
    ax.scatter([0.0], [vd0["dR_trans_v"]], color=C_PURPLE, marker="^", s=38, zorder=5)
    ax.axhline(0.0, color=C_GRAY, lw=0.8, ls="--")
    ax.axvline(ds_ext, color=C_RED, lw=1.0, ls="--", alpha=0.75)
    ax.set_xlabel(r"Dimensionless Gurzhi length $D = D_\nu / W$")
    ax.set_ylabel(r"Resistance difference $R_A - R_B$")
    ax.set_title(r"(b) Exact variance decomposition ($\Delta R_{\mathrm{drag}} = \Delta R_{\mathrm{var},u} + \Delta R_{\mathrm{trans},v}$)")
    ax.set_xlim(-0.02, 0.78)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.6)
    ax.grid(True, alpha=0.25)

    # (c) Inter-module dissipation redistribution (48x28)
    ax = fig.add_subplot(gs[1, 1])
    cl48 = [r for r in res["convergence"]["clustered"] if r["n"] == 48][0]
    sA, sB = cl48["seg_A"], cl48["seg_B"]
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


def make_fig5_slip_and_window(res: dict, ext: dict):
    """Fig. 5: Navier slip robustness (lambda_b) + (w_M, D) and (w_M, lambda_b) phase diagrams."""
    sl = ext["slip_sweep"]
    sw = ext["slip_windows"]
    ms = res["mid_sweep"]
    mw = res.get("mid_window", [])
    wb = res.get("window_bounds", {})
    fab = res["fabrication_sensitivity"]

    fig = plt.figure(figsize=(11.4, 7.2), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig)

    # (a) Delta vs Navier slip length lambda_b at w_M = 0.675
    ax = fig.add_subplot(gs[0, 0])
    sl_fin = [r for r in sl if r["lambda_b"] is not None and r["lambda_b"] > 0]
    sl_0 = sl[0]
    sl_inf = sl[-1]
    lbs = np.array([r["lambda_b"] for r in sl_fin])
    dl_inf = np.array([r["delta_inf"] for r in sl_fin])
    dl_008 = np.array([r["delta_008"] for r in sl_fin])
    dl_038 = np.array([r["delta_0384"] for r in sl_fin])

    ax.semilogx(lbs, dl_inf, "s-", color=C_GREEN, lw=1.9, label=r"Pure viscous ($D=\infty$)")
    ax.semilogx(lbs, dl_038, "o-", color=C_BLUE, lw=1.6, label=r"Crossover ($D=0.384$)")
    ax.semilogx(lbs, dl_008, "^--", color=C_ORANGE, lw=1.5, label=r"Boundary-layer ($D=0.08$)")
    ax.axhline(0.0, color=C_DARK, lw=0.9, ls=":")
    ax.axhline(sl_inf["delta_inf"], color=C_GREEN, lw=0.9, ls="-.", alpha=0.75,
               label=f"Specular limit $\\lambda_b\\to\\infty$ ($D=\\infty$): {sl_inf['delta_inf']:+.2f}%")
    ax.scatter([0.003], [sl_0["delta_inf"]], marker="s", s=45, color=C_GREEN, zorder=5)
    ax.annotate(f"No-slip ($\\lambda_b=0$): {sl_0['delta_inf']:+.2f}%",
                xy=(0.005, sl_0["delta_inf"]), xytext=(0.015, -0.42), fontsize=7.8, color=C_GREEN,
                arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.0))
    ax.set_xlabel(r"Dimensionless Navier slip length $\lambda_b = \ell_b / W$")
    ax.set_ylabel(r"Relative contrast $\Delta = 100(R_A/R_B - 1)$ (%)")
    ax.set_title(r"(a) Slip-length sensitivity of $\Delta$ at $w_M = 0.675W$")
    ax.set_xlim(0.0025, 8.0)
    ax.set_ylim(-0.55, 3.15)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.5)
    ax.grid(True, which="both", alpha=0.22)

    # (b) Critical w_M where Delta(inf)=0 vs slip length lambda_b (shifting of reversal window!)
    ax = fig.add_subplot(gs[0, 1])
    sw_fin = [r for r in sw if r["lambda_b"] is not None and r["lambda_b"] > 0 and r["w_min_visc"] is not None]
    w_ohm = wb.get("w_max_ohmic", 0.7020)
    sw_0 = sw[0]["w_min_visc"]
    sw_inf = sw[-1]["w_min_visc"]
    if sw_fin:
        lb_w = np.array([r["lambda_b"] for r in sw_fin])
        wm_w = np.array([r["w_min_visc"] for r in sw_fin])
        ax.semilogx(lb_w, wm_w, "D-", color=C_BLUE, lw=1.9, label=r"Viscous zero boundary $w_M^{\mathrm{visc}}(\lambda_b)$ ($\Delta_\infty=0$)")
    ax.axhline(w_ohm, color=C_ORANGE, lw=1.5, ls="--", label=f"Ohmic zero boundary $w_M^{{\\mathrm{{ohm}}}} = {w_ohm:.4f}$ ($\\Delta_0=0$)")
    if sw_inf is not None:
        ax.axhline(sw_inf, color=C_GREEN, lw=1.0, ls=":", label=f"Specular limit $w_M^{{\\mathrm{{visc}}}}(\\infty) = {sw_inf:.4f}$")
    ax.axhline(0.675, color=C_RED, lw=1.0, ls="-.", alpha=0.8, label=r"Ref. geometry $w_M = 0.675$")
    ax.set_xlabel(r"Dimensionless Navier slip length $\lambda_b = \ell_b / W$")
    ax.set_ylabel(r"Critical medium-neck width $w_M / W$")
    ax.set_title(r"(b) Shift & inversion of sign-reversal window with $\lambda_b$")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.5)
    ax.grid(True, which="both", alpha=0.22)

    # (c) Full mid sweep (Ohmic, no-slip viscous, specular viscous)
    ax = fig.add_subplot(gs[1, 0])
    mids = np.array([r["mid"] for r in ms])
    dl0 = np.array([r["delta_0"] for r in ms])
    dl12 = np.array([r["delta_012"] for r in ms])
    dlinf_m = np.array([r["delta_inf"] for r in ms])
    w_min = wb.get("w_min_visc", 0.6701)
    ax.axvspan(w_min, w_ohm, color="#ffd966", alpha=0.35, label=f"No-slip reversal window\n$w_M \\in [{w_min:.3f}, {w_ohm:.3f}]$")
    ax.plot(mids, dl0, "o--", color=C_ORANGE, label=r"Ohmic limit ($D=0$)")
    ax.plot(mids, dl12, "^-", color=C_PURPLE, label=r"Boundary-layer ($D=0.12$, $\lambda_b=0$)")
    ax.plot(mids, dlinf_m, "s-", color=C_GREEN, label=r"Pure viscous ($D=\infty$, $\lambda_b=0$)")
    ax.axhline(0.0, color=C_DARK, lw=0.8, ls=":")
    ax.axvline(0.675, color=C_RED, lw=0.9, ls="--", alpha=0.8)
    ax.set_xlabel(r"Medium constriction width $w_M / W$")
    ax.set_ylabel(r"Relative contrast $\Delta$ (%)")
    ax.set_title(r"(c) Ordering contrast vs. $w_M$ ($\lambda_b = 0$)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.5)
    ax.grid(True, alpha=0.25)

    # (d) Zoomed (w_M, D) phase diagram at lambda_b = 0
    ax = fig.add_subplot(gs[1, 1])
    w_pts = [r["mid"] for r in mw if r["D_star"] is not None]
    d_pts = [r["D_star"] for r in mw if r["D_star"] is not None]
    if w_pts:
        w_arr = np.array(w_pts)
        d_arr = np.array(d_pts)
        ax.semilogy(w_arr, d_arr, "D-", color=C_BLUE, lw=1.9, ms=5.5, label=r"Zero-crossing $D^*(w_M)$ ($\lambda_b=0$)")
        ax.fill_between(w_arr, 0.03, d_arr, color=C_ORANGE, alpha=0.12)
        ax.fill_between(w_arr, d_arr, 3.5, color=C_GREEN, alpha=0.12)
        ax.text(0.688, 0.068, r"$\Delta > 0$ ($R_A > R_B$)", color=C_ORANGE, fontsize=8.5, fontweight="bold")
        ax.text(0.682, 0.72, r"$\Delta < 0$ ($R_A < R_B$)", color=C_GREEN, fontsize=8.5, fontweight="bold")
    ax.axvline(w_min, color=C_GREEN, lw=1.0, ls=":", label=f"$\\Delta(\\infty)=0$: $w_M={w_min:.4f}$")
    ax.axvline(w_ohm, color=C_ORANGE, lw=1.0, ls=":", label=f"$\\Delta(0)=0$: $w_M={w_ohm:.4f}$")
    ax.scatter([0.675], [0.3847], s=60, color=C_RED, zorder=6, label=r"Ref. ($w_M=0.675, D^*=0.384$)")
    ax.set_xlabel(r"Medium constriction width $w_M / W$")
    ax.set_ylabel(r"Crossover Gurzhi length $D^* = D_\nu^* / W$")
    ax.set_title(r"(d) No-slip phase diagram inside the reversal window")
    ax.set_xlim(0.666, 0.706)
    ax.set_ylim(0.05, 3.0)
    ax.grid(True, which="both", alpha=0.22)
    s_oh = abs(fab["ohmic"]["dlnR_dlnwS"])
    s_vi = abs(fab["viscous"]["dlnR_dlnwS"])
    txt = f"$|\\partial\\ln R/\\partial\\ln w_S|$: Ohmic {s_oh:.2f}, Viscous {s_vi:.2f}\n0.1% $\\Delta$ $\\equiv$ $\\delta w_S/w_S \\approx {0.10/s_vi:.3f}\\%$"
    ax.text(0.97, 0.96, txt, transform=ax.transAxes, fontsize=7.3, va="top", ha="right",
            bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#cccccc", alpha=0.95))
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.1)

    fig.savefig(FIGS / "fig5_parametric_mid.png")
    plt.close(fig)


def make_fig6_permutations(ext: dict):
    """Fig. 6: Exhaustive 48-permutation census, rank reordering, and pairwise NN coupling model."""
    rows = ext["permutations_48"]
    summ = ext["permutation_summary"]
    fits = summ["pairwise_fits"]

    seqs = [r["seq"] for r in rows]
    R0 = np.array([r["R_0"] for r in rows])
    Rinf = np.array([r["R_inf"] for r in rows])
    Rfs = np.array([r["R_inf_freeslip"] for r in rows])
    nSS = np.array([r["pairs"]["SS"] for r in rows])
    nSM = np.array([r["pairs"]["SM"] for r in rows])

    # Express relative to mean (%) for crystal clear visual comparison
    dR0 = 100.0 * (R0 / R0.mean() - 1.0)
    dRinf = 100.0 * (Rinf / Rinf.mean() - 1.0)
    dRfs = 100.0 * (Rfs / Rfs.mean() - 1.0)

    fig = plt.figure(figsize=(11.2, 7.2), layout="constrained")
    gs = gridspec.GridSpec(2, 2, figure=fig)

    # (a) 48 permutations: Viscous no-slip vs Ohmic resistance deviation (%)
    ax = fig.add_subplot(gs[0, 0])
    for val, col, mk, lbl in [(0, C_BLUE, "o", r"Separated $S$ ($n_{SS}=0$, 32 configs)"),
                              (1, C_ORANGE, "s", r"Adjacent $S\text{–}S$ ($n_{SS}=1$, 16 configs)")]:
        m = nSS == val
        ax.scatter(dR0[m], dRinf[m], c=col, marker=mk, s=42, alpha=0.88, edgecolors="#222222", lw=0.5, label=lbl)
    # Highlight A and B
    iA = seqs.index("M_SS_M")
    iB = seqs.index("SMSM__")
    ax.scatter([dR0[iA]], [dRinf[iA]], s=110, facecolors="none", edgecolors=C_RED, lw=2.0, zorder=7)
    ax.scatter([dR0[iB]], [dRinf[iB]], s=110, facecolors="none", edgecolors=C_GREEN, lw=2.0, zorder=7)
    ax.annotate("A (M_SS_M)", xy=(dR0[iA], dRinf[iA]), xytext=(dR0[iA] + 0.14, dRinf[iA] - 0.55),
                fontsize=8.2, fontweight="bold", color=C_RED, arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1))
    ax.annotate("B (SMSM__)", xy=(dR0[iB], dRinf[iB]), xytext=(dR0[iB] - 0.48, dRinf[iB] + 0.50),
                fontsize=8.2, fontweight="bold", color=C_GREEN, arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.1))
    ax.axhline(0, color=C_GRAY, lw=0.7, ls=":")
    ax.axvline(0, color=C_GRAY, lw=0.7, ls=":")
    rev_pct = 100.0 * summ["n_rev_0_inf"] / summ["n_pairs"]
    ax.text(0.03, 0.96,
            f"Spearman $\\rho = {summ['spearman_0_inf']:+.3f}$\n"
            f"Rank reversals: {summ['n_rev_0_inf']}/{summ['n_pairs']} pairs ({rev_pct:.1f}%)",
            transform=ax.transAxes, fontsize=7.8, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#cccccc", alpha=0.95))
    ax.set_xlabel(r"Ohmic ($D=0$) deviation $100(R/\bar{R}-1)$ (%)")
    ax.set_ylabel(r"No-slip viscous ($D=\infty$) deviation (%)")
    ax.set_title("(a) 48-permutation spectrum: Ohmic vs. no-slip viscous")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.6)
    ax.grid(True, alpha=0.25)

    # (b) 48 permutations: Free-slip (specular) vs No-slip viscous
    ax = fig.add_subplot(gs[0, 1])
    for val, col, mk, lbl in [(0, C_BLUE, "o", r"$n_{SS}=0$"),
                              (1, C_ORANGE, "s", r"$n_{SS}=1$")]:
        m = nSS == val
        ax.scatter(dRinf[m], dRfs[m], c=col, marker=mk, s=42, alpha=0.88, edgecolors="#222222", lw=0.5, label=lbl)
    ax.scatter([dRinf[iA]], [dRfs[iA]], s=110, facecolors="none", edgecolors=C_RED, lw=2.0, zorder=7)
    ax.scatter([dRinf[iB]], [dRfs[iB]], s=110, facecolors="none", edgecolors=C_GREEN, lw=2.0, zorder=7)
    ax.annotate("A", xy=(dRinf[iA], dRfs[iA]), xytext=(dRinf[iA] + 0.35, dRfs[iA] + 0.45),
                fontsize=8.5, fontweight="bold", color=C_RED, arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1))
    ax.annotate("B", xy=(dRinf[iB], dRfs[iB]), xytext=(dRinf[iB] + 0.35, dRfs[iB] - 0.85),
                fontsize=8.5, fontweight="bold", color=C_GREEN, arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.1))
    ax.axhline(0, color=C_GRAY, lw=0.7, ls=":")
    ax.axvline(0, color=C_GRAY, lw=0.7, ls=":")
    rev_fs_pct = 100.0 * summ["n_rev_noslip_freeslip"] / summ["n_pairs"]
    ax.text(0.03, 0.96,
            f"Spearman $\\rho = {summ['spearman_ns_fs']:+.3f}$\n"
            f"Rank reversals: {summ['n_rev_noslip_freeslip']}/{summ['n_pairs']} pairs ({rev_fs_pct:.1f}%)",
            transform=ax.transAxes, fontsize=7.8, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#cccccc", alpha=0.95))
    ax.set_xlabel(r"No-slip viscous ($D=\infty, \lambda_b=0$) deviation (%)")
    ax.set_ylabel(r"Specular viscous ($D=\infty, \lambda_b=\infty$) deviation (%)")
    ax.set_title("(b) Boundary-condition inversion: No-slip vs. specular")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.6)
    ax.grid(True, alpha=0.25)

    # (c) Nearest-neighbor pairwise interaction model parity plot (D=inf, no-slip)
    ax = fig.add_subplot(gs[1, 0])
    indep_keys = ["SS", "SM", "MM", "SL", "ML"]
    X_ind = np.column_stack([np.ones(len(seqs))] + [[r["pairs"][k] for r in rows] for k in indep_keys])
    c_inf = np.array([fits["D=inf"]["indep_intercept"]] + [fits["D=inf"]["indep_couplings"][k] for k in indep_keys])
    pred_inf = 100.0 * ((X_ind @ c_inf) / Rinf.mean() - 1.0)
    c_0 = np.array([fits["D=0"]["indep_intercept"]] + [fits["D=0"]["indep_couplings"][k] for k in indep_keys])
    pred_0 = 100.0 * ((X_ind @ c_0) / R0.mean() - 1.0)

    ax.scatter(dRinf, pred_inf, color=C_BLUE, s=38, alpha=0.88, edgecolors="#222222", lw=0.4,
               label=f"No-slip $D=\\infty$ ($R^2 = {fits['D=inf']['r2']:.4f}$)")
    ax.scatter(dR0, pred_0, color=C_ORANGE, marker="^", s=38, alpha=0.85, edgecolors="#222222", lw=0.4,
               label=f"Ohmic $D=0$ ($R^2 = {fits['D=0']['r2']:.4f}$)")
    lim = max(abs(dRinf).max(), abs(pred_inf).max()) * 1.08
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=1.0, alpha=0.7)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(r"Exact FEM deviation $100(R_{\mathrm{FEM}}/\bar{R}-1)$ (%)")
    ax.set_ylabel(r"Nearest-neighbor model prediction (%)")
    ax.set_title("(c) 5-parameter nearest-neighbor interaction model accuracy")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.8)
    ax.grid(True, alpha=0.25)

    # (d) Normalized nearest-neighbor coupling constants J_ab / R_mean (%) across regimes!
    ax = fig.add_subplot(gs[1, 1])
    x_pos = np.arange(len(indep_keys))
    w_bar = 0.25
    regimes = [
        ("D=0", R0.mean(), C_ORANGE, r"Ohmic ($D=0$)"),
        ("D=inf", Rinf.mean(), C_BLUE, r"No-slip viscous ($D=\infty$)"),
        ("D=inf_freeslip", Rfs.mean(), C_GREEN, r"Specular viscous ($\lambda_b=\infty$)"),
    ]
    for k_idx, (rkey, rmean, col, lbl) in enumerate(regimes):
        vals = [100.0 * fits[rkey]["indep_couplings"][pk] / rmean for pk in indep_keys]
        ax.bar(x_pos + (k_idx - 1) * w_bar, vals, width=w_bar, color=col, edgecolor="#222222", lw=0.6, label=lbl)
    ax.axhline(0.0, color=C_DARK, lw=0.8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"$J_{{{k}}}$" for k in indep_keys], fontsize=9.5)
    ax.set_ylabel(r"Normalized coupling $100\,J_{\alpha\beta}/\bar{R}$ (%)")
    ax.set_title("(d) Nearest-neighbor pairwise couplings across transport regimes")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.6)
    ax.grid(True, axis="y", alpha=0.25)

    fig.savefig(FIGS / "fig6_48_permutations.png")
    plt.close(fig)


def main():
    with (DATA / "study_results.json").open("r", encoding="utf-8") as f:
        res = json.load(f)
    with (DATA / "pre_extensions.json").open("r", encoding="utf-8") as f:
        ext = json.load(f)
    make_fig4_variance(res, ext)
    make_fig5_slip_and_window(res, ext)
    make_fig6_permutations(ext)
    print("Generated upgraded Fig 4, Fig 5, and new Fig 6 in", FIGS)


if __name__ == "__main__":
    main()
