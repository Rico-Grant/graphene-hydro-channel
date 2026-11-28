"""Comprehensive numerical study for 2D electron hydrodynamics in modular channels.

Generates all verified datasets needed for publication figures and manuscript:
1. Mesh convergence (D=inf and D=0): Uniform vs. Clustered vs. Clustered+Grad-Div
2. Exact crossover D* convergence across grids (Brent root-finding)
3. Full D sweep from D=0 (Laplace) through D=0.05..5.0 to D=inf (with Ohmic/viscous split)
4. Parametric sweep over medium-constriction width `mid` in [0.50, 0.85]
5. Geometric fabrication sensitivity d(ln R)/d(ln w_S)
6. High-resolution field snapshots (48x28 clustered) for plotting
"""
from __future__ import annotations

import json
import time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from mixed_fem_v2 import solve_hydro, solve_ohmic, find_crossover, wall, build_mesh, LAYOUT

OUT = Path(__file__).resolve().parent
DATA = OUT / "data"
DATA.mkdir(exist_ok=True)


def richardson3(hs, ys):
    hs = np.asarray(hs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    ratio = (ys[1] - ys[0]) / (ys[2] - ys[1])
    if ratio <= 0:
        return None, None
    f = lambda p: (hs[1] ** p - hs[0] ** p) / (hs[2] ** p - hs[1] ** p) - ratio
    try:
        p = brentq(f, 0.1, 12.0)
        c = (ys[2] - ys[1]) / (hs[2] ** p - hs[1] ** p)
        return float(p), float(ys[2] - c * hs[2] ** p)
    except Exception:
        return None, None


def main():
    t_start = time.time()
    results = {}

    # -------------------------------------------------------------------------
    # 1. Mesh convergence comparison at D = inf: Uniform vs Clustered vs Grad-Div
    # -------------------------------------------------------------------------
    print("=== [1/6] Mesh convergence at D = inf ===")
    conv = {"uniform": [], "clustered": [], "clustered_gd": [], "ohmic": []}

    for n, m in [(8, 6), (16, 10), (24, 16), (36, 22), (48, 28)]:
        rA = solve_hydro(n, m, "A", np.inf, cx=0.0, cz=0.0, lead_cluster=0.0, gamma=0.0)
        rB = solve_hydro(n, m, "B", np.inf, cx=0.0, cz=0.0, lead_cluster=0.0, gamma=0.0)
        rS = solve_hydro(n, m, "straight", np.inf, cx=0.0, cz=0.0, lead_cluster=0.0, gamma=0.0)
        delta = 100.0 * (rA["R"] / rB["R"] - 1.0)
        rec = dict(n=n, m=m, ndof=rA["ndof"], RA=rA["R"], RB=rB["R"], RS=rS["R"],
                   RA_sym=rA["R_sym"], RB_sym=rB["R_sym"], delta=delta,
                   div_A=rA["div_l2"], div_B=rB["div_l2"],
                   flux_A=rA["flux_max_error"], flux_B=rB["flux_max_error"],
                   phi_max_A=rA["phi_max"], phi_max_B=rB["phi_max"])
        conv["uniform"].append(rec)
        print(f"  Uniform   {n:2d}x{m:2d}: RA={rA['R']:.6f}, RB={rB['R']:.6f}, Delta={delta:.6f}%, ||div||={rA['div_l2']:.4f}, flux={rA['flux_max_error']:.2e}, phi_max={rA['phi_max']:.2f}")

    for n, m in [(8, 6), (16, 10), (24, 16), (36, 22), (48, 28), (64, 36)]:
        rA = solve_hydro(n, m, "A", np.inf, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=0.0)
        rB = solve_hydro(n, m, "B", np.inf, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=0.0)
        rS = solve_hydro(n, m, "straight", np.inf, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=0.0)
        delta = 100.0 * (rA["R"] / rB["R"] - 1.0)
        rec = dict(n=n, m=m, ndof=rA["ndof"], RA=rA["R"], RB=rB["R"], RS=rS["R"],
                   RA_sym=rA["R_sym"], RB_sym=rB["R_sym"], delta=delta,
                   div_A=rA["div_l2"], div_B=rB["div_l2"],
                   flux_A=rA["flux_max_error"], flux_B=rB["flux_max_error"],
                   phi_max_A=rA["phi_max"], phi_max_B=rB["phi_max"],
                   eddy_A=rA["eddy_flux_pct"], eddy_B=rB["eddy_flux_pct"],
                   min_ux_A=rA["min_ux"], min_ux_B=rB["min_ux"],
                   seg_A=rA["seg_diss"], seg_B=rB["seg_diss"])
        conv["clustered"].append(rec)
        print(f"  Clustered {n:2d}x{m:2d}: RA={rA['R']:.6f}, RB={rB['R']:.6f}, Delta={delta:.6f}%, ||div||={rA['div_l2']:.4f}, flux={rA['flux_max_error']:.2e}, phi_max={rA['phi_max']:.2f}")

    for n, m in [(16, 10), (24, 16), (36, 22), (48, 28)]:
        rA = solve_hydro(n, m, "A", np.inf, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=2.0)
        rB = solve_hydro(n, m, "B", np.inf, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=2.0)
        delta = 100.0 * (rA["R"] / rB["R"] - 1.0)
        rec = dict(n=n, m=m, ndof=rA["ndof"], RA=rA["R"], RB=rB["R"],
                   RA_phi=rA["R_phi"], RA_sym=rA["R_sym"], delta=delta,
                   div_A=rA["div_l2"], flux_A=rA["flux_max_error"], phi_max_A=rA["phi_max"])
        conv["clustered_gd"].append(rec)
        print(f"  Clust+GD  {n:2d}x{m:2d}: RA={rA['R']:.6f}, R_phi={rA['R_phi']:.6f}, Delta={delta:.6f}%, ||div||={rA['div_l2']:.4f}, flux={rA['flux_max_error']:.2e}, phi_max={rA['phi_max']:.2f}")

    # Ohmic limit (D=0) convergence
    for n, m in [(16, 10), (24, 16), (36, 22), (48, 28), (64, 36)]:
        oA = solve_ohmic(n, m, "A", cx=0.72, cz=0.40, lead_cluster=0.75)
        oB = solve_ohmic(n, m, "B", cx=0.72, cz=0.40, lead_cluster=0.75)
        oS = solve_ohmic(n, m, "straight", cx=0.72, cz=0.40, lead_cluster=0.75)
        delta = 100.0 * (oA["R"] / oB["R"] - 1.0)
        conv["ohmic"].append(dict(n=n, m=m, ndof=oA["ndof"], RA=oA["R"], RB=oB["R"], RS=oS["R"], delta=delta))
        print(f"  Ohmic D=0 {n:2d}x{m:2d}: RA={oA['R']:.8f}, RB={oB['R']:.8f}, Delta={delta:+.6f}%, RS={oS['R']:.10f}")

    # Richardson extrapolation on clustered finest 3 grids (36x22, 48x28, 64x36)
    cl3 = conv["clustered"][-3:]
    hs_cl = [1.0 / np.sqrt(r["ndof"]) for r in cl3]
    extrap = {}
    for key in ["RA", "RB", "delta"]:
        p, yinf = richardson3(hs_cl, [r[key] for r in cl3])
        extrap[key] = dict(order=p, value=yinf)
        print(f"  Richardson (Clustered 36/48/64) {key}: p={p:.2f}, extrap={yinf:.6f}")
    results["convergence"] = conv
    results["extrapolation_D_inf"] = extrap

    # -------------------------------------------------------------------------
    # 2. Exact crossover D* convergence across meshes
    # -------------------------------------------------------------------------
    print("\n=== [2/6] Exact crossover D* convergence ===")
    dstar_conv = []
    for n, m, gamma in [(24, 16, 0.0), (36, 22, 0.0), (48, 28, 0.0), (36, 22, 2.0)]:
        ds, evals = find_crossover(n, m, mid=0.675, D_lo=0.375, D_hi=0.395,
                                   cx=0.72, cz=0.40, lead_cluster=0.75, gamma=gamma, xtol=1e-6)
        rA_38 = solve_hydro(n, m, "A", 0.38, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=gamma)
        rB_38 = solve_hydro(n, m, "B", 0.38, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=gamma)
        rA_39 = solve_hydro(n, m, "A", 0.39, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=gamma)
        rB_39 = solve_hydro(n, m, "B", 0.39, cx=0.72, cz=0.40, lead_cluster=0.75, gamma=gamma)
        dl38 = 100.0 * (rA_38["R"] / rB_38["R"] - 1.0)
        dl39 = 100.0 * (rA_39["R"] / rB_39["R"] - 1.0)
        rec = dict(n=n, m=m, gamma=gamma, ndof=rA_38["ndof"], D_star=float(ds),
                   delta_038=dl38, delta_039=dl39, RA_038=rA_38["R"], RB_038=rB_38["R"],
                   flux_A_038=rA_38["flux_max_error"], div_A_038=rA_38["div_l2"])
        dstar_conv.append(rec)
        print(f"  {n:2d}x{m:2d} (gamma={gamma:.0f}): D*={ds:.6f}, Delta(0.38)={dl38:+.6f}%, Delta(0.39)={dl39:+.6f}%, flux={rA_38['flux_max_error']:.2e}")

    # Also check 64x36 at D=0.383 and D=0.385 to confirm D* at finest mesh
    rA_64a = solve_hydro(64, 36, "A", 0.383, cx=0.72, cz=0.40, lead_cluster=0.75)
    rB_64a = solve_hydro(64, 36, "B", 0.383, cx=0.72, cz=0.40, lead_cluster=0.75)
    rA_64b = solve_hydro(64, 36, "A", 0.385, cx=0.72, cz=0.40, lead_cluster=0.75)
    rB_64b = solve_hydro(64, 36, "B", 0.385, cx=0.72, cz=0.40, lead_cluster=0.75)
    dl_a = 100.0 * (rA_64a["R"] / rB_64a["R"] - 1.0)
    dl_b = 100.0 * (rA_64b["R"] / rB_64b["R"] - 1.0)
    ds_64 = 0.383 + 0.002 * dl_a / (dl_a - dl_b)
    print(f"  64x36 (gamma=0): Delta(0.383)={dl_a:+.6f}%, Delta(0.385)={dl_b:+.6f}%, D*={ds_64:.6f}, flux={rA_64a['flux_max_error']:.2e}")
    dstar_conv.append(dict(n=64, m=36, gamma=0.0, ndof=rA_64a["ndof"], D_star=float(ds_64),
                           delta_0383=dl_a, delta_0385=dl_b, flux_A=rA_64a["flux_max_error"], div_A=rA_64a["div_l2"]))

    # Extrapolate D* from 24x16, 36x22, 48x28
    hs_ds = [1.0 / np.sqrt(dstar_conv[i]["ndof"]) for i in range(3)]
    p_ds, ds_inf = richardson3(hs_ds, [dstar_conv[i]["D_star"] for i in range(3)])
    print(f"  Richardson D* (24/36/48): p={p_ds:.2f}, D*_inf={ds_inf:.6f}")
    results["dstar_convergence"] = dstar_conv
    results["dstar_extrap"] = dict(order=p_ds, value=ds_inf)

    # -------------------------------------------------------------------------
    # 3. Full D-sweep from D=0 to D=inf on 36x22 clustered (with drag/visc split)
    # -------------------------------------------------------------------------
    print("\n=== [3/6] Full D-sweep (36x22 clustered) ===")
    D_list = [0.0, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.35,
              0.38, 0.384, 0.39, 0.45, 0.55, 0.75, 1.0, 1.5, 2.5, 5.0, np.inf]
    d_sweep = []
    for D in D_list:
        if D == 0.0:
            oA = solve_ohmic(36, 22, "A", cx=0.72, cz=0.40, lead_cluster=0.75)
            oB = solve_ohmic(36, 22, "B", cx=0.72, cz=0.40, lead_cluster=0.75)
            oS = solve_ohmic(36, 22, "straight", cx=0.72, cz=0.40, lead_cluster=0.75)
            delta = 100.0 * (oA["R"] / oB["R"] - 1.0)
            rec = dict(D=0.0, RA=oA["R"], RB=oB["R"], RS=oS["R"], delta=delta,
                       dR_tot=oA["R"] - oB["R"], dR_drag=oA["R"] - oB["R"], dR_visc=0.0,
                       RA_drag=oA["R"], RB_drag=oB["R"], RA_visc=0.0, RB_visc=0.0,
                       eddy_A=0.0, eddy_B=0.0, min_ux_A=0.0, min_ux_B=0.0, straight_rel_err=abs(oS["R"] - 8.4) / 8.4)
        else:
            rA = solve_hydro(36, 22, "A", D, cx=0.72, cz=0.40, lead_cluster=0.75)
            rB = solve_hydro(36, 22, "B", D, cx=0.72, cz=0.40, lead_cluster=0.75)
            rS = solve_hydro(36, 22, "straight", D, cx=0.72, cz=0.40, lead_cluster=0.75)
            rs_exact = 100.8 if np.isinf(D) else 8.4 / (1.0 - 2.0 * D * np.tanh(1.0 / (2.0 * D)))
            delta = 100.0 * (rA["R"] / rB["R"] - 1.0)
            rec = dict(D=None if np.isinf(D) else float(D),
                       RA=rA["R"], RB=rB["R"], RS=rS["R"], delta=delta,
                       dR_tot=rA["R"] - rB["R"],
                       dR_drag=rA["R_drag"] - rB["R_drag"],
                       dR_visc=rA["R_visc"] - rB["R_visc"],
                       RA_drag=rA["R_drag"], RB_drag=rB["R_drag"],
                       RA_visc=rA["R_visc"], RB_visc=rB["R_visc"],
                       eddy_A=rA["eddy_flux_pct"], eddy_B=rB["eddy_flux_pct"],
                       min_ux_A=rA["min_ux"], min_ux_B=rB["min_ux"],
                       flux_A=rA["flux_max_error"], straight_rel_err=abs(rS["R"] - rs_exact) / rs_exact)
        d_sweep.append(rec)
        print(f"  D={str(D):>5s}: RA={rec['RA']:8.4f}, Delta={rec['delta']:+8.5f}%, "
              f"dR_drag={rec['dR_drag']:+.5f}, dR_visc={rec['dR_visc']:+.5f}, "
              f"eddyA={rec['eddy_A']:.3f}%, s_err={rec['straight_rel_err']:.1e}")
    results["D_sweep"] = d_sweep

    # -------------------------------------------------------------------------
    # 4. Parametric sweep over medium constriction width `mid`
    # -------------------------------------------------------------------------
    print("\n=== [4/6] Parametric sweep over mid width (36x22 clustered) ===")
    mid_sweep = []
    for mid in [0.50, 0.55, 0.60, 0.675, 0.75, 0.85]:
        oA = solve_ohmic(36, 22, "A", mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        oB = solve_ohmic(36, 22, "B", mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        dl_0 = 100.0 * (oA["R"] / oB["R"] - 1.0)

        vA = solve_hydro(36, 22, "A", np.inf, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        vB = solve_hydro(36, 22, "B", np.inf, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        dl_inf = 100.0 * (vA["R"] / vB["R"] - 1.0)

        # Find crossover D* if signs opposite
        ds_val = None
        if dl_0 > 0 and dl_inf < 0:
            ds_val, _ = find_crossover(36, 22, mid=mid, D_lo=0.15, D_hi=0.80,
                                       cx=0.72, cz=0.40, lead_cluster=0.75, xtol=1e-5)
            ds_val = float(ds_val)

        # Also check peak positive contrast at D=0.12
        pA = solve_hydro(36, 22, "A", 0.12, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        pB = solve_hydro(36, 22, "B", 0.12, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        dl_012 = 100.0 * (pA["R"] / pB["R"] - 1.0)

        rec = dict(mid=mid, RA_0=oA["R"], RB_0=oB["R"], delta_0=dl_0,
                   delta_012=dl_012, RA_inf=vA["R"], RB_inf=vB["R"], delta_inf=dl_inf,
                   D_star=ds_val, eddy_A_inf=vA["eddy_flux_pct"], eddy_B_inf=vB["eddy_flux_pct"])
        mid_sweep.append(rec)
        print(f"  mid={mid:.3f}: Delta(0)={dl_0:+.5f}%, Delta(0.12)={dl_012:+.5f}%, Delta(inf)={dl_inf:+.5f}%, D*={ds_val}")
    results["mid_sweep"] = mid_sweep

    # -------------------------------------------------------------------------
    # 5. Fabrication sensitivity: d(ln R)/d(ln w_S) & d(ln R)/d(ln w_M)
    # -------------------------------------------------------------------------
    print("\n=== [5/6] Fabrication tolerance sensitivity (36x22 clustered) ===")
    # Perturb mid by +/- 0.001
    eps = 0.001
    fab = {}
    for label, D in [("ohmic", 0.0), ("D0384", 0.384), ("viscous", np.inf)]:
        if D == 0.0:
            r0 = solve_ohmic(36, 22, "A", mid=0.675, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
            rp = solve_ohmic(36, 22, "A", mid=0.675 + eps, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
            rm = solve_ohmic(36, 22, "A", mid=0.675 - eps, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
        else:
            r0 = solve_hydro(36, 22, "A", D, mid=0.675, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
            rp = solve_hydro(36, 22, "A", D, mid=0.675 + eps, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
            rm = solve_hydro(36, 22, "A", D, mid=0.675 - eps, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
        sens_M = (rp - rm) / (2 * eps) * (0.675 / r0)  # d(ln R)/d(ln w_M)
        fab[label] = dict(R0=r0, dlnR_dlnwM=float(sens_M))
        print(f"  {label:8s}: d(ln R)/d(ln w_M) = {sens_M:.4f}")

    # Also compute d(ln R)/d(ln w_S) by temporarily perturbing wall amplitude directly
    import mixed_fem_v2 as mf
    orig_wall = mf.wall
    for label, D in [("ohmic", 0.0), ("D0384", 0.384), ("viscous", np.inf)]:
        vals = []
        for dw in [-eps, eps]:
            def wall_pert(x, layout, mid=0.675, _dw=dw):
                x = np.asarray(x, dtype=float)
                pos = (x - 3.0) / 0.4
                seg = np.floor(pos).astype(int)
                amps = np.array([{"S": 1.0 - (0.35 + _dw), "M": 1.0 - mid, "_": 0.0}[c] for c in LAYOUT[layout]])
                a = amps[np.clip(seg, 0, 5)] * ((seg >= 0) & (seg <= 5))
                angle = np.pi * (pos - seg)
                s, c = np.sin(angle), np.cos(angle)
                return (1.0 - a * s**4) / 2.0, -2.0 * a * np.pi / 0.4 * s**3 * c
            mf.wall = wall_pert
            if D == 0.0:
                vals.append(mf.solve_ohmic(36, 22, "A", mid=0.675, cx=0.72, cz=0.40, lead_cluster=0.75)["R"])
            else:
                vals.append(mf.solve_hydro(36, 22, "A", D, mid=0.675, cx=0.72, cz=0.40, lead_cluster=0.75)["R"])
        mf.wall = orig_wall
        r0 = fab[label]["R0"]
        sens_S = (vals[1] - vals[0]) / (2 * eps) * (0.35 / r0)
        fab[label]["dlnR_dlnwS"] = float(sens_S)
        print(f"  {label:8s}: d(ln R)/d(ln w_S) = {sens_S:.4f}")
    results["fabrication_sensitivity"] = fab

    # -------------------------------------------------------------------------
    # 6. Save high-resolution 48x28 clustered field snapshots for plotting
    # -------------------------------------------------------------------------
    print("\n=== [6/6] Saving 48x28 clustered field snapshots ===")
    for name in ["A", "B"]:
        r_inf = solve_hydro(48, 28, name, np.inf, cx=0.72, cz=0.40, lead_cluster=0.75, return_fields=True)
        np.savez_compressed(DATA / f"field_{name}_48x28_inf.npz", **r_inf["fields"])
        r_d12 = solve_hydro(36, 22, name, 0.12, cx=0.72, cz=0.40, lead_cluster=0.75, return_fields=True)
        np.savez_compressed(DATA / f"field_{name}_36x22_D012.npz", **r_d12["fields"])
        r_oh = solve_ohmic(36, 22, name, cx=0.72, cz=0.40, lead_cluster=0.75, return_fields=True)
        np.savez_compressed(DATA / f"field_{name}_36x22_ohmic.npz", **r_oh["fields"])

    with (DATA / "study_results.json").open("w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(f"\nDone in {time.time() - t_start:.1f}s. Saved to {DATA}")


if __name__ == "__main__":
    main()
