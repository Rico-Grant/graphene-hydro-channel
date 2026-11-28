"""PRE-grade scientific extensions to the 2D hydrodynamic modular channel study:

1. Exhaustive 48-permutation census of {S, S, M, M, _, _} across D in {0, 0.08, 0.384, inf},
   including rank-reversal statistics and nearest-neighbor pairwise hydrodynamic interaction fit.
2. Curved-wall Navier slip boundary robustness: lambda_b = l_b/W in [0, inf],
   exact crossover curve D*(lambda_b), eddy suppression, and specular limit lambda_b -> inf.
3. Exact Ohmic dissipation variance decomposition:
   R_drag = R_1D + R_var_u + R_trans_v (with Delta R_1D == 0 identically!)
   across D in [0, inf] plus segment-by-segment spatial profiles.
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, kendalltau

from mixed_fem_v3 import solve_hydro, solve_ohmic, find_crossover_slip, EDGES

OUT = Path(__file__).resolve().parent
DATA = OUT / "data"
DATA.mkdir(exist_ok=True)


def unique_48_permutations() -> list[str]:
    """Generate all 48 distinct 6-module permutations of {S,S,M,M,_,_} up to L-R reversal."""
    seen = set()
    seqs = []
    for p in sorted(set(itertools.permutations("SSMM__"))):
        s = "".join(p)
        rev = s[::-1]
        canon = min(s, rev)
        if canon not in seen:
            seen.add(canon)
            seqs.append(s)
    assert len(seqs) == 48, f"Expected 48, got {len(seqs)}"
    return seqs


def pair_features(seq: str) -> dict[str, int]:
    """Count undirected nearest-neighbor module adjacencies including lead interfaces ('L')."""
    full = "L" + seq + "L"
    pairs = ["SS", "SM", "S_", "SL", "MM", "M_", "ML", "__", "_L"]
    cnt = {p: 0 for p in pairs}
    for a, b in zip(full[:-1], full[1:]):
        key = "".join(sorted((a, b), key=lambda c: "SM_L".index(c)))
        if key in cnt:
            cnt[key] += 1
    return cnt


def fit_pairwise_model(seqs: list[str], R_vals: np.ndarray):
    """Fit R(pi) = R0 + sum J_ab * n_ab(pi) using least squares (noting exact conservation constraints).

    Since sum of incident edges to each S (2), M (2), _ (2), L (2) is fixed, there are 4 linear
    constraints among the 9 edge counts, leaving 5 independent pairwise interaction parameters!
    Using np.linalg.lstsq (minimum-norm / ridge-free exact projection) yields the EXACT subspace fit.
    """
    keys = ["SS", "SM", "S_", "SL", "MM", "M_", "ML", "__", "_L"]
    X_raw = np.array([[pair_features(s)[k] for k in keys] for s in seqs], dtype=float)
    # Use the 5 independent adjacency features: SS, SM, MM, SL, ML (plus intercept)
    # Wait: let's verify rank of [1, X_raw]!
    X_full = np.column_stack([np.ones(len(seqs)), X_raw])
    rank = int(np.linalg.matrix_rank(X_full))
    coef, _, _, _ = np.linalg.lstsq(X_full, R_vals, rcond=None)
    R_pred = X_full @ coef
    resid = R_vals - R_pred
    ss_res = float(np.sum(resid**2))
    ss_tot = float(np.sum((R_vals - R_vals.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    rmse = float(np.sqrt(np.mean(resid**2)))
    max_err = float(np.max(np.abs(resid)))

    # Also fit explicit minimal basis (intercept + n_SS, n_SM, n_MM, n_SL, n_ML, n_S_) -> check exact basis
    # Actually with L fixed at ends:
    # 2*n_SS + n_SM + n_S_ + n_SL = 4  (2 S modules * 2 sides)
    # n_SM + 2*n_MM + n_M_ + n_ML = 4  (2 M modules * 2 sides)
    # n_S_ + n_M_ + 2*n___ + n__L = 4  (2 _ modules * 2 sides)
    # n_SL + n_ML + n__L = 2           (2 lead interfaces)
    # Choose independent interaction couplings relative to '_' (straight) background:
    # (n_SS, n_SM, n_MM, n_SL, n_ML) -> 5 independent variables!
    indep_keys = ["SS", "SM", "MM", "SL", "ML"]
    X_ind = np.column_stack([np.ones(len(seqs))] + [[pair_features(s)[k] for s in seqs] for k in indep_keys])
    c_ind, _, _, _ = np.linalg.lstsq(X_ind, R_vals, rcond=None)
    R_pred_ind = X_ind @ c_ind
    r2_ind = 1.0 - float(np.sum((R_vals - R_pred_ind) ** 2)) / ss_tot
    return dict(
        rank=rank,
        r2=r2,
        r2_indep=r2_ind,
        rmse=rmse,
        max_err=max_err,
        rel_rmse_pct=100.0 * rmse / float(R_vals.mean()),
        spread_pct=100.0 * float(R_vals.max() - R_vals.min()) / float(R_vals.mean()),
        indep_intercept=float(c_ind[0]),
        indep_couplings={k: float(v) for k, v in zip(indep_keys, c_ind[1:])},
    )


def main():
    t0 = time.time()
    out = {}

    # -------------------------------------------------------------------------
    # 1. Exact Ohmic variance decomposition across D in [0, inf] (36x22 clustered)
    # -------------------------------------------------------------------------
    print("=== [1/3] Exact Ohmic variance decomposition (36x22 clustered) ===")
    D_var_list = [0.0, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.35, 0.384, 0.45, 0.55, 0.75, 1.0, 2.5, np.inf]
    var_decomp = []
    for D in D_var_list:
        if D == 0.0:
            rA = solve_ohmic(36, 22, "A")
            rB = solve_ohmic(36, 22, "B")
            rec = dict(
                D=0.0, RA=rA["R"], RB=rB["R"], delta=100.0 * (rA["R"] / rB["R"] - 1.0),
                R_1d_A=rA["R_1d"], R_1d_B=rB["R_1d"],
                dR_1d=rA["R_1d"] - rB["R_1d"],
                R_var_u_A=rA["R_var_u"], R_var_u_B=rB["R_var_u"],
                dR_var_u=rA["R_var_u"] - rB["R_var_u"],
                R_trans_v_A=rA["R_trans_v"], R_trans_v_B=rB["R_trans_v"],
                dR_trans_v=rA["R_trans_v"] - rB["R_trans_v"],
                dR_drag=rA["R_drag"] - rB["R_drag"],
                dR_visc=0.0,
            )
        else:
            rA = solve_hydro(36, 22, "A", D, lambda_b=0.0)
            rB = solve_hydro(36, 22, "B", D, lambda_b=0.0)
            rec = dict(
                D=None if np.isinf(D) else float(D),
                RA=rA["R"], RB=rB["R"], delta=100.0 * (rA["R"] / rB["R"] - 1.0),
                R_1d_A=rA["R_1d"], R_1d_B=rB["R_1d"],
                dR_1d=rA["R_1d"] - rB["R_1d"],
                R_var_u_A=rA["R_var_u"], R_var_u_B=rB["R_var_u"],
                dR_var_u=rA["R_var_u"] - rB["R_var_u"],
                R_trans_v_A=rA["R_trans_v"], R_trans_v_B=rB["R_trans_v"],
                dR_trans_v=rA["R_trans_v"] - rB["R_trans_v"],
                dR_drag=rA["R_drag"] - rB["R_drag"],
                dR_visc=rA["R_visc_bulk"] - rB["R_visc_bulk"],
                seg_var_u_A=rA["seg_var_u"], seg_var_u_B=rB["seg_var_u"],
                seg_trans_v_A=rA["seg_trans_v"], seg_trans_v_B=rB["seg_trans_v"],
                seg_visc_A=rA["seg_visc"], seg_visc_B=rB["seg_visc"],
            )
        var_decomp.append(rec)
        print(
            f"  D={str(D):>5s}: dR_drag={rec['dR_drag']:+.6f} = dR_1d({rec['dR_1d']:+.1e}) "
            f"+ dR_var_u({rec['dR_var_u']:+.6f}) + dR_trans_v({rec['dR_trans_v']:+.6f}) | dR_visc={rec['dR_visc']:+.6f}"
        )
    out["variance_decomposition"] = var_decomp

    # -------------------------------------------------------------------------
    # 2. Curved-wall Navier slip robustness: lambda_b in [0, inf] (36x22 clustered)
    # -------------------------------------------------------------------------
    print("\n=== [2/3] Navier slip robustness lambda_b = l_b/W (36x22 clustered) ===")
    slip_list = [0.0, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.25, 0.50, 1.0, 2.0, 5.0, np.inf]
    slip_results = []
    for lb in slip_list:
        # Use symmetric stress for all lambda_b including 0 for exact apple-to-apple continuity!
        rA_inf = solve_hydro(36, 22, "A", np.inf, lambda_b=lb, use_sym_stress=True)
        rB_inf = solve_hydro(36, 22, "B", np.inf, lambda_b=lb, use_sym_stress=True)
        dl_inf = 100.0 * (rA_inf["R"] / rB_inf["R"] - 1.0)

        rA_008 = solve_hydro(36, 22, "A", 0.08, lambda_b=lb, use_sym_stress=True)
        rB_008 = solve_hydro(36, 22, "B", 0.08, lambda_b=lb, use_sym_stress=True)
        dl_008 = 100.0 * (rA_008["R"] / rB_008["R"] - 1.0)

        rA_038 = solve_hydro(36, 22, "A", 0.384, lambda_b=lb, use_sym_stress=True)
        rB_038 = solve_hydro(36, 22, "B", 0.384, lambda_b=lb, use_sym_stress=True)
        dl_038 = 100.0 * (rA_038["R"] / rB_038["R"] - 1.0)

        # Find exact D*(lambda_b) if sign reversal occurs!
        ds_val = None
        if dl_008 > 0 and dl_inf < 0:
            # Find bracket
            D_hi = 1.5
            rA_hi = solve_hydro(36, 22, "A", D_hi, lambda_b=lb, use_sym_stress=True)
            rB_hi = solve_hydro(36, 22, "B", D_hi, lambda_b=lb, use_sym_stress=True)
            if rA_hi["R"] > rB_hi["R"]:
                D_hi = 6.0
                rA_hi = solve_hydro(36, 22, "A", D_hi, lambda_b=lb, use_sym_stress=True)
                rB_hi = solve_hydro(36, 22, "B", D_hi, lambda_b=lb, use_sym_stress=True)
            if rA_hi["R"] < rB_hi["R"]:
                from scipy.optimize import brentq
                def _f(D_cur, _lb=lb):
                    a = solve_hydro(36, 22, "A", D_cur, lambda_b=_lb, use_sym_stress=True)
                    b = solve_hydro(36, 22, "B", D_cur, lambda_b=_lb, use_sym_stress=True)
                    return 100.0 * (a["R"] / b["R"] - 1.0)
                ds_val = float(brentq(_f, 0.08, D_hi, xtol=1e-5))

        rec = dict(
            lambda_b=None if np.isinf(lb) else float(lb),
            RA_inf=rA_inf["R"], RB_inf=rB_inf["R"], delta_inf=dl_inf,
            R_bulk_A_inf=rA_inf["R_visc_bulk"], R_slip_A_inf=rA_inf["R_slip"],
            eddy_A_inf=rA_inf["eddy_flux_pct"], eddy_B_inf=rB_inf["eddy_flux_pct"],
            min_ux_A_inf=rA_inf["min_ux"],
            delta_008=dl_008, delta_0384=dl_038,
            D_star=ds_val,
            power_rel_err_A=abs(rA_inf["R"] - rA_inf["R_phi"]) / rA_inf["R"],
        )
        slip_results.append(rec)
        print(
            f"  lb={str(lb):>5s}: RA(inf)={rA_inf['R']:8.4f}, Delta(0.08)={dl_008:+.5f}%, "
            f"Delta(inf)={dl_inf:+.5f}%, D*={ds_val}, eddyA={rA_inf['eddy_flux_pct']:.3f}%, p_err={rec['power_rel_err_A']:.1e}"
        )
    out["slip_sweep"] = slip_results

    # Also check how the geometric sign-reversal window w_M shifts at lambda_b = 0.05 and 0.20 and inf!
    print("\n=== [2b/3] Sign-reversal window w_M at finite slip lengths (24x16 clustered) ===")
    slip_windows = []
    from scipy.optimize import brentq
    for lb in [0.0, 0.02, 0.05, 0.10, 0.25, 1.0, np.inf]:
        def _df(w, _lb=lb):
            a = solve_hydro(24, 16, "A", np.inf, mid=w, lambda_b=_lb, use_sym_stress=True)
            b = solve_hydro(24, 16, "B", np.inf, mid=w, lambda_b=_lb, use_sym_stress=True)
            return a["R"] - b["R"]
        f_lo, f_hi = _df(0.50), _df(0.85)
        w_visc0 = float(brentq(_df, 0.50, 0.85, xtol=1e-4)) if f_lo * f_hi < 0 else None
        slip_windows.append(dict(
            lambda_b=None if np.isinf(lb) else float(lb),
            w_min_visc=w_visc0,
            delta_inf_050=100.0 * (solve_hydro(24, 16, "A", np.inf, mid=0.50, lambda_b=lb, use_sym_stress=True)["R"]
                                   / solve_hydro(24, 16, "B", np.inf, mid=0.50, lambda_b=lb, use_sym_stress=True)["R"] - 1.0),
            delta_inf_085=100.0 * (solve_hydro(24, 16, "A", np.inf, mid=0.85, lambda_b=lb, use_sym_stress=True)["R"]
                                   / solve_hydro(24, 16, "B", np.inf, mid=0.85, lambda_b=lb, use_sym_stress=True)["R"] - 1.0),
        ))
        print(f"  lb={str(lb):>5s}: w_visc(Delta_inf=0)={w_visc0}, Delta(0.50)={slip_windows[-1]['delta_inf_050']:+.4f}%, Delta(0.85)={slip_windows[-1]['delta_inf_085']:+.4f}%")
    out["slip_windows"] = slip_windows

    # -------------------------------------------------------------------------
    # 3. Exhaustive 48-permutation census of {S, S, M, M, _, _} (24x16 clustered)
    # -------------------------------------------------------------------------
    print("\n=== [3/3] Exhaustive 48-permutation census (24x16 clustered, mid=0.675) ===")
    seqs = unique_48_permutations()
    perm_rows = []
    for idx, s in enumerate(seqs):
        r0 = solve_ohmic(24, 16, s)["R"]
        r008 = solve_hydro(24, 16, s, 0.08)["R"]
        r384 = solve_hydro(24, 16, s, 0.384)["R"]
        rinf = solve_hydro(24, 16, s, np.inf)
        rinf_slip = solve_hydro(24, 16, s, np.inf, lambda_b=np.inf, use_sym_stress=True)["R"]
        pf = pair_features(s)
        perm_rows.append(dict(
            seq=s,
            symmetric=(s == s[::-1]),
            R_0=r0,
            R_008=r008,
            R_0384=r384,
            R_inf=rinf["R"],
            R_inf_freeslip=rinf_slip,
            eddy_inf=rinf["eddy_flux_pct"],
            pairs=pf,
        ))
        if (idx + 1) % 12 == 0 or s in ("M_SS_M", "SMSM__"):
            print(f"  [{idx+1:2d}/48] {s}: R0={r0:.5f}, R0.08={r008:.5f}, R_inf={rinf['R']:.5f}, R_fs={rinf_slip:.5f}, eddy={rinf['eddy_flux_pct']:.3f}%")

    # Compute rank correlations, pair-reversal statistics, and pairwise interaction fits!
    R0 = np.array([r["R_0"] for r in perm_rows])
    R008 = np.array([r["R_008"] for r in perm_rows])
    R384 = np.array([r["R_0384"] for r in perm_rows])
    Rinf = np.array([r["R_inf"] for r in perm_rows])
    Rfs = np.array([r["R_inf_freeslip"] for r in perm_rows])

    # Count pairs (i, j) with sign reversal between D=0 and D=inf!
    n_tot_pairs = 48 * 47 // 2
    n_rev_0_inf = 0
    n_rev_008_inf = 0
    n_rev_noslip_freeslip = 0
    max_rev_product = []
    for i in range(48):
        for j in range(i + 1, 48):
            d0 = 100.0 * (R0[i] / R0[j] - 1.0)
            d008 = 100.0 * (R008[i] / R008[j] - 1.0)
            dinf = 100.0 * (Rinf[i] / Rinf[j] - 1.0)
            dfs = 100.0 * (Rfs[i] / Rfs[j] - 1.0)
            if d0 * dinf < 0:
                n_rev_0_inf += 1
                max_rev_product.append((min(abs(d0), abs(dinf)), seqs[i], seqs[j], d0, dinf))
            if d008 * dinf < 0:
                n_rev_008_inf += 1
            if dinf * dfs < 0:
                n_rev_noslip_freeslip += 1
    max_rev_product.sort(reverse=True)

    rho_0_inf, _ = spearmanr(R0, Rinf)
    tau_0_inf, _ = kendalltau(R0, Rinf)
    rho_008_inf, _ = spearmanr(R008, Rinf)
    rho_ns_fs, _ = spearmanr(Rinf, Rfs)

    fits = {
        "D=0": fit_pairwise_model(seqs, R0),
        "D=0.08": fit_pairwise_model(seqs, R008),
        "D=0.384": fit_pairwise_model(seqs, R384),
        "D=inf": fit_pairwise_model(seqs, Rinf),
        "D=inf_freeslip": fit_pairwise_model(seqs, Rfs),
    }

    print(f"\n  48-permutation summary:")
    print(f"    Spread: D=0 -> {fits['D=0']['spread_pct']:.3f}%, D=0.08 -> {fits['D=0.08']['spread_pct']:.3f}%, D=inf -> {fits['D=inf']['spread_pct']:.3f}%, free-slip -> {fits['D=inf_freeslip']['spread_pct']:.3f}%")
    print(f"    Rank reversals (D=0 vs D=inf): {n_rev_0_inf}/{n_tot_pairs} pairs ({100*n_rev_0_inf/n_tot_pairs:.1f}%), Spearman rho={rho_0_inf:.4f}, Kendall tau={tau_0_inf:.4f}")
    print(f"    Rank reversals (D=0.08 vs D=inf): {n_rev_008_inf}/{n_tot_pairs} pairs ({100*n_rev_008_inf/n_tot_pairs:.1f}%)")
    print(f"    Rank reversals (no-slip vs free-slip at D=inf): {n_rev_noslip_freeslip}/{n_tot_pairs} pairs ({100*n_rev_noslip_freeslip/n_tot_pairs:.1f}%), Spearman rho={rho_ns_fs:.4f}")
    print(f"    Pairwise NN interaction model R^2: D=0={fits['D=0']['r2']:.5f}, D=0.08={fits['D=0.08']['r2']:.5f}, D=inf={fits['D=inf']['r2']:.5f}, free-slip={fits['D=inf_freeslip']['r2']:.5f}")
    print(f"    Top 5 strongest sign-reversing pairs (min(|d0|, |dinf|)):")
    for score, s1, s2, d0, dinf in max_rev_product[:5]:
        print(f"      {s1} vs {s2}: Delta(0)={d0:+.4f}%, Delta(inf)={dinf:+.4f}%")

    # Extremes at D=0 and D=inf
    print(f"    Min/Max at D=0:   min={seqs[int(np.argmin(R0))]} ({R0.min():.5f}), max={seqs[int(np.argmax(R0))]} ({R0.max():.5f})")
    print(f"    Min/Max at D=inf: min={seqs[int(np.argmin(Rinf))]} ({Rinf.min():.5f}), max={seqs[int(np.argmax(Rinf))]} ({Rinf.max():.5f})")
    print(f"    Min/Max free-slip:min={seqs[int(np.argmin(Rfs))]} ({Rfs.min():.5f}), max={seqs[int(np.argmax(Rfs))]} ({Rfs.max():.5f})")

    out["permutations_48"] = perm_rows
    out["permutation_summary"] = dict(
        n_configs=48,
        n_pairs=n_tot_pairs,
        n_rev_0_inf=n_rev_0_inf,
        n_rev_008_inf=n_rev_008_inf,
        n_rev_noslip_freeslip=n_rev_noslip_freeslip,
        spearman_0_inf=float(rho_0_inf),
        kendall_0_inf=float(tau_0_inf),
        spearman_008_inf=float(rho_008_inf),
        spearman_ns_fs=float(rho_ns_fs),
        top_reversing_pairs=[
            dict(seq1=s1, seq2=s2, delta_0=float(d0), delta_inf=float(dinf), min_abs=float(sc))
            for sc, s1, s2, d0, dinf in max_rev_product[:10]
        ],
        min_D0=dict(seq=seqs[int(np.argmin(R0))], R=float(R0.min())),
        max_D0=dict(seq=seqs[int(np.argmax(R0))], R=float(R0.max())),
        min_Dinf=dict(seq=seqs[int(np.argmin(Rinf))], R=float(Rinf.min())),
        max_Dinf=dict(seq=seqs[int(np.argmax(Rinf))], R=float(Rinf.max())),
        min_fs=dict(seq=seqs[int(np.argmin(Rfs))], R=float(Rfs.min())),
        max_fs=dict(seq=seqs[int(np.argmax(Rfs))], R=float(Rfs.max())),
        pairwise_fits=fits,
    )

    with (DATA / "pre_extensions.json").open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved all PRE extension data to {DATA / 'pre_extensions.json'} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
