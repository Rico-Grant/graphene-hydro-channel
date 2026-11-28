"""Additional verification runs requested by the pre-submission (PRB) audit.

(a) Mirror-equivalence check R(seq) == R(reversed seq) on the discrete mesh.
(b) Small-D approach to the Ohmic limit (D = 0.01-0.04) with stronger wall clustering.
(c) Exact critical slip length lambda_c at w_M = 0.675 where Delta(D=inf) changes sign.
(d) Exact polarity-switch slip length lambda* where w_M^visc(lambda) = w_M^ohm.
(e) Direct demonstration of Type-II reversals: Delta(D) at (lambda_b, w_M) inside the inverted window.
(f) Map Delta(D, lambda_b) for the reference pair (w_M = 0.675).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from mixed_fem_v3 import solve_hydro, solve_ohmic, straight_exact

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def R(n, m, seq, D, lb=0.0, mid=0.675, cz=0.40):
    if D == 0.0:
        return solve_ohmic(n, m, seq, mid=mid, cz=cz)["R"]
    sym = True if lb > 0 else None
    return solve_hydro(n, m, seq, D, mid=mid, lambda_b=lb, use_sym_stress=sym, cz=cz)["R"]


def R_sym(n, m, seq, D, lb, mid=0.675):
    """Symmetric-stress form for every lambda_b (incl. 0) -> continuous in lambda_b."""
    if D == 0.0:
        return solve_ohmic(n, m, seq, mid=mid)["R"]
    return solve_hydro(n, m, seq, D, mid=mid, lambda_b=lb, use_sym_stress=True)["R"]


def delta(n, m, D, lb=0.0, mid=0.675, cz=0.40):
    return 100.0 * (R(n, m, "A", D, lb, mid, cz) / R(n, m, "B", D, lb, mid, cz) - 1.0)


def delta_sym(n, m, D, lb, mid=0.675):
    return 100.0 * (R_sym(n, m, "A", D, lb, mid) / R_sym(n, m, "B", D, lb, mid) - 1.0)


def enc(x):
    if isinstance(x, float) and np.isinf(x):
        return "inf"
    return x


def main():
    t0 = time.time()
    out = {}

    # (a) mirror equivalence --------------------------------------------------
    print("=== (a) Mirror equivalence ===")
    mirror = []
    for s in ["SMSM__", "MSS_M_", "S_M_MS"]:
        r = s[::-1]
        for D, lb in [(0.0, 0.0), (0.25, 0.0), (np.inf, 0.0), (np.inf, 0.1)]:
            r1 = R(24, 16, s, D, lb)
            r2 = R(24, 16, r, D, lb)
            rel = abs(r1 - r2) / r1
            mirror.append(dict(seq=s, rev=r, D=enc(D), lambda_b=lb, R=r1, R_rev=r2, rel_diff=rel))
            print(f"  {s} vs {r}  D={D}, lb={lb}: rel diff = {rel:.2e}")
    out["mirror"] = mirror

    # (b) small-D approach to the Ohmic limit ----------------------------------
    print("\n=== (b) Small-D approach to the Ohmic limit ===")
    small = []
    for (n, m) in [(48, 28), (64, 36)]:
        Ds = [0.01, 0.02, 0.03, 0.04] if n == 48 else [0.01, 0.02]
        oA = solve_ohmic(n, m, "A", cz=0.6)["R"]
        oB = solve_ohmic(n, m, "B", cz=0.6)["R"]
        d0 = 100.0 * (oA / oB - 1.0)
        small.append(dict(n=n, m=m, D=0.0, delta=d0, straight_err=0.0))
        print(f"  {n}x{m} D=0: Delta={d0:+.5f}%")
        for D in Ds:
            rs = solve_hydro(n, m, "straight", D, cz=0.6)["R"]
            err = abs(rs - straight_exact(D, 0.0)) / straight_exact(D, 0.0)
            dl = delta(n, m, D, cz=0.6)
            small.append(dict(n=n, m=m, D=D, delta=dl, straight_err=err))
            print(f"  {n}x{m} D={D}: Delta={dl:+.5f}%, straight rel err={err:.1e}")
    out["small_D"] = small

    # (c) critical slip length at the reference geometry -----------------------
    print("\n=== (c) lambda_c at w_M = 0.675 (D = inf, 36x22) ===")
    lam_c = brentq(lambda lb: delta_sym(36, 22, np.inf, lb), 0.01, 0.02, xtol=1e-6)
    print(f"  lambda_c = {lam_c:.5f}")
    out["lambda_c"] = lam_c

    # (d) polarity-switch slip length ------------------------------------------
    print("\n=== (d) lambda* where w_M^visc(lambda) = w_M^ohm (36x22) ===")
    with (DATA / "study_results.json").open(encoding="utf-8") as f:
        w_ohm = json.load(f)["window_bounds"]["w_max_ohmic"]
    lam_star = brentq(lambda lb: delta_sym(36, 22, np.inf, lb, mid=w_ohm), 0.05, 0.25, xtol=1e-6)
    print(f"  w_ohm = {w_ohm:.5f}, lambda* = {lam_star:.5f}")
    out["w_ohm"] = w_ohm
    out["lambda_star"] = lam_star

    # (e) Type-II demonstrations ----------------------------------------------
    print("\n=== (e) Type-II reversal demonstrations (36x22) ===")
    D_list = [0.0, 0.04, 0.06, 0.08, 0.12, 0.18, 0.25, 0.35, 0.5, 0.75, 1.0, 2.0, 5.0, np.inf]
    demos = []
    for lb, mid in [(np.inf, 0.73), (0.25, 0.715)]:
        vals = [delta_sym(36, 22, D, lb, mid) for D in D_list]
        roots = []
        for i in range(len(D_list) - 1):
            a, b = D_list[i], D_list[i + 1]
            if vals[i] * vals[i + 1] < 0 and a > 0 and np.isfinite(b):
                roots.append(brentq(lambda D: delta_sym(36, 22, D, lb, mid), a, b, xtol=1e-5))
        demos.append(dict(lambda_b=enc(lb), mid=mid, D=[enc(d) for d in D_list], delta=vals, D_star=roots))
        print(f"  lb={lb}, w_M={mid}: " + ", ".join(f"{d}:{v:+.4f}" for d, v in zip(D_list, vals)))
        print(f"     roots D* = {roots}")
    out["type2_demos"] = demos

    # (f) Delta(D, lambda_b) map for the reference pair -------------------------
    print("\n=== (f) Delta(D, lambda_b) map (24x16, w_M=0.675) ===")
    D_map = [0.05, 0.08, 0.12, 0.2, 0.3, 0.45, 0.7, 1.0, 2.0, np.inf]
    L_map = [0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, np.inf]
    grid = np.zeros((len(L_map), len(D_map)))
    for i, lb in enumerate(L_map):
        for j, D in enumerate(D_map):
            grid[i, j] = delta_sym(24, 16, D, lb)
        print(f"  lb={lb}: " + " ".join(f"{v:+.3f}" for v in grid[i]))
    out["map"] = dict(D=[enc(d) for d in D_map], lambda_b=[enc(l) for l in L_map], delta=grid.tolist())

    with (DATA / "prb_checks.json").open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/prb_checks.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
