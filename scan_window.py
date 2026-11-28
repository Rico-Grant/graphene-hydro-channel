"""Fine scan of the geometric crossover window w_M in [0.665, 0.710] where sign reversal occurs."""
from __future__ import annotations

import json
import time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from mixed_fem_v2 import solve_hydro, solve_ohmic, find_crossover

DATA = Path(__file__).resolve().parent / "data"


def main():
    t0 = time.time()
    mids_fine = [0.665, 0.670, 0.672, 0.675, 0.678, 0.682, 0.686, 0.690, 0.695, 0.700, 0.705, 0.710]
    window = []
    for mid in mids_fine:
        oA = solve_ohmic(36, 22, "A", mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        oB = solve_ohmic(36, 22, "B", mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        dl_0 = 100.0 * (oA["R"] / oB["R"] - 1.0)

        pA = solve_hydro(36, 22, "A", 0.08, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        pB = solve_hydro(36, 22, "B", 0.08, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        dl_008 = 100.0 * (pA["R"] / pB["R"] - 1.0)

        vA = solve_hydro(36, 22, "A", np.inf, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        vB = solve_hydro(36, 22, "B", np.inf, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
        dl_inf = 100.0 * (vA["R"] / vB["R"] - 1.0)

        ds = None
        if dl_008 > 0 and dl_inf < 0:
            # Find bracket for D*
            D_hi = 3.0 if dl_inf > -0.05 else 1.5
            rA_hi = solve_hydro(36, 22, "A", D_hi, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
            rB_hi = solve_hydro(36, 22, "B", D_hi, mid=mid, cx=0.72, cz=0.40, lead_cluster=0.75)
            if rA_hi["R"] < rB_hi["R"]:
                ds, _ = find_crossover(36, 22, mid=mid, D_lo=0.08, D_hi=D_hi,
                                       cx=0.72, cz=0.40, lead_cluster=0.75, xtol=1e-5)
                ds = float(ds)
        rec = dict(mid=mid, delta_0=dl_0, delta_008=dl_008, delta_inf=dl_inf, D_star=ds)
        window.append(rec)
        print(f"mid={mid:.3f}: Delta(0)={dl_0:+.5f}%, Delta(0.08)={dl_008:+.5f}%, Delta(inf)={dl_inf:+.5f}%, D*={ds}")

    # Find exact window boundaries: where Delta(inf)=0 (w_min), Delta(0)=0 (w_ohmic), Delta(0.08)=0 (w_max)
    w_min = brentq(
        lambda w: solve_hydro(36, 22, "A", np.inf, mid=w, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
        - solve_hydro(36, 22, "B", np.inf, mid=w, cx=0.72, cz=0.40, lead_cluster=0.75)["R"],
        0.665, 0.675, xtol=1e-5
    )
    w_ohm = brentq(
        lambda w: solve_ohmic(36, 22, "A", mid=w, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
        - solve_ohmic(36, 22, "B", mid=w, cx=0.72, cz=0.40, lead_cluster=0.75)["R"],
        0.695, 0.710, xtol=1e-5
    )
    w_pk = brentq(
        lambda w: solve_hydro(36, 22, "A", 0.08, mid=w, cx=0.72, cz=0.40, lead_cluster=0.75)["R"]
        - solve_hydro(36, 22, "B", 0.08, mid=w, cx=0.72, cz=0.40, lead_cluster=0.75)["R"],
        0.690, 0.710, xtol=1e-5
    )
    print(f"Window boundaries: w_min(Delta_inf=0)={w_min:.5f}, w_ohm(Delta_0=0)={w_ohm:.5f}, w_pk(Delta_0.08=0)={w_pk:.5f}")

    with (DATA / "study_results.json").open("r", encoding="utf-8") as f:
        res = json.load(f)
    res["mid_window"] = window
    res["window_bounds"] = dict(w_min_visc=float(w_min), w_max_ohmic=float(w_ohm), w_max_bl=float(w_pk))
    with (DATA / "study_results.json").open("w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"Updated study_results.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
