"""Improved P2/P1 mixed FEM solver for 2D electron hydrodynamics (Stokes-Brinkman)
plus exact P2 Laplace solver for the Ohmic (D -> 0) limit.

Key improvements over the baseline uniform-grid mixed_fem.py:
1. Smooth symmetric throat-clustered longitudinal mapping (resolving r_c = 0.01247 W)
   and wall-clustered transverse mapping (resolving Gurzhi boundary layers delta ~ D).
2. Optional grad-div stabilization gamma * (div j, div v) for enhanced mass conservation.
3. Exact P2 finite-element Laplace solver for the D = 0 Ohmic limit (insulating walls).
4. Comprehensive diagnostics: R_grad, R_sym (2|eps|^2), R_phi (potential drop),
   Ohmic/viscous split (R_drag, R_visc), ||div j||_L2, flux error, eddy recirculation,
   and segment-by-segment dissipation decomposition.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix, bmat
from scipy.sparse.linalg import spsolve
from threadpoolctl import threadpool_limits

LAYOUT = {"A": "M_SS_M", "B": "SMSM__", "straight": "______"}
EDGES = np.r_[0.0, 3.0 + np.arange(7) * 0.4, 8.4]


def wall(x: np.ndarray, layout: str, mid: float = 0.675) -> tuple[np.ndarray, np.ndarray]:
    """Exact channel half-width h(x) and slope h'(x)."""
    x = np.asarray(x, dtype=float)
    pos = (x - 3.0) / 0.4
    seg = np.floor(pos).astype(int)
    amps = np.array([{"S": 0.65, "M": 1.0 - mid, "_": 0.0}[c] for c in LAYOUT[layout]])
    a = amps[np.clip(seg, 0, 5)] * ((seg >= 0) & (seg <= 5))
    angle = np.pi * (pos - seg)
    s, c = np.sin(angle), np.cos(angle)
    return (1.0 - a * s**4) / 2.0, -2.0 * a * np.pi / 0.4 * s**3 * c


def _cluster_center(s: np.ndarray, cx: float) -> np.ndarray:
    """Map s in [-1, 1] -> [-1, 1] with clustering near s = 0 (throat center)."""
    return (1.0 - cx) * s + cx * s**3


def _cluster_one_side(s: np.ndarray, c: float) -> np.ndarray:
    """Map s in [0, 1] -> [0, 1] with clustering near s = 0."""
    return (1.0 - c) * s + c * s**3


def build_mesh(
    n: int,
    m: int,
    cx: float = 0.72,
    cz: float = 0.35,
    lead_cluster: float = 0.75,
):
    """Build P2/P1 triangular mesh on reference domain [0, 8.4] x [0, 1].

    Setting cx=0, cz=0, lead_cluster=0 reproduces the baseline uniform mesh.
    """
    n_lead = max(6, n * 2)
    # Left lead [0, 3.0]: cluster toward x = 3.0
    s_l = np.linspace(0.0, 1.0, n_lead, endpoint=False)
    x_l = 3.0 * (1.0 - _cluster_one_side(1.0 - s_l, lead_cluster))
    # Right lead [5.4, 8.4]: cluster toward x = 5.4
    s_r = np.linspace(0.0, 1.0, n_lead, endpoint=False)
    x_r = 5.4 + 3.0 * _cluster_one_side(s_r, lead_cluster)
    # Six modules: cluster symmetrically toward each module center (throat)
    mods = []
    s_m = np.linspace(-1.0, 1.0, n, endpoint=False)
    t_m = 0.5 * (1.0 + _cluster_center(s_m, cx))
    for i in range(6):
        x0 = 3.0 + 0.4 * i
        mods.append(x0 + 0.4 * t_m)
    x = np.r_[x_l, np.concatenate(mods), x_r, 8.4]

    # Transverse z in [0, 1]: cluster toward wall z = 1
    zeta = np.linspace(0.0, 1.0, m + 1)
    z = 1.0 - _cluster_one_side(1.0 - zeta, cz)

    ids = np.arange(len(x) * (m + 1)).reshape(-1, m + 1)
    xx, zz = np.meshgrid(x, z, indexing="ij")
    vertices = np.column_stack((xx.ravel(), zz.ravel()))
    a, b, c_idx, d = [
        q.ravel() for q in [ids[:-1, :-1], ids[1:, :-1], ids[1:, 1:], ids[:-1, 1:]]
    ]
    flip = (np.indices(ids[:-1, :-1].shape).sum(axis=0) % 2).ravel().astype(bool)
    tri = np.vstack(
        (
            np.column_stack((a, b, np.where(flip, d, c_idx))),
            np.column_stack((np.where(flip, b, a), c_idx, d)),
        )
    )
    pairs = np.sort(tri[:, [[0, 1], [1, 2], [2, 0]]], axis=2)
    unique, inverse = np.unique(pairs.reshape(-1, 2), axis=0, return_inverse=True)
    t6 = np.column_stack((tri, len(vertices) + inverse.reshape(-1, 3)))
    nodes = np.vstack((vertices, vertices[unique].mean(axis=1)))
    return tri, t6, vertices, nodes, ids


def quad():
    """7-point degree-5 Dunavant quadrature on the reference triangle."""
    yield np.ones(3) / 3.0, 0.225
    for a, b, w in [
        (0.059715871789770, 0.470142064105115, 0.132394152788506),
        (0.797426985353087, 0.101286507323456, 0.125939180544827),
    ]:
        for i in range(3):
            yield np.roll([a, b, b], i), w


def _tri_grads(verts: np.ndarray, tri: np.ndarray):
    p = verts[tri]
    d1 = p[:, 1] - p[:, 0]
    d2 = p[:, 2] - p[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    assert np.all(det > 0)
    g1 = np.column_stack((d2[:, 1], -d2[:, 0])) / det[:, None]
    g2 = np.column_stack((-d1[:, 1], d1[:, 0])) / det[:, None]
    grad = np.stack((-g1 - g2, g1, g2), axis=1)
    return p, det, grad


def _to_csr(v, rows, cols, shape):
    i = np.broadcast_to(rows[:, :, None], v.shape).ravel()
    j = np.broadcast_to(cols[:, None, :], v.shape).ravel()
    return coo_matrix((v.ravel(), (i, j)), shape=shape).tocsr()


def assemble(
    tri,
    t6,
    verts,
    nodes,
    layout: str,
    mid: float,
    D: float,
    gamma: float = 0.0,
):
    """Assemble Stokes-Brinkman P2/P1 matrices with optional grad-div stabilization."""
    p, det, grad = _tri_grads(verts, tri)
    ne = len(p)
    Kxx = np.zeros((ne, 6, 6))
    Kyy = np.zeros((ne, 6, 6))
    Kxy = np.zeros((ne, 6, 6))
    Bx = np.zeros((ne, 3, 6))
    By = np.zeros((ne, 3, 6))

    drag = 0.0 if np.isinf(D) else 1.0
    visc = 1.0 if np.isinf(D) else D**2
    gd = gamma * visc  # scale grad-div with viscosity for consistent conditioning

    for bary, weight in quad():
        N = np.r_[bary * (2 * bary - 1), 4 * bary * np.roll(bary, -1)]
        gn = np.concatenate(
            (
                (4 * bary - 1)[None, :, None] * grad,
                4
                * (
                    bary[None, :, None] * np.roll(grad, -1, axis=1)
                    + np.roll(bary, -1)[None, :, None] * grad
                ),
            ),
            axis=1,
        )
        x, z = np.einsum("nki,k->in", p, bary)
        h, hp = wall(x, layout, mid)
        gx = gn[:, :, 0] - gn[:, :, 1] * (z * hp / h)[:, None]
        gy = gn[:, :, 1] / h[:, None]
        dw = weight * det * h / 2.0

        base = visc * (
            gx[:, :, None] * gx[:, None, :] + gy[:, :, None] * gy[:, None, :]
        ) + drag * np.outer(N, N)
        Kxx += dw[:, None, None] * (base + gd * gx[:, :, None] * gx[:, None, :])
        Kyy += dw[:, None, None] * (base + gd * gy[:, :, None] * gy[:, None, :])
        if gd != 0.0:
            Kxy += dw[:, None, None] * (gd * gx[:, :, None] * gy[:, None, :])
        Bx -= dw[:, None, None] * bary[None, :, None] * gx[:, None, :]
        By -= dw[:, None, None] * bary[None, :, None] * gy[:, None, :]

    nv = len(nodes)
    npres = len(verts)
    return (
        _to_csr(Kxx, t6, t6, (nv, nv)),
        _to_csr(Kyy, t6, t6, (nv, nv)),
        _to_csr(Kxy, t6, t6, (nv, nv)) if gd != 0.0 else None,
        _to_csr(Bx, tri, t6, (npres, nv)),
        _to_csr(By, tri, t6, (npres, nv)),
    )


def _exact_section_flux(u_col: np.ndarray, z_col: np.ndarray, h: float) -> tuple[float, np.ndarray]:
    """Exact integral of piecewise-quadratic P2 velocity on non-uniform z_col.

    Returns total full-channel flux (2 * int_0^h u dy) and cumulative streamfunction psi(z)
    on the upper half-channel [0, h] with psi(0)=0, psi(h)=flux/2.
    """
    m = (len(z_col) - 1) // 2
    psi = np.zeros(len(z_col))
    for j in range(m):
        z0, z1, z2 = z_col[2 * j], z_col[2 * j + 1], z_col[2 * j + 2]
        # Midpoint node is exact average of z0 and z2
        dz = (z2 - z0) * h
        u0, u1, u2 = u_col[2 * j], u_col[2 * j + 1], u_col[2 * j + 2]
        psi[2 * j + 1] = psi[2 * j] + (dz / 24.0) * (5.0 * u0 + 8.0 * u1 - u2)
        psi[2 * j + 2] = psi[2 * j] + (dz / 6.0) * (u0 + 4.0 * u1 + u2)
    return 2.0 * psi[-1], psi


def solve_hydro(
    n: int,
    m: int,
    layout: str,
    D: float = np.inf,
    mid: float = 0.675,
    cx: float = 0.72,
    cz: float = 0.35,
    lead_cluster: float = 0.75,
    gamma: float = 0.0,
    return_fields: bool = False,
):
    """Solve 2D Stokes-Brinkman problem and return comprehensive diagnostics."""
    tri, t6, verts, nodes, ids = build_mesh(n, m, cx=cx, cz=cz, lead_cluster=lead_cluster)
    Kxx, Kyy, Kxy, Bx, By = assemble(tri, t6, verts, nodes, layout, mid, D, gamma=gamma)
    nv = len(nodes)
    pp = len(verts)
    if Kxy is None:
        A = bmat([[Kxx, None, Bx.T], [None, Kyy, By.T], [Bx, By, None]], format="csr")
    else:
        A = bmat([[Kxx, Kxy, Bx.T], [Kxy.T, Kyy, By.T], [Bx, By, None]], format="csr")

    x, z = nodes.T
    inlet = np.isclose(x, 0.0)
    outlet = np.isclose(x, 8.4)
    ends = inlet | outlet
    wall_nodes = np.isclose(z, 1.0)
    axis = np.isclose(z, 0.0)

    U = np.zeros(A.shape[0])
    if np.isinf(D):
        U[:nv][ends] = 1.5 * (1.0 - z[ends] ** 2)
    else:
        kk = 0.5 / D
        U[:nv][ends] = (1.0 - np.cosh(kk * z[ends]) / np.cosh(kk)) / (
            1.0 - np.tanh(kk) / kk
        )

    fix = np.r_[ends | wall_nodes, ends | wall_nodes | axis, np.zeros(pp, dtype=bool)]
    fix[2 * nv] = True
    free = ~fix
    with threadpool_limits(1):
        U[free] = spsolve(A[free][:, free], -(A @ U)[free])

    u, v, phi = U[:nv], U[nv : 2 * nv], U[2 * nv :]

    # Elementwise exact quadrature diagnostics
    p, det, grad = _tri_grads(verts, tri)
    u_loc = u[t6]
    v_loc = v[t6]
    drag = 0.0 if np.isinf(D) else 1.0
    visc = 1.0 if np.isinf(D) else D**2

    e_drag = np.zeros(len(tri))
    e_visc = np.zeros(len(tri))
    e_sym = np.zeros(len(tri))
    e_div = np.zeros(len(tri))
    for bary, weight in quad():
        N = np.r_[bary * (2 * bary - 1), 4 * bary * np.roll(bary, -1)]
        gn = np.concatenate(
            (
                (4 * bary - 1)[None, :, None] * grad,
                4
                * (
                    bary[None, :, None] * np.roll(grad, -1, axis=1)
                    + np.roll(bary, -1)[None, :, None] * grad
                ),
            ),
            axis=1,
        )
        xq, zq = np.einsum("nki,k->in", p, bary)
        h, hp = wall(xq, layout, mid)
        gx = gn[:, :, 0] - gn[:, :, 1] * (zq * hp / h)[:, None]
        gy = gn[:, :, 1] / h[:, None]
        dw = weight * det * h / 2.0

        uq = u_loc @ N
        vq = v_loc @ N
        dudx = np.sum(gx * u_loc, axis=1)
        dudy = np.sum(gy * u_loc, axis=1)
        dvdx = np.sum(gx * v_loc, axis=1)
        dvdy = np.sum(gy * v_loc, axis=1)

        e_drag += 2.0 * dw * drag * (uq**2 + vq**2)
        e_visc += 2.0 * dw * visc * (dudx**2 + dudy**2 + dvdx**2 + dvdy**2)
        e_sym += 2.0 * dw * (
            drag * (uq**2 + vq**2)
            + visc * (2.0 * dudx**2 + 2.0 * dvdy**2 + (dudy + dvdx) ** 2)
        )
        e_div += 2.0 * dw * (dudx + dvdy) ** 2

    R_drag = float(e_drag.sum())
    R_visc = float(e_visc.sum())
    R_grad = R_drag + R_visc
    R_sym = float(e_sym.sum())
    div_l2 = float(np.sqrt(e_div.sum()))

    # Potential drop between inlet and outlet
    xv = verts[:, 0]
    phi_in = float(phi[np.isclose(xv, 0.0)].mean())
    phi_out = float(phi[np.isclose(xv, 8.4)].mean())
    R_phi = phi_in - phi_out

    # Cross-sectional fluxes and streamfunction
    xs = verts[ids[:, 0], 0]
    flux = np.zeros(len(xs))
    psi_grid = np.zeros((len(xs), 2 * m + 1))
    z_col_ref = None
    for k, x_sec in enumerate(xs):
        idx = np.flatnonzero(np.abs(x - x_sec) < 1e-11)
        idx = idx[np.argsort(z[idx])]
        h_sec = wall(np.array([x_sec]), layout, mid)[0][0]
        flux[k], psi_grid[k] = _exact_section_flux(u[idx], z[idx], h_sec)
        if z_col_ref is None:
            z_col_ref = z[idx]

    # Segment-by-segment dissipation
    xc = p[:, :, 0].mean(axis=1)
    seg_diss = []
    seg_drag = []
    seg_visc = []
    for x0, x1 in zip(EDGES[:-1], EDGES[1:]):
        msk = (xc >= x0) & (xc < x1)
        seg_diss.append(float((e_drag[msk] + e_visc[msk]).sum()))
        seg_drag.append(float(e_drag[msk].sum()))
        seg_visc.append(float(e_visc[msk].sum()))

    # Recirculation flux (max excess above half-channel flux 0.5)
    # Exclude exact throat columns to isolate true cavity eddies
    eddy_flux_pct = float(200.0 * max(0.0, psi_grid.max() - 0.5))

    res = dict(
        layout=layout,
        n=n,
        m=m,
        D=float(D),
        mid=mid,
        cx=cx,
        cz=cz,
        gamma=gamma,
        ndof=int(len(U)),
        R=R_grad,
        R_sym=R_sym,
        R_phi=R_phi,
        R_drag=R_drag,
        R_visc=R_visc,
        div_l2=div_l2,
        flux_in=float(flux[0]),
        flux_max_error=float(np.max(np.abs(flux - flux[0]))),
        flux_abs_error=float(np.max(np.abs(flux - 1.0))),
        weak_continuity=float(np.max(np.abs(Bx @ u + By @ v))),
        phi_max=float(phi.max()),
        phi_min=float(phi.min()),
        min_ux=float(u.min()),
        max_ux=float(u.max()),
        eddy_flux_pct=eddy_flux_pct,
        seg_diss=seg_diss,
        seg_drag=seg_drag,
        seg_visc=seg_visc,
    )
    if return_fields:
        xy = nodes.copy()
        xy[:, 1] *= wall(x, layout, mid)[0]
        res["fields"] = dict(
            xy=xy,
            verts_xy=np.column_stack((verts[:, 0], verts[:, 1] * wall(verts[:, 0], layout, mid)[0])),
            tri=tri,
            t6=t6,
            ux=u,
            uy=v,
            potential=phi,
            flux=flux,
            xs=xs,
            z_col=z_col_ref,
            psi_grid=psi_grid,
            elem_diss=e_drag + e_visc,
            elem_xc=xc,
        )
    return res


def solve_ohmic(
    n: int,
    m: int,
    layout: str,
    mid: float = 0.675,
    cx: float = 0.72,
    cz: float = 0.35,
    lead_cluster: float = 0.75,
    return_fields: bool = False,
):
    """Exact P2 finite-element Laplace solver for the D -> 0 Ohmic limit.

    Solves div(grad phi) = 0 with insulating walls (d_n phi = 0),
    symmetry axis (d_y phi = 0), phi(x=0) = 1, phi(x=8.4) = 0.
    Normalized resistance R = (Delta phi)^2 / P = 1 / (2 * int_{Omega+} |grad phi|^2 dA).
    """
    tri, t6, verts, nodes, ids = build_mesh(n, m, cx=cx, cz=cz, lead_cluster=lead_cluster)
    p, det, grad = _tri_grads(verts, tri)
    ne = len(p)
    Ke = np.zeros((ne, 6, 6))
    for bary, weight in quad():
        gn = np.concatenate(
            (
                (4 * bary - 1)[None, :, None] * grad,
                4
                * (
                    bary[None, :, None] * np.roll(grad, -1, axis=1)
                    + np.roll(bary, -1)[None, :, None] * grad
                ),
            ),
            axis=1,
        )
        xq, zq = np.einsum("nki,k->in", p, bary)
        h, hp = wall(xq, layout, mid)
        gx = gn[:, :, 0] - gn[:, :, 1] * (zq * hp / h)[:, None]
        gy = gn[:, :, 1] / h[:, None]
        dw = weight * det * h / 2.0
        Ke += dw[:, None, None] * (
            gx[:, :, None] * gx[:, None, :] + gy[:, :, None] * gy[:, None, :]
        )
    nv = len(nodes)
    K = _to_csr(Ke, t6, t6, (nv, nv))

    x = nodes[:, 0]
    inlet = np.isclose(x, 0.0)
    outlet = np.isclose(x, 8.4)
    phi = np.zeros(nv)
    phi[inlet] = 1.0
    phi[outlet] = 0.0
    free = ~(inlet | outlet)
    with threadpool_limits(1):
        phi[free] = spsolve(K[free][:, free], -(K @ phi)[free])

    G = float(2.0 * (phi @ (K @ phi)))  # total conductance for Delta phi = 1
    R = 1.0 / G

    res = dict(layout=layout, n=n, m=m, D=0.0, mid=mid, ndof=nv, R=R, conductance=G)
    if return_fields:
        xy = nodes.copy()
        xy[:, 1] *= wall(x, layout, mid)[0]
        res["fields"] = dict(xy=xy, tri=tri, t6=t6, potential=phi)
    return res


def find_crossover(
    n: int,
    m: int,
    mid: float = 0.675,
    D_lo: float = 0.35,
    D_hi: float = 0.42,
    cx: float = 0.72,
    cz: float = 0.35,
    lead_cluster: float = 0.75,
    gamma: float = 0.0,
    xtol: float = 1e-6,
):
    """Find exact root D* where R_A(D*) = R_B(D*) using Brent's method."""
    evals = []

    def f(D):
        rA = solve_hydro(n, m, "A", D, mid=mid, cx=cx, cz=cz, lead_cluster=lead_cluster, gamma=gamma)
        rB = solve_hydro(n, m, "B", D, mid=mid, cx=cx, cz=cz, lead_cluster=lead_cluster, gamma=gamma)
        delta = 100.0 * (rA["R"] / rB["R"] - 1.0)
        evals.append((D, rA["R"], rB["R"], delta))
        return delta

    D_star = brentq(f, D_lo, D_hi, xtol=xtol)
    return D_star, evals


if __name__ == "__main__":
    # Quick smoke test comparing uniform vs clustered at 24x16
    for label, cx, cz, lc in [("Uniform", 0.0, 0.0, 0.0), ("Clustered", 0.72, 0.35, 0.75)]:
        rA = solve_hydro(24, 16, "A", np.inf, cx=cx, cz=cz, lead_cluster=lc)
        rB = solve_hydro(24, 16, "B", np.inf, cx=cx, cz=cz, lead_cluster=lc)
        rS = solve_hydro(24, 16, "straight", np.inf, cx=cx, cz=cz, lead_cluster=lc)
        delta = 100.0 * (rA["R"] / rB["R"] - 1.0)
        print(
            f"{label:10s} 24x16 D=inf: RA={rA['R']:.6f}, R_sym={rA['R_sym']:.6f}, "
            f"Delta={delta:.6f}%, ||div||={rA['div_l2']:.4f}, fluxErr={rA['flux_max_error']:.2e}, "
            f"phi_max={rA['phi_max']:.2f}, straight_err={abs(rS['R']-100.8):.2e}"
        )
    oA = solve_ohmic(24, 16, "A")
    oB = solve_ohmic(24, 16, "B")
    oS = solve_ohmic(24, 16, "straight")
    print(
        f"Ohmic D=0  24x16: RA={oA['R']:.6f}, RB={oB['R']:.6f}, "
        f"Delta={100*(oA['R']/oB['R']-1):+.6f}%, straight={oS['R']:.10f} (exact 8.4)"
    )
