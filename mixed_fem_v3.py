"""Upgraded P2/P1 mixed FEM solver (v3) for 2D electron hydrodynamics:
- Supports arbitrary 6-module sequence strings (e.g., 'M_SS_M', 'SMSM__', any of the 48 permutations).
- Supports curved-wall Navier slip boundary conditions with dimensionless slip length
  lambda_b = l_b / W in [0, inf] (0 = no-slip, inf = perfect specular / no-stress),
  using the exact symmetric strain-rate tensor 2*eps(j):eps(v), orthogonal tangent-normal
  rotation for j.n = 0, and 5-point Gauss-Legendre 1D Robin wall friction integration.
- Computes exact Ohmic dissipation variance decomposition:
    R_drag = R_1D + R_var_u + R_trans_v
  for both Stokes-Brinkman (D > 0) and exact P2 Laplace Ohmic limit (D = 0).
- Exact straight-channel analytical validation for arbitrary (D, lambda_b).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix, bmat, eye, csr_matrix
from scipy.sparse.linalg import spsolve
from threadpoolctl import threadpool_limits

NAMED_LAYOUTS = {"A": "M_SS_M", "B": "SMSM__", "straight": "______"}
EDGES = np.r_[0.0, 3.0 + np.arange(7) * 0.4, 8.4]


def resolve_seq(layout: str) -> str:
    seq = NAMED_LAYOUTS.get(layout, layout)
    assert len(seq) == 6 and set(seq) <= {"S", "M", "_"}, f"Invalid layout: {layout}"
    return seq


def wall(x: np.ndarray, layout: str, mid: float = 0.675) -> tuple[np.ndarray, np.ndarray]:
    """Exact channel half-width h(x) and slope h'(x) for any 6-module sequence."""
    seq = resolve_seq(layout)
    x = np.asarray(x, dtype=float)
    pos = (x - 3.0) / 0.4
    seg = np.floor(pos).astype(int)
    amps = np.array([{"S": 0.65, "M": 1.0 - mid, "_": 0.0}[c] for c in seq])
    a = amps[np.clip(seg, 0, 5)] * ((seg >= 0) & (seg <= 5))
    angle = np.pi * (pos - seg)
    s, c = np.sin(angle), np.cos(angle)
    return (1.0 - a * s**4) / 2.0, -2.0 * a * np.pi / 0.4 * s**3 * c


def straight_exact(D: float, lambda_b: float = 0.0, L: float = 8.4) -> float:
    """Exact normalized resistance of a straight channel of length L for any (D, lambda_b)."""
    if D == 0.0:
        return L
    if np.isinf(D):
        if np.isinf(lambda_b):
            return 0.0
        return 12.0 * L / (1.0 + 6.0 * lambda_b)
    if np.isinf(lambda_b):
        return L
    k = 0.5 / D
    tk = np.tanh(k)
    denom = 1.0 - (tk / k) / (1.0 + 2.0 * lambda_b * k * tk)
    return L / denom


def inlet_profile(z: np.ndarray, D: float, lambda_b: float = 0.0) -> np.ndarray:
    """Exact fully-developed inlet/outlet axial velocity profile u(z) with unit full-channel flux."""
    z = np.asarray(z, dtype=float)
    if np.isinf(lambda_b):
        return np.ones_like(z)
    if np.isinf(D):
        return 1.5 * (1.0 - z**2 + 4.0 * lambda_b) / (1.0 + 6.0 * lambda_b)
    k = 0.5 / D
    # Numerically stable for small D (large k) using exp(-k*(1-z))
    if k > 30.0:
        # cosh(kz)/cosh(k) ~ exp(-k(1-z)), tanh(k) ~ 1
        c_ratio = np.exp(-k * (1.0 - z)) + np.exp(-k * (1.0 + z))
        A_cosh = 1.0 / (1.0 + 2.0 * lambda_b * k)
        return (1.0 - A_cosh * c_ratio) / (1.0 - A_cosh / k)
    ch = np.cosh(k)
    sh = np.sinh(k)
    A = 1.0 / (ch + 2.0 * lambda_b * k * sh)
    return (1.0 - A * np.cosh(k * z)) / (1.0 - A * sh / k)


def _cluster_center(s: np.ndarray, cx: float) -> np.ndarray:
    return (1.0 - cx) * s + cx * s**3


def _cluster_one_side(s: np.ndarray, c: float) -> np.ndarray:
    return (1.0 - c) * s + c * s**3


def build_mesh(n: int, m: int, cx: float = 0.72, cz: float = 0.40, lead_cluster: float = 0.75):
    """Build P2/P1 triangular mesh on [0, 8.4] x [0, 1] and return wall P2 edge list."""
    n_lead = max(6, n * 2)
    s_l = np.linspace(0.0, 1.0, n_lead, endpoint=False)
    x_l = 3.0 * (1.0 - _cluster_one_side(1.0 - s_l, lead_cluster))
    s_r = np.linspace(0.0, 1.0, n_lead, endpoint=False)
    x_r = 5.4 + 3.0 * _cluster_one_side(s_r, lead_cluster)
    mods = []
    s_m = np.linspace(-1.0, 1.0, n, endpoint=False)
    t_m = 0.5 * (1.0 + _cluster_center(s_m, cx))
    for i in range(6):
        mods.append(3.0 + 0.4 * i + 0.4 * t_m)
    x = np.r_[x_l, np.concatenate(mods), x_r, 8.4]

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

    # Identify top-wall P2 edges: [v_left, v_mid, v_right]
    top_v = ids[:, -1]
    edge_lookup = {(int(u0), int(u1)): len(vertices) + k for k, (u0, u1) in enumerate(unique)}
    wall_edges = np.array(
        [[top_v[i], edge_lookup[(min(top_v[i], top_v[i + 1]), max(top_v[i], top_v[i + 1]))], top_v[i + 1]]
         for i in range(len(top_v) - 1)],
        dtype=int,
    )
    return tri, t6, vertices, nodes, ids, wall_edges


def quad():
    yield np.ones(3) / 3.0, 0.225
    for a, b, w in [
        (0.059715871789770, 0.470142064105115, 0.132394152788506),
        (0.797426985353087, 0.101286507323456, 0.125939180544827),
    ]:
        for i in range(3):
            yield np.roll([a, b, b], i), w


# 5-point Gauss-Legendre on [-1, 1] for 1D wall Robin integration
_GL5_X, _GL5_W = np.polynomial.legendre.leggauss(5)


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
    wall_edges,
    layout: str,
    mid: float,
    D: float,
    lambda_b: float = 0.0,
    use_sym_stress: bool | None = None,
    gamma: float = 0.0,
):
    """Assemble Stokes-Brinkman P2/P1 matrices.

    When lambda_b > 0, symmetric strain-rate stress 2*beta*eps(j):eps(v) is mandatory
    so that the natural tangential traction equals 2*beta*(eps(j)n).t = -(beta/lambda_b)(j.t).
    """
    if use_sym_stress is None:
        use_sym_stress = lambda_b > 0.0

    p, det, grad = _tri_grads(verts, tri)
    ne = len(p)
    Kxx = np.zeros((ne, 6, 6))
    Kyy = np.zeros((ne, 6, 6))
    Kxy = np.zeros((ne, 6, 6))
    Bx = np.zeros((ne, 3, 6))
    By = np.zeros((ne, 3, 6))

    drag = 0.0 if np.isinf(D) else 1.0
    visc = 1.0 if np.isinf(D) else D**2
    gd = gamma * visc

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

        mass = drag * np.outer(N, N)
        gxx = gx[:, :, None] * gx[:, None, :]
        gyy = gy[:, :, None] * gy[:, None, :]
        if use_sym_stress:
            # 2*eps(j):eps(v) = 2*ux*wx + 2*vy*wy + (uy+vx)*(wy+wx)
            Kxx += dw[:, None, None] * (visc * (2.0 * gxx + gyy) + mass + gd * gxx)
            Kyy += dw[:, None, None] * (visc * (gxx + 2.0 * gyy) + mass + gd * gyy)
            Kxy += dw[:, None, None] * (
                visc * (gy[:, :, None] * gx[:, None, :]) + gd * (gx[:, :, None] * gy[:, None, :])
            )
        else:
            base = visc * (gxx + gyy) + mass
            Kxx += dw[:, None, None] * (base + gd * gxx)
            Kyy += dw[:, None, None] * (base + gd * gyy)
            if gd != 0.0:
                Kxy += dw[:, None, None] * (gd * gx[:, :, None] * gy[:, None, :])

        Bx -= dw[:, None, None] * bary[None, :, None] * gx[:, None, :]
        By -= dw[:, None, None] * bary[None, :, None] * gy[:, None, :]

    nv = len(nodes)
    npres = len(verts)
    Mxx = _to_csr(Kxx, t6, t6, (nv, nv))
    Myy = _to_csr(Kyy, t6, t6, (nv, nv))
    Mxy = _to_csr(Kxy, t6, t6, (nv, nv)) if (use_sym_stress or gd != 0.0) else csr_matrix((nv, nv))

    # Add 1D Robin slip friction (beta / lambda_b) * int_wall (j.t)(v.t) ds if 0 < lambda_b < inf
    Sxx = csr_matrix((nv, nv))
    Syy = csr_matrix((nv, nv))
    Sxy = csr_matrix((nv, nv))
    if lambda_b > 0.0 and not np.isinf(lambda_b):
        coeff = visc / lambda_b
        x_e = nodes[wall_edges, 0]  # (n_edges, 3): [x0, xm, x1]
        dx_half = 0.5 * (x_e[:, 2] - x_e[:, 0])
        x_mid = 0.5 * (x_e[:, 2] + x_e[:, 0])
        ne_w = len(wall_edges)
        exx = np.zeros((ne_w, 3, 3))
        eyy = np.zeros((ne_w, 3, 3))
        exy = np.zeros((ne_w, 3, 3))
        for xi, wi in zip(_GL5_X, _GL5_W):
            # 1D P2 shape functions on [-1, 1] for nodes (-1, 0, +1)
            phi1 = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi**2, 0.5 * xi * (xi + 1.0)])
            xq = x_mid + dx_half * xi
            _, hpq = wall(xq, layout, mid)
            inv_nrm = 1.0 / np.sqrt(1.0 + hpq**2)
            tx = inv_nrm
            ty = hpq * inv_nrm
            ds_w = wi * dx_half * np.sqrt(1.0 + hpq**2) * coeff
            pp1 = np.outer(phi1, phi1)
            exx += (ds_w * tx * tx)[:, None, None] * pp1[None, :, :]
            eyy += (ds_w * ty * ty)[:, None, None] * pp1[None, :, :]
            exy += (ds_w * tx * ty)[:, None, None] * pp1[None, :, :]
        Sxx = _to_csr(exx, wall_edges, wall_edges, (nv, nv))
        Syy = _to_csr(eyy, wall_edges, wall_edges, (nv, nv))
        Sxy = _to_csr(exy, wall_edges, wall_edges, (nv, nv))

    return (
        Mxx + Sxx,
        Myy + Syy,
        Mxy + Sxy,
        _to_csr(Bx, tri, t6, (npres, nv)),
        _to_csr(By, tri, t6, (npres, nv)),
        (Sxx, Syy, Sxy),
    )


def _exact_section_flux(u_col: np.ndarray, z_col: np.ndarray, h: float) -> tuple[float, np.ndarray]:
    m = (len(z_col) - 1) // 2
    psi = np.zeros(len(z_col))
    for j in range(m):
        dz = (z_col[2 * j + 2] - z_col[2 * j]) * h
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
    lambda_b: float = 0.0,
    cx: float = 0.72,
    cz: float = 0.40,
    lead_cluster: float = 0.75,
    gamma: float = 0.0,
    use_sym_stress: bool | None = None,
    return_fields: bool = False,
):
    """Solve 2D Stokes-Brinkman problem with arbitrary Navier slip length lambda_b = l_b/W."""
    if use_sym_stress is None:
        use_sym_stress = lambda_b > 0.0

    tri, t6, verts, nodes, ids, wall_edges = build_mesh(n, m, cx=cx, cz=cz, lead_cluster=lead_cluster)
    Kxx, Kyy, Kxy, Bx, By, (Sxx, Syy, Sxy) = assemble(
        tri, t6, verts, nodes, wall_edges, layout, mid, D,
        lambda_b=lambda_b, use_sym_stress=use_sym_stress, gamma=gamma,
    )
    nv = len(nodes)
    pp = len(verts)
    A = bmat([[Kxx, Kxy, Bx.T], [Kxy.T, Kyy, By.T], [Bx, By, None]], format="csr")

    x, z = nodes.T
    inlet = np.isclose(x, 0.0)
    outlet = np.isclose(x, 8.4)
    ends = inlet | outlet
    wall_nodes = np.isclose(z, 1.0)
    axis = np.isclose(z, 0.0)

    if lambda_b == 0.0:
        U = np.zeros(A.shape[0])
        U[:nv][ends] = inlet_profile(z[ends], D, 0.0)
        fix = np.r_[ends | wall_nodes, ends | wall_nodes | axis, np.zeros(pp, dtype=bool)]
        fix[2 * nv] = True
        free = ~fix
        with threadpool_limits(1):
            U[free] = spsolve(A[free][:, free], -(A @ U)[free])
    else:
        # Rotate interior wall nodes (wall_nodes & ~ends) into (j_t, j_n) so j_n = 0 strongly!
        w_int = np.flatnonzero(wall_nodes & ~ends)
        _, hp_w = wall(x[w_int], layout, mid)
        inv_nrm = 1.0 / np.sqrt(1.0 + hp_w**2)
        tx = inv_nrm
        ty = hp_w * inv_nrm
        nx = -ty
        ny = tx

        # Build sparse orthogonal rotation matrix R_rot (U = R_rot @ U_tilde)
        ntot = 2 * nv + pp
        rows = []
        cols = []
        vals = []
        is_w = np.zeros(nv, dtype=bool)
        is_w[w_int] = True
        non_w = np.flatnonzero(~is_w)
        # Identity on non-wall u, v and all pressure DOFs
        rows.extend([non_w, nv + non_w, 2 * nv + np.arange(pp)])
        cols.extend([non_w, nv + non_w, 2 * nv + np.arange(pp)])
        vals.extend([np.ones(len(non_w)), np.ones(len(non_w)), np.ones(pp)])
        # On wall nodes: u = tx * jt + nx * jn, v = ty * jt + ny * jn
        # where jt sits at index w_int and jn sits at index nv + w_int
        rows.extend([w_int, w_int, nv + w_int, nv + w_int])
        cols.extend([w_int, nv + w_int, w_int, nv + w_int])
        vals.extend([tx, nx, ty, ny])
        R_rot = coo_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(ntot, ntot),
        ).tocsr()

        A_rot = R_rot.T @ A @ R_rot
        U_tilde = np.zeros(ntot)
        U_tilde[:nv][ends] = inlet_profile(z[ends], D, lambda_b)
        # Fix: ends (both u,v), wall normal j_n (nv + w_int), axis v (nv + axis), one pressure DOF
        fix = np.r_[ends, ends | wall_nodes | axis, np.zeros(pp, dtype=bool)]
        fix[2 * nv] = True
        free = ~fix
        with threadpool_limits(1):
            U_tilde[free] = spsolve(A_rot[free][:, free], -(A_rot @ U_tilde)[free])
        U = R_rot @ U_tilde

    u, v, phi = U[:nv], U[nv : 2 * nv], U[2 * nv :]

    # Elementwise exact quadrature diagnostics including Ohmic variance decomposition!
    p, det, grad = _tri_grads(verts, tri)
    u_loc = u[t6]
    v_loc = v[t6]
    drag = 0.0 if np.isinf(D) else 1.0
    visc = 1.0 if np.isinf(D) else D**2

    e_drag = np.zeros(len(tri))
    e_1d = np.zeros(len(tri))
    e_var_u = np.zeros(len(tri))
    e_trans_v = np.zeros(len(tri))
    e_visc_grad = np.zeros(len(tri))
    e_visc_sym = np.zeros(len(tri))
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
        u_mean = 0.5 / h  # I / (2*h(x)) with I = 1
        dudx = np.sum(gx * u_loc, axis=1)
        dudy = np.sum(gy * u_loc, axis=1)
        dvdx = np.sum(gx * v_loc, axis=1)
        dvdy = np.sum(gy * v_loc, axis=1)

        e_drag += 2.0 * dw * drag * (uq**2 + vq**2)
        e_1d += 2.0 * dw * drag * (u_mean**2)
        e_var_u += 2.0 * dw * drag * ((uq - u_mean) ** 2)
        e_trans_v += 2.0 * dw * drag * (vq**2)
        e_visc_grad += 2.0 * dw * visc * (dudx**2 + dudy**2 + dvdx**2 + dvdy**2)
        e_visc_sym += 2.0 * dw * visc * (2.0 * dudx**2 + 2.0 * dvdy**2 + (dudy + dvdx) ** 2)
        e_div += 2.0 * dw * (dudx + dvdy) ** 2

    R_drag = float(e_drag.sum())
    R_1d = float(e_1d.sum())
    R_var_u = float(e_var_u.sum())
    R_trans_v = float(e_trans_v.sum())
    R_visc_grad = float(e_visc_grad.sum())
    R_visc_sym = float(e_visc_sym.sum())
    R_slip = float(2.0 * (u @ (Sxx @ u) + 2.0 * (u @ (Sxy @ v)) + v @ (Syy @ v)))
    div_l2 = float(np.sqrt(e_div.sum()))

    R_visc_bulk = R_visc_sym if use_sym_stress else R_visc_grad
    R_tot = R_drag + R_visc_bulk + R_slip

    xv = verts[:, 0]
    phi_in = float(phi[np.isclose(xv, 0.0)].mean())
    phi_out = float(phi[np.isclose(xv, 8.4)].mean())
    R_phi = phi_in - phi_out

    # Flux and streamfunction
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

    # Segment breakdown
    xc = p[:, :, 0].mean(axis=1)
    seg_tot = []
    seg_var_u = []
    seg_trans_v = []
    seg_visc = []
    e_visc_eff = e_visc_sym if use_sym_stress else e_visc_grad
    for x0, x1 in zip(EDGES[:-1], EDGES[1:]):
        msk = (xc >= x0) & (xc < x1)
        seg_tot.append(float((e_drag[msk] + e_visc_eff[msk]).sum()))
        seg_var_u.append(float(e_var_u[msk].sum()))
        seg_trans_v.append(float(e_trans_v[msk].sum()))
        seg_visc.append(float(e_visc_eff[msk].sum()))

    eddy_flux_pct = float(200.0 * max(0.0, psi_grid.max() - 0.5))

    res = dict(
        layout=resolve_seq(layout),
        n=n,
        m=m,
        D=float(D),
        mid=mid,
        lambda_b=float(lambda_b),
        ndof=int(len(U)),
        R=R_tot,
        R_phi=R_phi,
        R_drag=R_drag,
        R_1d=R_1d,
        R_var_u=R_var_u,
        R_trans_v=R_trans_v,
        R_visc_bulk=R_visc_bulk,
        R_visc_grad=R_visc_grad,
        R_visc_sym=R_visc_sym,
        R_slip=R_slip,
        div_l2=div_l2,
        flux_in=float(flux[0]),
        flux_max_error=float(np.max(np.abs(flux - flux[0]))),
        weak_continuity=float(np.max(np.abs(Bx @ u + By @ v))),
        phi_max=float(phi.max()),
        phi_min=float(phi.min()),
        min_ux=float(u.min()),
        max_ux=float(u.max()),
        eddy_flux_pct=eddy_flux_pct,
        seg_tot=seg_tot,
        seg_var_u=seg_var_u,
        seg_trans_v=seg_trans_v,
        seg_visc=seg_visc,
    )
    if return_fields:
        xy = nodes.copy()
        xy[:, 1] *= wall(x, layout, mid)[0]
        res["fields"] = dict(
            xy=xy,
            tri=tri,
            t6=t6,
            ux=u,
            uy=v,
            potential=phi,
            flux=flux,
            xs=xs,
            z_col=z_col_ref,
            psi_grid=psi_grid,
            elem_var_u=e_var_u,
            elem_trans_v=e_trans_v,
            elem_visc=e_visc_eff,
            elem_xc=xc,
        )
    return res


def solve_ohmic(
    n: int,
    m: int,
    layout: str,
    mid: float = 0.675,
    cx: float = 0.72,
    cz: float = 0.40,
    lead_cluster: float = 0.75,
):
    """Exact P2 Laplace solver for D = 0 with full Ohmic variance decomposition."""
    tri, t6, verts, nodes, ids, _ = build_mesh(n, m, cx=cx, cz=cz, lead_cluster=lead_cluster)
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

    G = float(2.0 * (phi @ (K @ phi)))
    R = 1.0 / G

    # Compute exact unit-current j = -grad(phi) / G variance decomposition
    phi_loc = phi[t6]
    e_1d = np.zeros(ne)
    e_var_u = np.zeros(ne)
    e_trans_v = np.zeros(ne)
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
        uq = -np.sum(gx * phi_loc, axis=1) / G
        vq = -np.sum(gy * phi_loc, axis=1) / G
        u_mean = 0.5 / h
        e_1d += 2.0 * dw * (u_mean**2)
        e_var_u += 2.0 * dw * ((uq - u_mean) ** 2)
        e_trans_v += 2.0 * dw * (vq**2)

    return dict(
        layout=resolve_seq(layout),
        n=n,
        m=m,
        D=0.0,
        mid=mid,
        ndof=nv,
        R=R,
        R_drag=R,
        R_1d=float(e_1d.sum()),
        R_var_u=float(e_var_u.sum()),
        R_trans_v=float(e_trans_v.sum()),
    )


def find_crossover_slip(
    n: int,
    m: int,
    mid: float = 0.675,
    lambda_b: float = 0.0,
    D_lo: float = 0.05,
    D_hi: float = 2.0,
    xtol: float = 1e-5,
):
    def f(D):
        rA = solve_hydro(n, m, "A", D, mid=mid, lambda_b=lambda_b)
        rB = solve_hydro(n, m, "B", D, mid=mid, lambda_b=lambda_b)
        return 100.0 * (rA["R"] / rB["R"] - 1.0)

    fa, fb = f(D_lo), f(D_hi)
    if fa * fb > 0:
        return None, fa, fb
    return float(brentq(f, D_lo, D_hi, xtol=xtol)), fa, fb


if __name__ == "__main__":
    print("=== Straight-channel analytical benchmark across (D, lambda_b) ===")
    for D in [0.25, 0.5, np.inf]:
        for lb in [0.0, 0.05, 0.2, 1.0, np.inf]:
            rS = solve_hydro(24, 16, "straight", D, lambda_b=lb)
            ex = straight_exact(D, lb)
            err = abs(rS["R"] - ex) / max(1.0, ex)
            print(f"  D={str(D):>4s}, lb={str(lb):>4s}: num={rS['R']:10.6f}, R_phi={rS['R_phi']:10.6f}, exact={ex:10.6f}, err={err:.2e}")

    print("\n=== Curved-wall Layout A power-balance self-test (R_tot vs R_phi) ===")
    for D in [0.25, np.inf]:
        for lb in [0.0, 0.05, 0.2, 1.0, np.inf]:
            rA = solve_hydro(24, 16, "A", D, lambda_b=lb)
            rB = solve_hydro(24, 16, "B", D, lambda_b=lb)
            dl = 100.0 * (rA["R"] / rB["R"] - 1.0)
            p_err = abs(rA["R"] - rA["R_phi"]) / rA["R"]
            v_err = abs(rA["R_drag"] - (rA["R_1d"] + rA["R_var_u"] + rA["R_trans_v"])) if not np.isinf(D) else 0.0
            print(
                f"  D={str(D):>4s}, lb={str(lb):>4s}: RA={rA['R']:9.5f}, R_phi={rA['R_phi']:9.5f} (rel={p_err:.1e}), "
                f"Delta={dl:+.5f}%, eddyA={rA['eddy_flux_pct']:.3f}%, var_check={v_err:.1e}"
            )
