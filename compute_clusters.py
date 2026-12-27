#!/usr/bin/env python3
"""Deterministic finite spherical jellium cluster & bulk plasmon benchmark
for PC-1946 (OF-SH-QHT vs exact Sternheimer TDKS-ALDA and static QHT baselines).
Atomic units: hbar = m_e = e = 4*pi*eps_0 = 1, E_h = 27.211386245988 eV.
"""
import json
import math
import pathlib
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import minimize

HA_EV = 27.211386245988
RS_NA = 4.0

CLUSTERS = [
    (8,  ((0, 1, 2), (1, 1, 6))),
    (20, ((0, 1, 2), (1, 1, 6), (0, 2, 2), (2, 1, 10))),
    (40, ((0, 1, 2), (1, 1, 6), (0, 2, 2), (2, 1, 10), (1, 2, 6), (3, 1, 14))),
    # Closed-shell jellium magic number 92: 1s2 1p6 1d10 2s2 1f14 2p6 1g18 2d10 3s2 1h22
    (92, ((0, 1, 2), (1, 1, 6), (0, 2, 2), (2, 1, 10), (1, 2, 6), (3, 1, 14),
          (2, 2, 10), (0, 3, 2), (4, 1, 18), (5, 1, 22))),
]


def exc_vxc_pz(n):
    """Dirac exchange + Perdew-Zunger (1981) LDA correlation energy/atom and potential."""
    ns = np.maximum(n, 1e-30)
    cx = 0.75 * (3.0 / np.pi) ** (1.0 / 3.0)
    ex = -cx * ns ** (1.0 / 3.0)
    vx = -(4.0 / 3.0) * cx * ns ** (1.0 / 3.0)
    rs = (3.0 / (4.0 * np.pi * ns)) ** (1.0 / 3.0)
    ec = np.empty_like(rs)
    vc = np.empty_like(rs)
    m = rs >= 1.0
    if np.any(m):
        g, b1, b2 = -0.1423, 1.0529, 0.3334
        sr = np.sqrt(rs[m])
        d = 1.0 + b1 * sr + b2 * rs[m]
        ec[m] = g / d
        vc[m] = ec[m] * (1.0 + (7.0 / 6.0) * b1 * sr + (4.0 / 3.0) * b2 * rs[m]) / d
    m2 = ~m
    if np.any(m2):
        A, B, C, D = 0.0311, -0.048, 0.0020, -0.0116
        lr = np.log(rs[m2])
        ec[m2] = A * lr + B + C * rs[m2] * lr + D * rs[m2]
        vc[m2] = A * lr + (B - A / 3.0) + (2.0 / 3.0) * C * rs[m2] * lr + (2.0 * D - C) / 3.0 * rs[m2]
    return ex + ec, vx + vc


def vxc_pz(n):
    return exc_vxc_pz(n)[1]


def fxc_pz(n):
    ns = np.maximum(n, 1e-30)
    h = 1e-5
    return (vxc_pz(ns * np.exp(h)) - vxc_pz(ns * np.exp(-h))) / (2.0 * h * ns)


def build_coulomb_l0_matrix(r, dr):
    """Exact symmetric L=0 Hartree matrix: V_H[i] = sum_j H0[i, j] * n[j]."""
    rc = r[:, None]
    rr = r[None, :]
    return 4.0 * np.pi * (rr ** 2 * dr) / np.maximum(rc, rr)


def solve_ks_jellium(Ne, shells, rs=RS_NA, pad=18.0, dr_target=0.18):
    R = rs * Ne ** (1.0 / 3.0)
    Rmax = R + pad
    N = int(round(Rmax / dr_target))
    dr = Rmax / N
    r = np.arange(1, N + 1) * dr
    H0 = build_coulomb_l0_matrix(r, dr)
    n_bulk = 3.0 / (4.0 * np.pi * rs ** 3)
    n_plus = n_bulk * (r <= R).astype(float)
    n_plus *= Ne / (4.0 * np.pi * np.sum(r ** 2 * n_plus) * dr)
    v_ext = -(H0 @ n_plus)

    n = n_plus.copy()
    kd = np.full(N, 1.0 / dr ** 2)
    ke = np.full(N - 1, -0.5 / dr ** 2)
    max_l = max(l for l, _, _ in shells)
    max_n = max(ni for _, ni, _ in shells)
    # Anderson mixing (m=6) to prevent charge sloshing in large metallic spheres (e.g. Na_92)
    hist_x = []
    hist_f = []
    beta = 0.20
    for it in range(300):
        vtot = v_ext + (H0 @ n) + vxc_pz(n)
        ev, ec = {}, {}
        for l in range(max_l + 1):
            w, v = eigh_tridiagonal(kd + 0.5 * l * (l + 1) / r ** 2 + vtot, ke,
                                    select='i', select_range=(0, max_n + 1))
            ev[l], ec[l] = w, v
        n_new = np.zeros(N)
        occs = []
        for l, ni, occ in shells:
            u = ec[l][:, ni - 1]
            u = u / np.sqrt(np.sum(u ** 2) * dr)
            n_new += occ * u ** 2 / (4.0 * np.pi * r ** 2)
            occs.append((l, float(ev[l][ni - 1]), occ, u))
        f_cur = n_new - n
        err = float(np.max(np.abs(f_cur)))
        if err < 1e-11:
            n = n_new
            break
        hist_x.append(n.copy())
        hist_f.append(f_cur.copy())
        if len(hist_x) > 6:
            hist_x.pop(0)
            hist_f.pop(0)
        if len(hist_x) == 1:
            n = np.maximum(n + beta * f_cur, 1e-30)
        else:
            m = len(hist_x) - 1
            dF = np.column_stack([hist_f[k + 1] - hist_f[k] for k in range(m)])
            dX = np.column_stack([hist_x[k + 1] - hist_x[k] for k in range(m)])
            gamma, *_ = np.linalg.lstsq(dF, hist_f[-1], rcond=1e-12)
            n_next = (hist_x[-1] - dX @ gamma) + beta * (hist_f[-1] - dF @ gamma)
            if not np.all(np.isfinite(n_next)) or np.min(n_next) < -1e-6:
                n = np.maximum(n + beta * f_cur, 1e-30)
                hist_x.clear()
                hist_f.clear()
            else:
                n = np.maximum(n_next, 1e-30)
    assert err < 1e-10, f"KS-LDA Na_{Ne} failed to converge: err={err:.2e}"
    vks = v_ext + (H0 @ n) + vxc_pz(n)
    return r, dr, n, v_ext, vks, occs, R, it + 1, err


def solve_of_ground_state(r, dr, v_ext, H0, Ne, lam_w=1.0):
    """Purely orbital-free TF + lam_w * vW + LDA ground state via exact variational minimization.
    Uses u(r) = sqrt(4*pi) * r * sqrt(n(r)) so int u^2 dr = Ne and discrete energy/gradient match identically.
    """
    N = len(r)
    cTF = 0.3 * (3.0 * np.pi ** 2) ** (2.0 / 3.0)
    R = RS_NA * Ne ** (1.0 / 3.0)
    n_init = (3.0 / (4.0 * np.pi * RS_NA ** 3)) / (1.0 + np.exp((r - R) / 1.0))
    u0 = np.sqrt(4.0 * np.pi) * r * np.sqrt(n_init)
    u0 *= np.sqrt(Ne / (np.sum(u0 ** 2) * dr))
    # Exact discrete kinetic matrix K_u = lam_w * (-0.5 * d^2/dr^2) with Dirichlet BCs at 0 and Rmax+dr
    kd = np.full(N, lam_w / dr ** 2)
    ke = np.full(N - 1, -0.5 * lam_w / dr ** 2)
    w_vol = 4.0 * np.pi * r ** 2 * dr
    # Symmetric Hartree matrix in n: E_H = 0.5 * sum_i w_vol[i] * n[i] * (H0 @ n)[i]
    # Note w_vol[i] * H0[i, j] IS symmetric!
    H0_sym = w_vol[:, None] * H0

    def obj(x):
        nrm2 = np.sum(x ** 2) * dr
        nrm = math.sqrt(nrm2)
        u = math.sqrt(Ne) * x / nrm
        n = u ** 2 / (4.0 * np.pi * r ** 2)
        # Kinetic term: 0.5 * u^T K_u u * dr (since kd = lam_w/dr^2 = 2 * lam_w/(2*dr^2))
        Ku = kd * u
        Ku[:-1] += ke * u[1:]
        Ku[1:] += ke * u[:-1]
        T_w = 0.5 * np.sum(u * Ku) * dr
        ns = np.maximum(n, 1e-30)
        T_tf = np.sum(w_vol * cTF * ns ** (5.0 / 3.0))
        vH = H0 @ n
        E_H = 0.5 * np.sum(w_vol * n * vH)
        E_ext = np.sum(w_vol * v_ext * n)
        exc, vxc = exc_vxc_pz(n)
        E_xc = np.sum(w_vol * n * exc)
        E = float(T_w + T_tf + E_H + E_ext + E_xc)
        # Exact derivative dE/du_i (note w_vol[i] * dn_i/du_i = 2 * u_i * dr)
        veff = (5.0 / 3.0) * cTF * ns ** (2.0 / 3.0) + vH + v_ext + vxc
        gu = (Ku + 2.0 * veff * u) * dr
        # Wait: verify dT_w/du_i = Ku_i * dr (exact for symmetric K_u!)
        # Project onto constant-norm sphere: d(u_j)/d(x_i) = (sqrt(Ne)/nrm)*(delta_ij - x_j x_i dr / nrm2)
        mu = np.sum(x * gu) * dr / nrm2
        gx = (math.sqrt(Ne) / nrm) * (gu - mu * x)
        return E, gx

    res = minimize(obj, u0, jac=True, method='L-BFGS-B',
                   options={'gtol': 1e-10, 'ftol': 1e-15, 'maxiter': 800})
    u = math.sqrt(Ne) * np.abs(res.x) / math.sqrt(np.sum(res.x ** 2) * dr)
    n = u ** 2 / (4.0 * np.pi * r ** 2)
    return n, int(res.nit), float(res.fun), float(np.max(np.abs(res.jac)))


def build_stieltjes_quad(M=24):
    """Exact Gauss-Legendre quadrature for rho_0(s) on (0, 1)."""
    x, w = np.polynomial.legendre.leggauss(M)
    s = 0.5 * (x + 1.0)
    ds = 0.5 * w
    a = 1.0 - s * np.arctanh(s)
    b = 0.5 * np.pi * s
    rho0 = s / (2.0 * (a ** 2 + b ** 2))
    wj = (2.0 * rho0 / s) * ds
    return s, wj


def build_weighted_lap_l1(r, dr, weight):
    """Symmetric positive-definite L=1 operator -div(w grad) + 2w/r^2 in psi = r*sqrt(dr)*phi basis."""
    N = len(r)
    wh = 0.5 * (weight[:-1] + weight[1:])
    rh2 = (r[:-1] + 0.5 * dr) ** 2
    M = np.zeros((N, N))
    a = 1.0 / (r * np.sqrt(dr))
    c = wh * rh2 / dr
    idx = np.arange(N - 1)
    M[idx, idx] += c * a[:-1] * a[:-1]
    M[idx + 1, idx + 1] += c * a[1:] * a[1:]
    M[idx, idx + 1] -= c * a[:-1] * a[1:]
    M[idx + 1, idx] -= c * a[:-1] * a[1:]
    M[np.arange(N), np.arange(N)] += 2.0 * weight / r ** 2
    M[0, 0] += weight[0] * (0.5 * dr) ** 2 / dr * a[0] * a[0]
    return M


def build_exact_discrete_DW_G(r, dr, n0, vF):
    """Discrete factorization (DW, G) guaranteeing FW - C^T (G^T G)^+ C = DW^T (I - P_G) DW >= 0."""
    N = len(r)
    sqn = np.sqrt(n0)
    svF = np.sqrt(vF)
    wh_n = 0.5 * (n0[:-1] + n0[1:])
    wh_v = 0.5 * (vF[:-1] + vF[1:])
    rh2 = (r[:-1] + 0.5 * dr) ** 2
    DW = np.zeros((2 * N, N))
    G = np.zeros((2 * N, N))
    sf = np.sqrt(rh2 / dr)
    idx = np.arange(N - 1)
    fn = 0.5 * np.sqrt(wh_n) * sf
    DW[idx, idx] = -fn / (sqn[:-1] * r[:-1] * np.sqrt(dr))
    DW[idx, idx + 1] = fn / (sqn[1:] * r[1:] * np.sqrt(dr))
    fv = np.sqrt(wh_v) * sf
    G[idx, idx] = -fv * svF[:-1] / (r[:-1] * np.sqrt(dr))
    G[idx, idx + 1] = fv * svF[1:] / (r[1:] * np.sqrt(dr))
    sf0 = np.sqrt((0.5 * dr) ** 2 / dr)
    DW[N - 1, 0] = 0.5 * np.sqrt(n0[0]) * sf0 / (sqn[0] * r[0] * np.sqrt(dr))
    G[N - 1, 0] = np.sqrt(vF[0]) * sf0 * svF[0] / (r[0] * np.sqrt(dr))
    j = np.arange(N)
    DW[N + j, j] = 0.5 * np.sqrt(2.0) / r
    G[N + j, j] = np.sqrt(2.0) * vF / r
    return DW.T @ DW, G.T @ G, G.T @ DW


def solve_rpa_alda(r, dr, n0, vks, occs, omegas_ev, eta_ev):
    """Exact Sternheimer radial L=1 TDKS-ALDA dipole polarizability."""
    N = len(r)
    rc = r[:, None]
    rr = r[None, :]
    K_mat = (4.0 * np.pi / 3.0) * (np.minimum(rc, rr) / np.maximum(rc, rr) ** 2) * rr ** 2 * dr + np.diag(fxc_pz(n0))
    eye = np.eye(N, dtype=complex)
    alphas = np.empty(len(omegas_ev), dtype=complex)
    off = np.full(N - 1, -0.5 / dr ** 2, dtype=complex)
    for k, w_ev in enumerate(omegas_ev):
        z = (w_ev + 1j * eta_ev) / HA_EV
        chi_s = np.zeros((N, N), dtype=complex)
        for l, eps, occ, u in occs:
            wp = (occ / (2.0 * l + 1.0)) / (4.0 * np.pi * r ** 2)
            for lp in ([l + 1] + ([l - 1] if l > 0 else [])):
                cl = (l + 1) if lp == l + 1 else l
                db = 1.0 / dr ** 2 + 0.5 * lp * (lp + 1) / r ** 2 + vks
                for sgn in (+1, -1):
                    ab = np.zeros((3, N), dtype=complex)
                    ab[0, 1:] = off
                    ab[1, :] = db - (eps + sgn * z)
                    ab[2, :-1] = off
                    sol = solve_banded((1, 1), ab, np.diag(u.astype(complex)),
                                       overwrite_ab=True, overwrite_b=True)
                    chi_s += -(wp * cl * u)[:, None] * sol
        n1 = np.linalg.solve(eye - chi_s @ K_mat, chi_s @ r)
        alphas[k] = -np.sum((4.0 * np.pi / 3.0) * r ** 3 * n1) * dr
    return alphas


def solve_of_models(r, dr, n0, omegas_ev, eta_ev, M=24, cW2=0.9, models=None):
    if models is None:
        models = ("TF", "TF_1/9vW", "TF_1vW", "9/5TF_1vW", "OF_SH_QHT")
    N = len(r)
    rc = r[:, None]
    rr = r[None, :]
    K_psi = (4.0 * np.pi / 3.0) * (np.minimum(rc, rr) / np.maximum(rc, rr) ** 2) * (rc * rr * dr) + np.diag(fxc_pz(n0))
    ns = np.maximum(n0, 1e-24)
    vF = (3.0 * np.pi ** 2 * ns) ** (1.0 / 3.0)
    sqn = np.sqrt(ns)
    L0 = build_weighted_lap_l1(r, dr, ns)
    evL, UL = np.linalg.eigh(L0)
    S0 = (sqn[:, None] * ((UL / np.maximum(evL, 1e-30)) @ UL.T)) * sqn[None, :]
    K_rho = (sqn[:, None] * K_psi) * sqn[None, :]
    v_rho = sqn * r * r * np.sqrt(dr)
    F_TF = np.diag(vF ** 2 / 3.0)

    # Regularized ground-state-Schrodinger vW operator for static models; exact discrete factorization for OF_SH_QHT
    FW, GG, C = build_exact_discrete_DW_G(r, dr, ns, vF)
    evG, UG = np.linalg.eigh(GG)
    evG = np.maximum(evG, 0.0)
    UC = UG.T @ C
    evG_pos = np.where(evG > 1e-28, evG, 1e-28)
    schur_min = float(np.min(np.linalg.eigvalsh(FW - UC.T @ (UC / evG_pos[:, None]))))

    # Also build Schrodinger form for comparison
    AF = build_weighted_lap_l1(r, dr, vF ** 2)
    evAF, UAF = np.linalg.eigh(AF)
    evAF = np.maximum(evAF, 0.0)
    s_nodes, w_nodes = build_stieltjes_quad(M=M)
    UV = UAF.T * vF[None, :]

    out = {m: np.empty(len(omegas_ev), dtype=complex) for m in models}
    for k, w_ev in enumerate(omegas_ev):
        z = (w_ev + 1j * eta_ev) / HA_EV
        z2 = z * z
        m_vec = np.sum((w_nodes[:, None] / 3.0) * (z2 / (z2 - (s_nodes[:, None] ** 2) * evAF[None, :])), axis=0)
        mw_vec = (8.0 / 9.0) * (cW2 / (z2 - cW2 * evG))
        FT_dTF = (UV.T * m_vec[None, :]) @ UV
        FT_dW = (8.0 / 9.0) * FW + (UC.T * mw_vec[None, :]) @ UC
        for name in models:
            if name == "TF":
                FT = F_TF
            elif name == "TF_1/9vW":
                FT = F_TF + (1.0 / 9.0) * FW
            elif name == "TF_1vW":
                FT = F_TF + FW
            elif name == "9/5TF_1vW":
                FT = 1.8 * F_TF + FW
            elif name == "OF_SH_QHT":
                FT = F_TF + (1.0 / 9.0) * FW + FT_dTF + FT_dW
            else:
                raise ValueError(name)
            rho = np.linalg.solve(S0 * z2 - FT - K_rho, v_rho)
            out[name][k] = -(4.0 * np.pi / 3.0) * np.dot(v_rho, rho)
    return out, schur_min


def spectrum_metrics(omegas_ev, alpha):
    om = omegas_ev / HA_EV
    S = om * alpha.imag
    area = float(np.trapezoid(S, omegas_ev))
    Smax = float(np.max(S))
    i_peak = int(np.argmax(S))
    above = np.where(S >= 0.5 * Smax)[0]
    fwhm = float(omegas_ev[above[-1]] - omegas_ev[above[0]]) if len(above) > 1 else 0.0
    w_mean = float(np.trapezoid(omegas_ev * S, omegas_ev) / area)
    w_std = float(math.sqrt(max(0.0, np.trapezoid((omegas_ev - w_mean) ** 2 * S, omegas_ev) / area)))
    fsum = float(np.trapezoid((2.0 / np.pi) * S, om))
    return {
        "peak_eV": round(float(omegas_ev[i_peak]), 4),
        "fwhm_eV": round(fwhm, 4),
        "centroid_eV": round(w_mean, 4),
        "rms_width_eV": round(w_std, 4),
        "alpha_0p5_a03": round(float(alpha[0].real), 3),
        "fsum_0p5_to_6p0": round(fsum, 4),
    }


def bulk_plasmon_table():
    n0 = 3.0 / (4.0 * np.pi * RS_NA ** 3)
    kF = (3.0 * np.pi ** 2 * n0) ** (1.0 / 3.0)
    wp = math.sqrt(4.0 * np.pi * n0)
    s_nodes, w_nodes = build_stieltjes_quad(M=48)

    def eps_lind(q, z):
        eta = q / (2.0 * kF)
        u = z / (q * kF)
        psi = lambda x: 0.5 * x + 0.25 * (1.0 - x * x) * np.log((x + 1.0) / (x - 1.0))
        cs = (psi(u - eta) - psi(u + eta)) / (2.0 * eta) * (kF / np.pi ** 2)
        return 1.0 - (4.0 * np.pi / q ** 2) * cs

    def eps_ofsh_inf(q, z):
        eta = q / (2.0 * kF)
        u = z / (q * kF)
        g0 = 3.0 * u * u + 1.0 / (1.0 - 0.5 * u * np.log((u + 1.0) / (u - 1.0)))
        fT = g0 + eta * eta / 3.0 + (8.0 / 3.0) * eta * eta * u * u / (u * u - 0.9)
        cs = (kF / np.pi ** 2) / (3.0 * u * u - fT)
        return 1.0 - (4.0 * np.pi / q ** 2) * cs

    def eps_ofsh_M(q, z):
        eta = q / (2.0 * kF)
        u = z / (q * kF)
        g0 = 1.0 + np.sum(w_nodes * (u * u) / (u * u - s_nodes * s_nodes))
        fT = g0 + eta * eta / 3.0 + (8.0 / 3.0) * eta * eta * u * u / (u * u - 0.9)
        cs = (kF / np.pi ** 2) / (3.0 * u * u - fT)
        return 1.0 - (4.0 * np.pi / q ** 2) * cs

    def eps_static(q, z, c_tf, lam_w):
        eta = q / (2.0 * kF)
        u = z / (q * kF)
        fT = c_tf + 3.0 * lam_w * eta * eta
        cs = (kF / np.pi ** 2) / (3.0 * u * u - fT)
        return 1.0 - (4.0 * np.pi / q ** 2) * cs

    def bisect_root(fn, lo, hi):
        flo = fn(lo)
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            fm = fn(mid)
            if flo * fm <= 0:
                hi = mid
            else:
                lo, flo = mid, fm
        return 0.5 * (lo + hi)

    rows = []
    for qf in [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]:
        q = qf * kF
        u_edge_lind = q * kF + 0.5 * q * q  # exact upper p-h edge
        u_edge_of = q * kF                   # OF-SH edge u = 1
        # Check whether Re(eps) crosses 0 strictly above edge
        # Find genuine Re(eps)=0 plasmon pole above p-h edge (scan upward to bracket cleanly)
        w_hi = wp * 2.5
        e_l = eps_lind(q, u_edge_lind * 1.0001 + 1e-12j).real
        w_lind = bisect_root(lambda w: eps_lind(q, w + 1e-12j).real, u_edge_lind * 1.0001, w_hi) if e_l < 0 else None
        # For OF-SH, Re(eps) has a pole-edge cusp at u=1 where Re(eps)>1, then dips negative near wp
        w_grid_o = np.linspace(max(u_edge_of * 1.002, 0.9 * wp), w_hi, 300)
        re_o = np.array([eps_ofsh_inf(q, w + 1e-12j).real for w in w_grid_o])
        i_min_o = int(np.argmin(re_o))
        w_of = bisect_root(lambda w: eps_ofsh_inf(q, w + 1e-12j).real, w_grid_o[i_min_o], w_hi) if re_o[i_min_o] < 0 else None
        re_oM = np.array([eps_ofsh_M(q, w + 1e-12j).real for w in w_grid_o])
        i_min_oM = int(np.argmin(re_oM))
        w_ofM = bisect_root(lambda w: eps_ofsh_M(q, w + 1e-12j).real, w_grid_o[i_min_oM], w_hi) if re_oM[i_min_oM] < 0 else None
        w_hf = math.sqrt(wp * wp + (3.0 / 5.0) * q * q * kF * kF + 0.25 * q ** 4)
        w_tf = math.sqrt(wp * wp + (1.0 / 3.0) * q * q * kF * kF + (1.0 / 36.0) * q ** 4)
        # Also loss function peak for q/kF = 0.8, 0.9 (in continuum)
        ws = np.linspace(0.5 * wp, 2.2 * wp, 1200)
        lf_lind = (-1.0 / np.array([eps_lind(q, w + 1e-4j) for w in ws])).imag
        lf_of = (-1.0 / np.array([eps_ofsh_M(q, w + 1e-4j) for w in ws])).imag
        rows.append({
            "q_over_kF": qf,
            "q_a0inv": round(float(q), 6),
            "exact_wp_eV": round(float(w_lind * HA_EV), 6) if w_lind is not None else None,
            "ofsh_inf_wp_eV": round(float(w_of * HA_EV), 6) if w_of is not None else None,
            "ofsh_M48_wp_eV": round(float(w_ofM * HA_EV), 6) if w_ofM is not None else None,
            "hf_9_5_TF_1vW_eV": round(float(w_hf * HA_EV), 6),
            "static_TF_1_9vW_eV": round(float(w_tf * HA_EV), 6),
            "diff_ofsh_exact_meV": round(float((w_of - w_lind) * HA_EV * 1000.0), 6) if (w_lind and w_of) else None,
            "diff_hf_exact_meV": round(float((w_hf - w_lind) * HA_EV * 1000.0), 6) if w_lind else None,
            "loss_peak_exact_eV": round(float(ws[np.argmax(lf_lind)] * HA_EV), 4),
            "loss_peak_ofshM48_eV": round(float(ws[np.argmax(lf_of)] * HA_EV), 4),
        })
    return {"rs": RS_NA, "n0": round(float(n0), 10), "kF": round(float(kF), 10),
            "wp_bulk_eV": round(float(wp * HA_EV), 6), "rows": rows}


def polarizability_audit_entry(alpha_ref, alpha_models, alpha_of10):
    ar = float(alpha_ref.real)
    ks_out = {}
    for name, aval in alpha_models.items():
        vr = float(aval.real)
        vi = float(aval.imag)
        ks_out[name] = {
            "alpha_re_a03": round(vr, 3),
            "alpha_im_a03": round(vi, 3),
            "rel_err_pct_vs_TDKS": round((vr - ar) / ar * 100.0, 2),
            "ratio_vs_TDKS": round(vr / ar, 4),
        }
    v10r = float(alpha_of10.real)
    v10i = float(alpha_of10.imag)
    return {
        "TDKS_ALDA_ref": {
            "alpha_re_a03": round(ar, 3),
            "alpha_im_a03": round(float(alpha_ref.imag), 3),
        },
        "KS_density_models": ks_out,
        "pure_OF_gs_1_0": {
            "alpha_re_a03": round(v10r, 3),
            "alpha_im_a03": round(v10i, 3),
            "rel_err_pct_vs_TDKS": round((v10r - ar) / ar * 100.0, 2),
            "ratio_vs_TDKS": round(v10r / ar, 4),
        },
    }


def main():
    omegas_ev = np.linspace(0.5, 6.0, 111)
    omegas_audit = np.array([0.0, 0.5])
    eta_ev = 0.15
    data = {"eta_broad_eV": eta_ev, "omega_range_eV": [0.5, 6.0], "n_omega": 111,
            "rs_a0": RS_NA, "clusters": {}, "TF_1vW_vs_OF_SH_comparison": {},
            "revision_1_diagnostics": {}, "box_convergence": {},
            "stieltjes_M_convergence": {}, "bulk_plasmon": bulk_plasmon_table()}

    for Ne, shells in CLUSTERS:
        dr_t = 0.16 if Ne <= 40 else 0.18
        r, dr, n_ks, v_ext, vks, occs, R, ks_it, ks_err = solve_ks_jellium(Ne, shells, pad=18.0, dr_target=dr_t)
        H0 = build_coulomb_l0_matrix(r, dr)
        a_rpa = solve_rpa_alda(r, dr, n_ks, vks, occs, omegas_ev, eta_ev)
        of_ks, schur_ks = solve_of_models(r, dr, n_ks, omegas_ev, eta_ev, M=24)

        # Purely orbital-free ground states (zero KS orbitals anywhere!)
        n_of19, nit19, E19, gj19 = solve_of_ground_state(r, dr, v_ext, H0, Ne, lam_w=1.0 / 9.0)
        n_of04, nit04, E04, gj04 = solve_of_ground_state(r, dr, v_ext, H0, Ne, lam_w=0.4)
        n_of10, nit10, E10, gj10 = solve_of_ground_state(r, dr, v_ext, H0, Ne, lam_w=1.0)
        of_g19, schur_19 = solve_of_models(r, dr, n_of19, omegas_ev, eta_ev, M=24, models=("OF_SH_QHT",))
        of_g04, schur_04 = solve_of_models(r, dr, n_of04, omegas_ev, eta_ev, M=24, models=("OF_SH_QHT",))
        of_g10, schur_10 = solve_of_models(r, dr, n_of10, omegas_ev, eta_ev, M=24, models=("OF_SH_QHT",))

        # Zero-frequency (omega=0) and finite-frequency (omega=0.5 eV) broadening audit
        pol_audit = {}
        for eta_a, eta_lbl in ((0.15, "0p15"), (0.0001, "0p0001")):
            a_aud = solve_rpa_alda(r, dr, n_ks, vks, occs, omegas_audit, eta_a)
            of_aud, _ = solve_of_models(r, dr, n_ks, omegas_audit, eta_a, M=24)
            of10_aud, _ = solve_of_models(r, dr, n_of10, omegas_audit, eta_a, M=24, models=("OF_SH_QHT",))
            for iw, w_lbl in ((0, "0p0"), (1, "0p5")):
                pol_audit[f"omega_{w_lbl}_eta_{eta_lbl}"] = polarizability_audit_entry(
                    a_aud[iw], {k: v[iw] for k, v in of_aud.items()}, of10_aud["OF_SH_QHT"][iw]
                )

        kF_bulk = (3.0 * np.pi ** 2 * 3.0 / (4.0 * np.pi * RS_NA ** 3)) ** (1.0 / 3.0)
        entry = {
            "Ne": Ne, "R_a0": round(float(R), 4), "R3_a03": round(float(R ** 3), 2),
            "vF_over_R_eV": round(float(kF_bulk / R * HA_EV), 4),
            "N_grid": len(r), "dr_a0": round(float(dr), 5), "pad_a0": 18.0,
            "ks_scf_iters": ks_it, "ks_scf_err": float(f"{ks_err:.2e}"),
            "schur_min_eig_ks": float(f"{schur_ks:.2e}"),
            "of_gs_converged": {
                "lam_1_9": {"nit": nit19, "E_Ha": round(E19, 6), "gtol": float(f"{gj19:.2e}"), "schur_min": float(f"{schur_19:.2e}")},
                "lam_0_4": {"nit": nit04, "E_Ha": round(E04, 6), "gtol": float(f"{gj04:.2e}"), "schur_min": float(f"{schur_04:.2e}")},
                "lam_1_0": {"nit": nit10, "E_Ha": round(E10, 6), "gtol": float(f"{gj10:.2e}"), "schur_min": float(f"{schur_10:.2e}")},
            },
            "TDKS_ALDA_ref": spectrum_metrics(omegas_ev, a_rpa),
            "KS_density_models": {k: spectrum_metrics(omegas_ev, v) for k, v in of_ks.items()},
            "pure_OF_SH_QHT": {
                "OF_gs_1_9": spectrum_metrics(omegas_ev, of_g19["OF_SH_QHT"]),
                "OF_gs_0_4": spectrum_metrics(omegas_ev, of_g04["OF_SH_QHT"]),
                "OF_gs_1_0": spectrum_metrics(omegas_ev, of_g10["OF_SH_QHT"]),
            },
            "zero_frequency_and_broadening_audit": pol_audit,
        }
        data["clusters"][f"Na_{Ne}"] = entry
        p0_15 = pol_audit["omega_0p0_eta_0p15"]
        p0_tiny = pol_audit["omega_0p0_eta_0p0001"]
        print(f"Done Na_{Ne}: R={R:.2f} a0, vF/R={entry['vF_over_R_eV']:.3f} eV, "
              f"TDKS peak={entry['TDKS_ALDA_ref']['peak_eV']:.2f} <w>={entry['TDKS_ALDA_ref']['centroid_eV']:.2f} | "
              f"OF_SH(KS) peak={entry['KS_density_models']['OF_SH_QHT']['peak_eV']:.2f} "
              f"FWHM={entry['KS_density_models']['OF_SH_QHT']['fwhm_eV']:.2f} "
              f"a0.5(0.15)={entry['KS_density_models']['OF_SH_QHT']['alpha_0p5_a03']:.1f} "
              f"(ref {entry['TDKS_ALDA_ref']['alpha_0p5_a03']:.1f}) | "
              f"a0(0.15)={p0_15['KS_density_models']['OF_SH_QHT']['alpha_re_a03']:.1f} "
              f"(ref {p0_15['TDKS_ALDA_ref']['alpha_re_a03']:.1f}, {p0_15['KS_density_models']['OF_SH_QHT']['rel_err_pct_vs_TDKS']:+.2f}%) | "
              f"a0(1e-4)={p0_tiny['KS_density_models']['OF_SH_QHT']['alpha_re_a03']:.1f} "
              f"(ref {p0_tiny['TDKS_ALDA_ref']['alpha_re_a03']:.1f}, {p0_tiny['KS_density_models']['OF_SH_QHT']['rel_err_pct_vs_TDKS']:+.2f}%)")

    # Explicit model comparison: static TF+1vW vs OF-SH-QHT against TDKS-ALDA (KS densities)
    cmp_metrics = ("peak_eV", "fwhm_eV", "centroid_eV", "rms_width_eV")
    counts = {mk: 0 for mk in cmp_metrics}
    for cname in ("Na_8", "Na_20", "Na_40", "Na_92"):
        c = data["clusters"][cname]
        ref = c["TDKS_ALDA_ref"]
        tf1 = c["KS_density_models"]["TF_1vW"]
        of = c["KS_density_models"]["OF_SH_QHT"]
        row = {}
        for mk in cmp_metrics:
            e_tf1 = tf1[mk] - ref[mk]
            e_of = of[mk] - ref[mk]
            closer = "TF_1vW" if abs(e_tf1) < abs(e_of) else ("OF_SH_QHT" if abs(e_of) < abs(e_tf1) else "tie")
            if closer == "TF_1vW":
                counts[mk] += 1
            row[mk] = {
                "TDKS_ALDA": ref[mk],
                "TF_1vW": tf1[mk],
                "OF_SH_QHT": of[mk],
                "err_TF_1vW": round(e_tf1, 4),
                "err_OF_SH_QHT": round(e_of, 4),
                "closer": closer,
            }
        data["TF_1vW_vs_OF_SH_comparison"][cname] = row
    data["TF_1vW_vs_OF_SH_comparison"]["counts_TF_1vW_closer"] = counts

    # Additional omega=0 broadening & box-size diagnostics on Na_8 (KS density)
    r8, dr8, n8, _, vks8, occs8, _, _, _ = solve_ks_jellium(8, CLUSTERS[0][1], pad=18.0, dr_target=0.16)
    eta_scan = {}
    for eta_s in (0.15, 0.05, 0.01, 0.001, 0.0001, 1e-6):
        ar8 = solve_rpa_alda(r8, dr8, n8, vks8, occs8, np.array([0.0]), eta_s)[0].real
        om8, _ = solve_of_models(r8, dr8, n8, np.array([0.0]), eta_s, M=24, models=("TF_1/9vW", "TF_1vW", "OF_SH_QHT"))
        eta_scan[f"{eta_s:g}"] = {
            "TDKS_ALDA": round(float(ar8), 3),
            "TF_1_9vW": round(float(om8["TF_1/9vW"][0].real), 3),
            "TF_1vW": round(float(om8["TF_1vW"][0].real), 3),
            "OF_SH_QHT": round(float(om8["OF_SH_QHT"][0].real), 3),
            "OF_SH_QHT_rel_err_pct": round(float((om8["OF_SH_QHT"][0].real - ar8) / ar8 * 100.0), 2),
        }
    r8b, dr8b, n8b, _, vks8b, occs8b, _, _, _ = solve_ks_jellium(8, CLUSTERS[0][1], pad=28.0, dr_target=0.16)
    pad28_w0 = {}
    for eta_s, eta_lbl in ((0.15, "0p15"), (0.0001, "0p0001")):
        ar8b = solve_rpa_alda(r8b, dr8b, n8b, vks8b, occs8b, np.array([0.0]), eta_s)[0].real
        om8b, _ = solve_of_models(r8b, dr8b, n8b, np.array([0.0]), eta_s, M=24, models=("OF_SH_QHT",))
        pad28_w0[f"eta_{eta_lbl}"] = {
            "TDKS_ALDA": round(float(ar8b), 3),
            "OF_SH_QHT": round(float(om8b["OF_SH_QHT"][0].real), 3),
            "rel_err_pct": round(float((om8b["OF_SH_QHT"][0].real - ar8b) / ar8b * 100.0), 2),
        }
    # Exact z=0 Schur-complement static limit on Na_8 KS density
    ns8 = np.maximum(n8, 1e-24)
    vF8 = (3.0 * np.pi ** 2 * ns8) ** (1.0 / 3.0)
    sqn8 = np.sqrt(ns8)
    L0_8 = build_weighted_lap_l1(r8, dr8, ns8)
    evL8, UL8 = np.linalg.eigh(L0_8)
    S0_8 = (sqn8[:, None] * ((UL8 / np.maximum(evL8, 1e-30)) @ UL8.T)) * sqn8[None, :]
    rc8, rr8 = r8[:, None], r8[None, :]
    K_psi8 = (4.0 * np.pi / 3.0) * (np.minimum(rc8, rr8) / np.maximum(rc8, rr8) ** 2) * (rc8 * rr8 * dr8) + np.diag(fxc_pz(n8))
    K_rho8 = (sqn8[:, None] * K_psi8) * sqn8[None, :]
    v_rho8 = sqn8 * r8 * r8 * np.sqrt(dr8)
    FW8, GG8, C8 = build_exact_discrete_DW_G(r8, dr8, ns8, vF8)
    evG8, UG8 = np.linalg.eigh(GG8)
    UC8 = UG8.T @ C8
    schur8_z0 = FW8 - UC8.T @ (UC8 / np.maximum(evG8, 1e-28)[:, None])
    FT_z0_8 = np.diag(vF8 ** 2 / 3.0) + (1.0 / 9.0) * FW8 + (8.0 / 9.0) * schur8_z0
    rho8_z0 = np.linalg.solve(-FT_z0_8 - K_rho8, v_rho8)
    alpha8_z0_exact = float(-(4.0 * np.pi / 3.0) * np.dot(v_rho8, rho8_z0))
    data["revision_1_diagnostics"] = {
        "Na_8_omega0_eta_scan": eta_scan,
        "Na_8_omega0_pad28": pad28_w0,
        "Na_8_OF_SH_exact_z0_schur_a03": round(alpha8_z0_exact, 3),
    }

    # Box-size convergence on Na_20 and Na_40: pad = 18 vs 28 a_0
    for Ne, shells in CLUSTERS[1:3]:
        res_pad = {}
        for pad in (18.0, 28.0):
            r, dr, n_ks, v_ext, vks, occs, R, _, _ = solve_ks_jellium(Ne, shells, pad=pad, dr_target=0.16)
            of_ks, _ = solve_of_models(r, dr, n_ks, omegas_ev, eta_ev, M=24, models=("OF_SH_QHT",))
            res_pad[f"pad_{int(pad)}"] = spectrum_metrics(omegas_ev, of_ks["OF_SH_QHT"])
        data["box_convergence"][f"Na_{Ne}"] = res_pad

    # Stieltjes quadrature convergence M = 12, 24, 48 on Na_20
    r, dr, n_ks, v_ext, vks, occs, R, _, _ = solve_ks_jellium(20, CLUSTERS[1][1], pad=18.0, dr_target=0.16)
    for M in (12, 24, 48):
        of_ks, _ = solve_of_models(r, dr, n_ks, omegas_ev, eta_ev, M=M, models=("OF_SH_QHT",))
        data["stieltjes_M_convergence"][f"M_{M}"] = spectrum_metrics(omegas_ev, of_ks["OF_SH_QHT"])

    # Also save Na_20 full spectrum (every 0.1 eV) for reproducibility & inspection
    idx_sub = np.arange(0, len(omegas_ev), 2)
    r, dr, n_ks, v_ext, vks, occs, R, _, _ = solve_ks_jellium(20, CLUSTERS[1][1], pad=18.0, dr_target=0.16)
    a_rpa20 = solve_rpa_alda(r, dr, n_ks, vks, occs, omegas_ev[idx_sub], eta_ev)
    of20, _ = solve_of_models(r, dr, n_ks, omegas_ev[idx_sub], eta_ev, M=24,
                              models=("TF", "TF_1/9vW", "TF_1vW", "9/5TF_1vW", "OF_SH_QHT"))
    data["Na_20_spectrum_sample"] = {
        "omega_eV": [round(float(w), 2) for w in omegas_ev[idx_sub]],
        "S_TDKS_ALDA": [round(float((w / HA_EV) * a.imag), 3) for w, a in zip(omegas_ev[idx_sub], a_rpa20)],
        "S_OF_SH_QHT": [round(float((w / HA_EV) * a.imag), 3) for w, a in zip(omegas_ev[idx_sub], of20["OF_SH_QHT"])],
        "S_9_5TF_1vW": [round(float((w / HA_EV) * a.imag), 3) for w, a in zip(omegas_ev[idx_sub], of20["9/5TF_1vW"])],
        "S_TF_1vW": [round(float((w / HA_EV) * a.imag), 3) for w, a in zip(omegas_ev[idx_sub], of20["TF_1vW"])],
    }

    out_path = pathlib.Path(__file__).resolve().parent / "data" / "na_clusters_benchmark.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(data, indent=2) + "\n")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
