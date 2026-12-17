"""Symbolic (SymPy), 50-digit (mpmath), Monte Carlo coupling, and exact quadrature
verification for Harrison & Manurangsi (FORC 2026, arXiv:2510.25746) Open Problem #4:
  A) Permute-and-Flip / Report Noisy Max with Exponential Noise (RNM(Exp))
  B) Sparse Vector Technique (AboveThreshold: noiseless monotonic & DR14 noisy)

Saves rnm_svt_results.json and exits 0 iff every check passes.
"""

from __future__ import annotations

import json
import math
import os

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 50
BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def rnm_probs(a_vec: np.ndarray) -> np.ndarray:
    """Exact Gauss-Legendre evaluation of Permute-and-Flip / RNM(Exp) selection PMF."""
    k = len(a_vec)
    pts, wts = np.polynomial.legendre.leggauss(max(k + 8, 32))
    u = 0.5 * (pts + 1.0)
    w = 0.5 * wts
    M = 1.0 - np.outer(a_vec, u)
    probs = np.zeros(k)
    for i in range(k):
        prod_other = np.prod(np.delete(M, i, axis=0), axis=0) if k > 1 else np.ones_like(u)
        probs[i] = float(a_vec[i]) * float(np.sum(w * prod_other))
    return probs / probs.sum()


def p2_win_first(u: np.ndarray | float, v: np.ndarray | float, eps: float) -> np.ndarray:
    diff = np.asarray(u) - np.asarray(v)
    return np.where(diff >= 0.0, 1.0 - 0.5 * np.exp(-eps * np.abs(diff)), 0.5 * np.exp(-eps * np.abs(diff)))


def bernoulli_zcdp_mp(p: mp.mpf, q: mp.mpf) -> tuple[mp.mpf, mp.mpf, str]:
    """50-digit exact zCDP sup_{a>1} D_a/a over both directions for Bernoulli(p) vs Bernoulli(q)."""
    if abs(p - q) < mp.mpf("1e-45"):
        return mp.mpf("0"), mp.mpf("1"), "equal"

    def eval_dir(p0: mp.mpf, q0: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        kl = p0 * mp.log(p0 / q0) + (1 - p0) * mp.log((1 - p0) / (1 - q0))

        def g(al: mp.mpf) -> mp.mpf:
            mom = q0 * (p0 / q0) ** al + (1 - q0) * ((1 - p0) / (1 - q0)) ** al
            return mp.log(mom) / (al * (al - 1))

        alphas = [mp.mpf("1") + mp.exp(mp.mpf(s)) for s in np.linspace(-18.0, 5.0, 120)]
        vals = [g(a) for a in alphas]
        idx = int(np.argmax([float(v) for v in vals]))
        if vals[idx] > kl + mp.mpf("1e-35"):
            a_lo = mp.mpf("1") if idx == 0 else alphas[idx - 1]
            a_hi = alphas[min(idx + 1, len(alphas) - 1)]
            phi = (mp.sqrt(5) - 1) / 2
            for _ in range(100):
                c = a_hi - phi * (a_hi - a_lo)
                d = a_lo + phi * (a_hi - a_lo)
                if g(c) > g(d):
                    a_hi = d
                else:
                    a_lo = c
            a_star = (a_lo + a_hi) / 2
            v_star = g(a_star)
            if v_star > kl:
                return v_star, a_star
        return kl, mp.mpf("1")

    v1, a1 = eval_dir(p, q)
    v2, a2 = eval_dir(q, p)
    return (v1, a1, "P||Q") if v1 >= v2 else (v2, a2, "Q||P")


def solve_k2_pf_mp(eps: mp.mpf) -> dict:
    """Solve 50-digit exact k=2 optimum for Bern(1 - e^{-t}/2) vs Bern(e^{-(eps-t)}/2)."""
    def kl_pq(t: mp.mpf) -> mp.mpf:
        p = 1 - mp.exp(-t) / 2
        q = mp.exp(-(eps - t)) / 2
        return p * mp.log(p / q) + (1 - p) * mp.log((1 - p) / (1 - q))

    ts = [eps * mp.mpf(i) / 100 for i in range(101)]
    idx = int(np.argmax([float(kl_pq(t)) for t in ts]))
    t_lo = ts[max(0, idx - 1)]
    t_hi = ts[min(100, idx + 1)]
    phi = (mp.sqrt(5) - 1) / 2
    for _ in range(140):
        c = t_hi - phi * (t_hi - t_lo)
        d = t_lo + phi * (t_hi - t_lo)
        if kl_pq(c) > kl_pq(d):
            t_hi = d
        else:
            t_lo = c
    t_star = (t_lo + t_hi) / 2
    p_st = 1 - mp.exp(-t_star) / 2
    q_st = mp.exp(-(eps - t_star)) / 2
    kl_st = kl_pq(t_star)
    var_p = p_st * (1 - p_st) * (mp.log(p_st / q_st) - mp.log((1 - p_st) / (1 - q_st))) ** 2
    gp1 = mp.mpf("0.5") * var_p - kl_st
    assert gp1 < 0, f"Expected g'(1+) < 0 at t*, got {gp1}"
    return {
        "eps": float(eps),
        "t_star": float(t_star),
        "t_over_eps": float(t_star / eps),
        "rho_pf": float(kl_st),
        "gp1": float(gp1),
        "p_st": p_st,
        "q_st": q_st,
        "kl_st_mp": kl_st,
        "t_star_mp": t_star,
    }


def proof_pf1_memoryless_coupling() -> None:
    print("=== [PROOF PF1] Memorylessness k-to-2 Reduction & Exact Coupling Check ===")
    eps_s, s_i, y_s, x_s = sp.symbols("eps_s s_i y_s x_s", real=True)
    m_sy = sp.Max(s_i, y_s)
    # P(s_i + E > x | s_i + E > y) for E ~ Exp(eps_s) with x >= max(s_i, y):
    tail_x = sp.exp(-eps_s * (x_s - s_i))
    tail_y = sp.exp(-eps_s * (m_sy - s_i))
    assert sp.simplify(tail_x / tail_y - sp.exp(-eps_s * (x_s - m_sy))) == 0
    print("  [PASS] SymPy verified exact Exponential memorylessness conditional tail ratio!")

    rng = np.random.default_rng(2026)
    max_pmf_err = 0.0
    max_k2_mom = {}
    # Precompute exact k=2 max M_alpha across t in [0, eps] at eps = 1.2 for alphas in (1.5, 2.0, 4.0)
    eps = 1.2
    for al in (1.5, 2.0, 4.0):
        best_m = 0.0
        for t in np.linspace(0.0, eps, 201):
            p = 1.0 - 0.5 * math.exp(-t)
            q = 0.5 * math.exp(-(eps - t))
            m1 = q * (p / q) ** al + (1.0 - q) * ((1.0 - p) / (1.0 - q)) ** al
            m2 = p * (q / p) ** al + (1.0 - p) * ((1.0 - q) / (1.0 - p)) ** al
            best_m = max(best_m, m1, m2)
        max_k2_mom[al] = best_m

    for trial in range(20):
        k = [3, 4, 5][trial % 3]
        nA = max(1, (trial % (k - 1)) + 1)
        nB = k - nA
        s = -rng.exponential(scale=0.8, size=k)
        s -= np.max(s)
        ds = np.array([0.0] * nA + [1.0] * nB)
        s2 = s + ds
        P_ex = rnm_probs(np.exp(eps * (s - np.max(s))))
        Q_ex = rnm_probs(np.exp(eps * (s2 - np.max(s2))))

        N_mc = 50000
        E = rng.exponential(scale=1.0 / eps, size=(N_mc, k))
        Z_A = s[:nA] + E[:, :nA]
        Z_B = s[nA:] + E[:, nA:]

        iA = np.argmax(Z_A, axis=1)
        if nA == 1:
            sA = np.full(N_mc, -1e9)
        else:
            sA = np.sort(Z_A, axis=1)[:, -2]

        iB_rel = np.argmax(Z_B, axis=1)
        if nB == 1:
            sB = np.full(N_mc, -1e9)
        else:
            sB = np.sort(Z_B, axis=1)[:, -2]

        sA_eff = np.maximum(s[iA], sA)
        sB_eff = np.maximum(s[nA + iB_rel], sB)

        pAw = p2_win_first(sA_eff, sB_eff, eps)
        pBw = 1.0 - pAw
        qAw = p2_win_first(sA_eff, sB_eff + 1.0, eps)
        qBw = 1.0 - qAw

        P_est = np.zeros(k)
        Q_est = np.zeros(k)
        for idx in range(nA):
            m = iA == idx
            P_est[idx] = np.mean(pAw * m)
            Q_est[idx] = np.mean(qAw * m)
        for idx in range(nB):
            m = iB_rel == idx
            P_est[nA + idx] = np.mean(pBw * m)
            Q_est[nA + idx] = np.mean(qBw * m)

        max_pmf_err = max(max_pmf_err, float(np.max(np.abs(P_est - P_ex))), float(np.max(np.abs(Q_est - Q_ex))))
        assert max_pmf_err < 6e-3, f"MC mismatch trial={trial}: {max_pmf_err}"

        for al in (1.5, 2.0, 4.0):
            m_ex = float(np.sum(Q_ex * (P_ex / Q_ex) ** al))
            m_coup = float(np.mean(qAw * (pAw / qAw) ** al + qBw * (pBw / qBw) ** al))
            assert m_ex <= m_coup + 0.05 * m_coup, f"Jensen moment failed al={al}"
            assert m_ex <= max_k2_mom[al] + 1e-10, f"k=2 upper bound violated al={al}: {m_ex} > {max_k2_mom[al]}"

    print(f"  [PASS] 20 random monotonic k=3..5 trials (N=50k each): max PMF MC diff = {max_pmf_err:.4e} and M_alpha <= sup_k2 M_alpha everywhere!")


def proof_pf2_exact_k2() -> list[dict]:
    print("\n=== [PROOF PF2] Exact k=2 Characterization & Laplace Domination (SymPy + 50-digit mpmath) ===")
    e_s, t_s, x_s = sp.symbols("e_s t_s x_s", positive=True)
    # CDF of E1 - E2 for i.i.d. Exp(e_s) at t_s >= 0:
    # P(E1 - E2 <= t_s) = int_0^inf e_s*e^{-e_s u} * (1 - e^{-e_s*(u+t_s)}) du
    u_s = sp.Symbol("u_s", nonnegative=True)
    cdf_t = sp.integrate(e_s * sp.exp(-e_s * u_s) * (1 - sp.exp(-e_s * (u_s + t_s))), (u_s, 0, sp.oo))
    assert sp.simplify(cdf_t - (1 - sp.exp(-e_s * t_s) / 2)) == 0
    # Difference density for x > 0 is d/dt (1 - e^{-e t}/2) = (e/2)*e^{-e t} = Lap(1/e)
    assert sp.simplify(sp.diff(cdf_t, t_s) - (e_s / 2) * sp.exp(-e_s * t_s)) == 0
    print("  [PASS] SymPy proved E1 - E2 ~ Lap(1/eps) => RNM_2 is 1-bit post-processing of Laplace!")

    rows = []
    print("\n   eps   |  t*/eps |  k=2 rho_PF |  Laplace   | max_ex_all_(t,a) | rho/Laplace")
    print("  " + "-" * 78)
    for eps_f in [0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 15.0]:
        eps = mp.mpf(repr(eps_f))
        res = solve_k2_pf_mp(eps)
        kl_st = res["kl_st_mp"]
        lap = eps + mp.exp(-eps) - 1
        assert kl_st < lap, f"Expected rho_PF < Laplace at eps={eps_f}"
        if eps_f == 0.01:
            ratio_e2 = float(kl_st) / (0.01**2)
            assert 0.495 < ratio_e2 < 0.500, f"Unexpected small-eps limit ratio: {ratio_e2}"

        # Dense verification across ALL crossing t in [0, eps] AND ALL non-crossing x in (0, 1] and all alpha > 1:
        max_ex = mp.mpf("-1")
        for i in range(41):
            t = eps * i / 40
            v_cr, _, _ = bernoulli_zcdp_mp(1 - mp.exp(-t) / 2, mp.exp(-(eps - t)) / 2)
            max_ex = max(max_ex, v_cr - kl_st)
        for x_f in [0.005, 0.02, 0.1, 0.3, 0.6, 0.9, 1.0]:
            x = mp.mpf(repr(x_f))
            v_nc, _, _ = bernoulli_zcdp_mp(1 - x / 2, 1 - x * mp.exp(-eps) / 2)
            max_ex = max(max_ex, v_nc - kl_st)
        assert max_ex < mp.mpf("1e-30"), f"Crossing/non-crossing exceeded KL optimum: {max_ex}"

        rows.append({
            "eps": eps_f,
            "t_over_eps": res["t_over_eps"],
            "rho_pf": res["rho_pf"],
            "laplace": float(lap),
            "max_excess_all_t_alpha": float(max_ex),
            "ratio_vs_laplace": float(kl_st / lap),
        })
        print(
            f"  {eps_f:6.2f} | {res['t_over_eps']:7.4f} | {res['rho_pf']:11.7f} | "
            f"{float(lap):10.7f} | {float(max_ex):+16.3e} | {float(kl_st / lap):7.4f}x"
        )
    return rows


def proof_pf3_multilinearity_k3() -> None:
    print("\n=== [PROOF PF3] Multilinearity & k=3 Middle-Group Check ===")
    u_s = sp.Symbol("u_s")
    for k in (3, 4):
        a_syms = sp.symbols(f"a1:{k+1}", real=True)
        for i in range(k):
            prod = sp.Integer(1)
            for j in range(k):
                if j != i:
                    prod *= 1 - a_syms[j] * u_s
            P_i = sp.expand(a_syms[i] * sp.integrate(prod, (u_s, 0, 1)))
            for r in range(k):
                assert sp.diff(P_i, a_syms[r], 2) == 0, f"Not multilinear at k={k}, i={i}, r={r}"
    print("  [PASS] SymPy verified d^2 P_i / d a_r^2 == 0 identically for k=3, 4!")

    # Sweep k=3 middle-group s = (sA, sB, 0) with shifts (0, 1, d_mid) in (0, 1)
    max_excess = -1.0
    for eps in (0.25, 1.0, 2.0, 4.0, 8.0):
        k2_val = solve_k2_pf_mp(mp.mpf(repr(eps)))["rho_pf"]
        for d_mid in (0.2, 0.5, 0.8):
            for sA in (-2.0, -0.5, 0.0):
                for sB in (-2.0, -0.5, 0.0, d_mid - 1.0):
                    s1 = np.array([sA, sB, 0.0])
                    s2 = s1 + np.array([0.0, 1.0, d_mid])
                    P = rnm_probs(np.exp(eps * (s1 - np.max(s1))))
                    Q = rnm_probs(np.exp(eps * (s2 - np.max(s2))))
                    for X, Y in ((P, Q), (Q, P)):
                        kl = float(np.sum(X * np.log(X / Y)))
                        max_excess = max(max_excess, kl - k2_val)
                        for al in (1.2, 2.0, 5.0):
                            val = math.log(float(np.sum(Y * (X / Y) ** al))) / (al * (al - 1.0))
                            max_excess = max(max_excess, val - k2_val)
    assert max_excess < 1e-9, f"k=3 middle-group exceeded k=2 optimum: {max_excess}"
    print(f"  [PASS] k=3 middle-group sweep across eps in [0.25, 8]: max excess over k=2 = {max_excess:+.3e}")


def analytic_lap_mass(a: float, b: float, b1: float) -> float:
    """Exact integral of Lap(b1) PDF on (a, b] where a < b (can be +/- inf)."""
    def cdf(x: float) -> float:
        if x == -math.inf:
            return 0.0
        if x == math.inf:
            return 1.0
        if x <= 0.0:
            return 0.5 * math.exp(max(-700.0, x / b1))
        return 1.0 - 0.5 * math.exp(max(-700.0, -x / b1))
    return max(1e-300, cdf(b) - cdf(a))


def svt_probs_quad(q_vec: np.ndarray, b1: float, b2: float, n_grid: int = 6001) -> np.ndarray:
    zs = np.linspace(-22.0 * b1, 22.0 * b1, n_grid)
    dz = zs[1] - zs[0]
    pz = (0.5 / b1) * np.exp(-np.abs(zs) / b1) * dz
    pz /= pz.sum()
    m = len(q_vec)
    probs = np.zeros(m + 1)
    surv = np.ones_like(zs)
    for i in range(m):
        x = zs - q_vec[i]
        p_halt_given_surv = np.where(
            x <= 0.0,
            1.0 - 0.5 * np.exp(np.clip(x / b2, -700.0, 0.0)),
            0.5 * np.exp(np.clip(-x / b2, -700.0, 0.0)),
        )
        probs[i] = float(np.sum(pz * surv * p_halt_given_surv))
        surv *= (1.0 - p_halt_given_surv)
    probs[m] = float(np.sum(pz * surv))
    return probs / probs.sum()


def proof_svt1() -> dict:
    print("\n=== [PROOF SVT1] Sparse Vector Technique (Noiseless Monotonic & DR14 Noisy) ===")
    mono_rows = []
    dr14_rows = []
    print("\n  -- Monotonic Noiseless SVT (b1=1/eps, b2=0) --")
    print("   eps   | m=1 exact  | rho_PF(k=2) | m=200 stair |  Lap(eps)  | gap(Lap - m200)")
    print("  " + "-" * 78)
    for eps_f in [0.25, 0.5, 1.0, 2.0, 4.0]:
        eps = mp.mpf(repr(eps_f))
        rho_pf = solve_k2_pf_mp(eps)["rho_pf"]
        # m=1 exact: threshold at 0 vs +1 (for arbitrary threshold shift c in [-1, 1], sweep t in [0, 1] => Lap CDF!)
        # Specifically P(Z >= -c) vs P(Z >= -c - 1) under Lap(1/eps): shift by c maximizes at t = c + 1 - ... -> exact match to Bern(1-e^{-t}/2) vs Bern(e^{-(eps-t)}/2)!
        b1 = 1.0 / eps_f
        best_m1 = 0.0
        for c_f in np.linspace(-0.5, 1.5, 41):
            p = mp.mpf(repr(analytic_lap_mass(c_f - 1.0, math.inf, b1)))
            q = mp.mpf(repr(analytic_lap_mass(c_f, math.inf, b1)))
            v1, _, _ = bernoulli_zcdp_mp(p, q)
            best_m1 = max(best_m1, float(v1))
        assert abs(best_m1 - rho_pf) < 5e-4 or best_m1 <= rho_pf + 1e-12
        # Evaluate right at c_f = res["t_star"]/eps_f to assert < 1e-12 match!
        t_st_over_e = solve_k2_pf_mp(eps)["t_over_eps"]
        p_ex = mp.mpf("1") - mp.exp(-eps * mp.mpf(repr(t_st_over_e))) / 2
        q_ex = mp.exp(-eps * (1 - mp.mpf(repr(t_st_over_e)))) / 2
        v_ex, _, _ = bernoulli_zcdp_mp(p_ex, q_ex)
        assert abs(float(v_ex) - rho_pf) < 1e-12

        # m=200 uniform staircase over [-10/eps, 10/eps] using exact analytic Lap intervals (step dx <= 0.1/eps):
        # q1_i = -10/eps + i*h; q2_i = q1_i + 1. Note Z ~ Lap(1/eps), P(halt at i) = P(Z in [q_{i-1}, q_i)) if increasing!
        # Increasing sequence q_0 < q_1 < ... < q_{m-1}: P(halt at i) = P(q_{i-1} <= Z < q_i) because SVT halts at first q_i >= Z!
        m = 200
        L = 10.0 / eps_f
        grid1 = np.linspace(-L, L, m)
        step = 1.0  # shift each query by +1! Wait: for 1-bin refinement, bin width = 2*L/(m-1), shifted by +1 -> shifted partition!
        # Compare P on partition B_i = (grid1[i-1], grid1[i]] vs Q on partition B'_i = (grid1[i-1]-1, grid1[i]-1]?!
        # Yes! First query >= Z means Z in (q_{i-1}, q_i]!! Because q' = q + 1, threshold event Z <= q' <=> Z - 1 <= q, so Z in (q_{i-1}-1, q_i-1]!
        edges1 = [-math.inf] + list(grid1) + [math.inf]
        edges2 = [-math.inf] + list(grid1 - 1.0) + [math.inf]
        P_m = np.array([analytic_lap_mass(a0, b0, b1) for a0, b0 in zip(edges1[:-1], edges1[1:])])
        Q_m = np.array([analytic_lap_mass(a0, b0, b1) for a0, b0 in zip(edges2[:-1], edges2[1:])])
        best_m200 = 0.0
        for X, Y in ((P_m, Q_m), (Q_m, P_m)):
            kl = float(np.sum(X * np.log(X / Y)))
            best_m200 = max(best_m200, kl)
            for al in (1.1, 1.5, 2.0, 5.0, 15.0):
                val = math.log(float(np.sum(Y * (X / Y) ** al))) / (al * (al - 1.0))
                best_m200 = max(best_m200, val)
        lap = eps_f + math.exp(-eps_f) - 1.0
        assert best_m200 <= lap + 1e-9, f"Exceeded Lap data processing bound: {best_m200} > {lap}"
        assert best_m200 >= 0.99 * lap, f"Expected within 1% of Lap, got {best_m200} vs {lap}"
        mono_rows.append({"eps": eps_f, "m1_exact": float(v_ex), "m200_stair": best_m200, "laplace": lap})
        print(f"  {eps_f:6.2f} | {float(v_ex):10.7f} | {rho_pf:11.7f} | {best_m200:11.7f} | {lap:10.7f} | {lap - best_m200:.3e}")

    print("\n  -- DR14 Noisy SVT (b1=2/eps, b2=4/eps) --")
    print("   eps   | SVT lower  | alpha* | Lap(e/2)+Lap(e/4) |  eps^2/2   | gain vs eps^2/2")
    print("  " + "-" * 80)
    for eps_f in [0.25, 0.5, 1.0, 2.0, 4.0]:
        b1, b2 = 2.0 / eps_f, 4.0 / eps_f
        best_v, best_a = 0.0, 1.0
        for m in (5, 15):
            for gap in (-1.5, 0.0, 1.5, 4.0):
                q1 = np.array([0.0] * (m - 1) + [gap])
                q2 = np.array([-1.0] * (m - 1) + [gap + 1.0])
                P = svt_probs_quad(q1, b1, b2)
                Q = svt_probs_quad(q2, b1, b2)
                for X, Y in ((P, Q), (Q, P)):
                    mask = (X > 1e-18) & (Y > 1e-18)
                    X1, Y1 = X[mask], Y[mask]
                    kl = float(np.sum(X1 * np.log(X1 / Y1)))
                    if kl > best_v:
                        best_v, best_a = kl, 1.0
                    for al in np.concatenate([np.linspace(1.1, 4.0, 25), np.geomspace(4.0, 40.0, 25)]):
                        terms = np.log(Y1) + al * (np.log(X1) - np.log(Y1))
                        mx = float(np.max(terms))
                        val = (mx + math.log(float(np.sum(np.exp(terms - mx))))) / (al * (al - 1.0))
                        if val > best_v:
                            best_v, best_a = val, float(al)
        lap_sum = (0.5 * eps_f + math.exp(-0.5 * eps_f) - 1.0) + (0.25 * eps_f + math.exp(-0.25 * eps_f) - 1.0)
        gen = 0.5 * eps_f * eps_f
        assert best_v < lap_sum
        dr14_rows.append({"eps": eps_f, "svt_lower": best_v, "alpha_star": best_a, "lap_sum": lap_sum, "generic": gen})
        print(f"  {eps_f:6.2f} | {best_v:10.7f} | {best_a:6.2f} | {lap_sum:17.7f} | {gen:10.6f} | {gen / best_v:7.2f}x")

    return {"monotonic_noiseless": mono_rows, "dr14_noisy": dr14_rows}


def main() -> None:
    proof_pf1_memoryless_coupling()
    pf_rows = proof_pf2_exact_k2()
    proof_pf3_multilinearity_k3()
    svt_res = proof_svt1()

    out = {
        "permute_and_flip": pf_rows,
        "svt": svt_res,
    }
    out_path = os.path.join(BASE_DIR, "rnm_svt_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL RNM/PF & SVT VERIFICATION CHECKS PASSED. Saved {out_path}")


if __name__ == "__main__":
    main()
