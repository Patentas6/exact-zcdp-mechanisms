"""Zero-dependency exact zero-Concentrated Differential Privacy (zCDP) calculator.

Implements exact, tight rho-zCDP conversions derived from the Universal Ternary
Privacy-Loss Master Theorem, resolving three explicit open problems posed in:
  Harrison & Manurangsi, "Exact zCDP Characterizations for Fundamental
  Differentially Private Mechanisms", FORC 2026 (arXiv:2510.25746):
    1. Optimized Unary Encoding (OUE)
    2. Continuous Staircase Mechanism (all gamma, L1-optimal, L2-optimal, min-zCDP)
    3. Discrete Staircase Mechanism (all sensitivity Delta >= 1, r in {1, ..., Delta})
Plus exact unification for k-ary Randomized Response (all k >= 2), RAPPOR, and
Discrete Laplace (Delta = 1).

Requires only Python's standard library `math`.
"""

from __future__ import annotations

import math

EPS_CRIT_OUE: float = 3.2122305976055347
EPS_CRIT_STAIRCASE_EDGE: float = 3.429468031368003


def critical_lambda(eps: float) -> float:
    """Return the exact ternary KL phase-transition threshold lambda_crit(eps).

    lambda_crit(eps) = coth^2(eps/2) - 2 / (eps * tanh(eps/2)) in (1/3, 1).
    Uses a Taylor series for |eps| < 1e-4 to avoid catastrophic cancellation.
    """
    if eps < 0.0:
        raise ValueError(f"eps must be non-negative, got {eps}")
    if eps < 5e-3:
        e2 = eps * eps
        return 1.0 / 3.0 + e2 / 45.0 - (e2 * e2) / 1260.0 + (e2 * e2 * e2) / 37800.0
    if eps > 70.0:
        # coth(eps/2) = 1 + O(e^{-70}) -> 1 - 2/eps
        return 1.0 - 2.0 / eps
    th = math.tanh(0.5 * eps)
    return 1.0 / (th * th) - 2.0 / (eps * th)


def _ternary_d_over_alpha(eps: float, lam: float, alpha: float) -> float:
    """Cancellation-free evaluation of D_alpha(P || Q) / alpha for ternary loss."""
    t = alpha - 1.0
    # Exact algebraic identity for M(alpha) - 1 = lam * Delta(alpha):
    #   (e^{(1+t)eps} + e^{-t*eps})/(e^eps + 1) - 1 = (e^{t*eps} - 1)*(e^eps - e^{-t*eps})/(e^eps + 1)
    # Every factor is strictly positive with zero subtractive cancellation for tiny eps or tiny t!
    te = t * eps
    ae = alpha * eps
    if ae < 50.0 and eps < 50.0:
        num = math.expm1(te) * math.exp(-te) * math.expm1(ae)
        delta = num / (math.exp(eps) + 1.0)
        log_m = math.log1p(lam * delta)
        return log_m / (alpha * t)

    # Large-exponent branch (no cancellation, prevent overflow via log-sum-exp)
    log_den = eps + math.log1p(math.exp(-eps))
    log_lam = math.log(lam)
    t2 = log_lam + ae - log_den
    t3 = log_lam - te - log_den
    if lam >= 1.0:
        m = max(t2, t3)
        log_m = m + math.log(math.exp(t2 - m) + math.exp(t3 - m))
    else:
        t1 = math.log1p(-lam)
        m = max(t1, t2, t3)
        log_m = m + math.log(math.exp(t1 - m) + math.exp(t2 - m) + math.exp(t3 - m))
    return log_m / (alpha * t)


def ternary_zcdp(eps: float, lam: float) -> tuple[float, float]:
    """Return exact (rho_star, alpha_star) for any ternary {-eps, 0, +eps} mechanism.

    Args:
        eps: Pure DP parameter (>= 0).
        lam: Active ternary probability mass (1 - q_0) in (0, 1].

    Returns:
        (rho_star, alpha_star): Tight zCDP constant rho* = sup_{a>1} D_a / a and
        the maximizing Renyi order alpha* (1.0 when attained in the limit a -> 1+).
    """
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    if not (0.0 < lam <= 1.0):
        raise ValueError(f"lam must lie in (0, 1], got {lam}")
    if eps == 0.0:
        return 0.0, 1.0

    kl = lam * eps * math.tanh(0.5 * eps)
    lam_c = critical_lambda(eps)
    if lam >= lam_c:
        return kl, 1.0

    # Super-critical regime: unique interior maximizer alpha* > 1.
    # Search in dimensionless u = (alpha - 1)*eps in [exp(-30), exp(5.5)], covering
    # small-eps regimes where alpha* scales as Theta(1/eps) (e.g. k-RR for k >= 7)!
    n_grid = 280
    s_min, s_max = -30.0, 5.5
    best_idx = 0
    best_val = kl
    alphas: list[float] = []
    vals: list[float] = []
    for i in range(n_grid):
        s = s_min + (s_max - s_min) * i / (n_grid - 1)
        u = math.exp(s)
        a = 1.0 + u / eps
        v = _ternary_d_over_alpha(eps, lam, a)
        alphas.append(a)
        vals.append(v)
        if v > best_val:
            best_val = v
            best_idx = i

    if best_idx == 0:
        if best_val <= kl:
            return kl, 1.0
        a_lo = 1.0 + math.exp(s_min - 5.0) / eps
        a_hi = alphas[1]
    else:
        a_lo = alphas[best_idx - 1]
        a_hi = alphas[min(best_idx + 1, n_grid - 1)]

    phi_inv = (math.sqrt(5.0) - 1.0) * 0.5
    for _ in range(90):
        c = a_hi - phi_inv * (a_hi - a_lo)
        d = a_lo + phi_inv * (a_hi - a_lo)
        if _ternary_d_over_alpha(eps, lam, c) > _ternary_d_over_alpha(eps, lam, d):
            a_hi = d
        else:
            a_lo = c

    a_star = 0.5 * (a_lo + a_hi)
    rho_star = _ternary_d_over_alpha(eps, lam, a_star)
    if rho_star <= kl:
        return kl, 1.0
    return rho_star, a_star


def oue_zcdp(eps: float) -> tuple[float, float]:
    """Exact tight (rho_star, alpha_star) for eps-DP Optimized Unary Encoding (OUE)."""
    return ternary_zcdp(eps, 0.5)


def staircase_l1_gamma(eps: float) -> float:
    """L1-optimal Continuous Staircase parameter gamma*_L1 = 1 / (1 + exp(eps/2))."""
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    return 1.0 / (1.0 + math.exp(0.5 * eps))


def staircase_l2_gamma(eps: float) -> float:
    """L2-optimal Continuous Staircase parameter gamma*_L2 in (0, 1/2).

    Unique root of P_L2(gamma) = 0 in (gamma*_L1, 1/2) (strictly increasing cubic).
    """
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    if eps == 0.0:
        return 0.5
    if eps < 1e-4:
        # Series around eps=0: gamma*_L2 = 1/2 - eps/12 + O(eps^3)
        return 0.5 - eps / 12.0 + (eps**3) / 1440.0

    em = math.exp(-eps)
    one_m_em = -math.expm1(-eps)
    c3 = 2.0 * one_m_em * one_m_em
    c2 = 6.0 * em * one_m_em
    c1 = 6.0 * em * em
    c0 = -em * (1.0 + 2.0 * em)

    lo = staircase_l1_gamma(eps)
    hi = 0.5
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        val = ((c3 * mid + c2) * mid + c1) * mid + c0
        if val < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def continuous_staircase_lambda(eps: float, gamma: float) -> float:
    """Exact ternary active probability mass lambda_CS(eps, gamma) for gamma in [0, 1]."""
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    if not (0.0 <= gamma <= 1.0):
        raise ValueError(f"gamma must lie in [0, 1], got {gamma}")
    if eps == 0.0:
        return 1.0
    em = math.exp(-eps)
    one_m_em = -math.expm1(-eps)
    a = one_m_em / (2.0 * (gamma * one_m_em + em))
    if gamma <= 0.5:
        q0 = (1.0 - 2.0 * gamma) * a * em
    else:
        q0 = (2.0 * gamma - 1.0) * a
    return min(1.0, max(0.0, 1.0 - q0))


def continuous_staircase_zcdp(
    eps: float,
    gamma: float | None = None,
    mode: str = "l1",
) -> tuple[float, float]:
    """Exact tight (rho_star, alpha_star) for the eps-DP Continuous Staircase mechanism.

    Args:
        eps: Pure DP parameter (>= 0).
        gamma: Explicit Staircase width parameter in [0, 1]. If None, selected via `mode`.
        mode: Preset selector when `gamma is None`: "l1" (default), "l2", or "min_zcdp".
    """
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    if eps == 0.0:
        return 0.0, 1.0

    if gamma is None:
        if mode == "l1":
            b = math.exp(-0.5 * eps)
            rho = 0.5 * eps * (2.0 - b) * (-math.expm1(-eps))
            return rho, 1.0
        if mode == "l2":
            g = staircase_l2_gamma(eps)
            return ternary_zcdp(eps, continuous_staircase_lambda(eps, g))
        if mode == "min_zcdp":
            g = 0.0
            return ternary_zcdp(eps, continuous_staircase_lambda(eps, g))
        raise ValueError(f"Unknown mode {mode!r}; expected 'l1', 'l2', or 'min_zcdp'")

    lam = continuous_staircase_lambda(eps, gamma)
    return ternary_zcdp(eps, lam)


def discrete_staircase_zcdp(
    eps: float,
    sensitivity: int = 1,
    r: int | None = None,
    mode: str = "l1",
) -> tuple[float, float]:
    """Exact tight (rho_star, alpha_star) for the eps-DP Discrete Staircase mechanism.

    Uses the exact finite-Delta isomorphism lambda_DS(eps, Delta, r) == lambda_CS(eps, (2r-1)/(2*Delta)).

    Args:
        eps: Pure DP parameter (>= 0).
        sensitivity: Positive integer L1 sensitivity Delta >= 1.
        r: Tuning integer in {1, ..., Delta}. If None, selected via `mode`.
        mode: "l1" picks integer r maximizing discrete L1 optimality (~ round to Delta/(1+e^{eps/2})),
              "min_zcdp" picks r = Delta (equivalently r = 1 has identical symmetry? Wait: gamma_eff=(2r-1)/(2*Delta):
              at r=1 -> 1/(2*Delta) <= 1/2, at r=Delta -> 1 - 1/(2*Delta), identical lambda_CS!).
    """
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    if sensitivity < 1 or isinstance(sensitivity, bool) or not isinstance(sensitivity, int):
        raise ValueError(f"sensitivity must be a positive integer >= 1, got {sensitivity}")
    if eps == 0.0:
        return 0.0, 1.0

    delta = sensitivity
    if r is None:
        if mode == "l1":
            # Pick r in {1, ..., delta} minimizing expected |X| under discrete staircase
            em = math.exp(-eps)
            best_r = 1
            best_l1 = float("inf")
            for cand in range(1, delta + 1):
                norm_den = (2 * cand - 1) * (1.0 - em) + 2.0 * delta * em
                # E[|X|] exact closed form: sum_{|i|<cand} |i| + sum_{k>=1} em^k * sum_{j=0}^{delta-1} (cand + (k-1)*delta + j)
                s_core = cand * (cand - 1)  # 2 * sum_{i=1}^{cand-1} i
                # 2 * a * (sum_{k>=1} em^k * [delta*cand + delta*(delta-1)/2 + delta^2*(k-1)])
                # sum_{k>=1} em^k = em/(1-em), sum_{k>=1} (k-1)em^k = em^2/(1-em)^2
                c_blk = delta * cand + 0.5 * delta * (delta - 1)
                s_tail = 2.0 * (c_blk * (em / (1.0 - em)) + (delta * delta) * (em * em / ((1.0 - em) ** 2)))
                a_cand = (1.0 - em) / norm_den
                l1_err = a_cand * (s_core + s_tail)
                if l1_err < best_l1:
                    best_l1 = l1_err
                    best_r = cand
            r = best_r
        elif mode == "min_zcdp":
            r = delta
        else:
            raise ValueError(f"Unknown mode {mode!r}; expected 'l1' or 'min_zcdp'")

    if not (1 <= r <= delta) or isinstance(r, bool) or not isinstance(r, int):
        raise ValueError(f"r must be an integer in 1..{delta}, got {r}")

    gamma_eff = (2 * r - 1) / (2.0 * delta)
    return ternary_zcdp(eps, continuous_staircase_lambda(eps, gamma_eff))


def k_rr_zcdp(eps: float, k: int) -> tuple[float, float]:
    """Exact tight (rho_star, alpha_star) for k-ary Randomized Response for ALL k >= 2."""
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    if k < 2 or isinstance(k, bool) or not isinstance(k, int):
        raise ValueError(f"k must be an integer >= 2, got {k}")
    if eps == 0.0:
        return 0.0, 1.0
    # Avoid overflow for large eps
    if eps > 70.0:
        return eps, 1.0
    e = math.exp(eps)
    lam = (e + 1.0) / (e + k - 1.0)
    return ternary_zcdp(eps, lam)


def rappor_zcdp(eps: float) -> float:
    """Exact tight rho-zCDP for eps-DP RAPPOR (unary symmetric 1-hot): eps * tanh(eps / 4)."""
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    return eps * math.tanh(0.25 * eps)


def permute_and_flip_zcdp(eps: float) -> tuple[float, float]:
    """Exact tight (rho_star, t_star) for eps-DP Permute-and-Flip / Report Noisy Max (Exp).

    Reduces to the exact k=2 worst case max_{t in [0, eps/2]} D_KL(Bern(1 - e^{-t}/2) || Bern(e^{-(eps-t)}/2))
    where t* is the optimal normalized score gap (Theorem 5).
    """
    if eps < 0.0:
        raise ValueError(f"eps must be >= 0, got {eps}")
    if eps == 0.0:
        return 0.0, 0.0
    if eps < 5e-3:
        e2 = eps * eps
        e3 = e2 * eps
        e4 = e2 * e2
        e5 = e4 * eps
        e6 = e3 * e3
        rho = 0.5 * e2 - 0.25 * e3 + (11.0 / 96.0) * e4 - (29.0 / 576.0) * e5 + (263.0 / 11520.0) * e6
        t_st = (0.5 - eps / 12.0) * eps
        return rho, t_st

    def kl_of_t(t: float) -> float:
        # p = 1 - 0.5*exp(-t), q = 0.5*exp(-(eps-t)), 1-p = 0.5*exp(-t), 1-q = 1 - 0.5*exp(-(eps-t))
        et = math.exp(-t)
        em = math.exp(-(eps - t))
        p = 1.0 - 0.5 * et
        q = 0.5 * em
        # Exact cancellation-free log(p/q) = (eps - t) + log(2 - e^{-t}) = (eps - t) + log1p(-0.5*et) + log(2)
        term1 = p * (math.log1p(-0.5 * et) + math.log(2.0) + (eps - t))
        term2 = (0.5 * et) * (-t - math.log(2.0) - math.log1p(-0.5 * em))
        return term1 + term2

    lo = 0.0
    hi = 0.5 * eps
    # Note: for eps > 12, t* shrinks well below eps/2; shrink upper bound smoothly cleanly if needed
    # Wait: golden section on [0, eps/2] is unimodal so 90 steps gives ~1e-19 precision!
    phi_inv = (math.sqrt(5.0) - 1.0) * 0.5
    for _ in range(95):
        c = hi - phi_inv * (hi - lo)
        d = lo + phi_inv * (hi - lo)
        if kl_of_t(c) > kl_of_t(d):
            hi = d
        else:
            lo = c
    t_star = 0.5 * (lo + hi)
    return kl_of_t(t_star), t_star
