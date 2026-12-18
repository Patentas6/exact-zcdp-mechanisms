# Exact zCDP Characterizations for Fundamental Differentially Private Mechanisms

> **Typeset Paper:** Read the complete, publication-ready LaTeX PDF covering all six theorems here: **[`exact_zcdp_theorems.pdf`](exact_zcdp_theorems.pdf)** ([LaTeX source](exact_zcdp_theorems.tex)).

Exact, tight $\rho$-zero-concentrated differential privacy ($\rho$-zCDP) characterizations resolving **all 4 open problem groups** posed in Section 7 of Harrison & Manurangsi (*"Exact zCDP Characterizations for Fundamental Differentially Private Mechanisms"*, **FORC 2026**, [`arXiv:2510.25746`](https://arxiv.org/abs/2510.25746)):

1. **Optimized Unary Encoding (OUE)** (Wang et al., *USENIX Security 2017*)
2. **Continuous Staircase Mechanism** (Geng & Viswanath, *IEEE TIT 2016*)
3. **Discrete Staircase Mechanism** (Geng & Viswanath, *IEEE TIT 2016*)
4. **Permute-and-Flip / Report Noisy Max (`Exp` noise) & Sparse Vector Technique (`AboveThreshold`)**

The first three drop out of a single **Universal Ternary Privacy-Loss zCDP Master Theorem** (with a 1-page elementary hyperbolic proof, also unifying Harrison & Manurangsi's $k$-RR [$k \le 6$, plus Bae 2026 for $k \ge 7$], RAPPOR, and Discrete Laplace [$\Delta = 1$]), while **Permute-and-Flip / Report Noisy Max (`Exp`)** reduces via an exact memoryless $k$-to-$2$ second-order-statistic coupling to an exact 2-candidate KL maximization strictly beating the Laplace mechanism for every $\varepsilon > 0$.

- **Full Typeset Paper (All 6 Theorems):** [`exact_zcdp_theorems.pdf`](exact_zcdp_theorems.pdf) / [`exact_zcdp_theorems.tex`](exact_zcdp_theorems.tex)
- **Theorems 1–4 (Ternary Master, OUE, Continuous & Discrete Staircase):** [`ZCDP_THEOREM_PROOF.md`](ZCDP_THEOREM_PROOF.md)
- **Theorems 5–6 (Permute-and-Flip / RNM(`Exp`) & SVT / `AboveThreshold`):** [`RNM_SVT_THEOREM_PROOF.md`](RNM_SVT_THEOREM_PROOF.md)
- **Zero-Dependency Drop-In Python Library:** [`zcdp_exact.py`](zcdp_exact.py) (uses only stdlib `math`, `max rel err = 1.506e-13` vs 50-digit `mpmath`)
- **Full Verification Suites:** [`verify_zcdp_theorems.py`](verify_zcdp_theorems.py) & [`verify_rnm_svt.py`](verify_rnm_svt.py) (`SymPy` + 50-digit `mpmath` + direct PMF/PDF/MC-coupling checks)

---

## Quick-Start Python Library (`zcdp_exact.py`, Standard Library Only)

```python
import zcdp_exact

# 1. Optimized Unary Encoding (OUE)
rho_oue, alpha_oue = zcdp_exact.oue_zcdp(eps=2.0)        # (0.761594..., 1.0) -> 2.63x tighter than eps^2/2
rho_oue_hi, alpha_hi = zcdp_exact.oue_zcdp(eps=5.0)      # (2.573321..., 1.2690) -> catches KL unsoundness!

# 2. Continuous Staircase (exact closed form for L1-optimal and L2-optimal for ALL eps > 0)
rho_cs_l1, _ = zcdp_exact.continuous_staircase_zcdp(eps=2.0, mode="l1")        # 1.411237...
rho_cs_min, _ = zcdp_exact.continuous_staircase_zcdp(eps=5.0, mode="min_zcdp") # 2.584901 (35.49% below Laplace)

# 3. Discrete Staircase (exact finite-Delta isomorphism gamma_eff = (2r-1)/(2*Delta))
rho_ds, _ = zcdp_exact.discrete_staircase_zcdp(eps=5.0, sensitivity=5, r=5)    # 2.789938 (32.85% below Disc Laplace)

# 4. Permute-and-Flip / Report Noisy Max (Exp noise) — exact k=2 KL reduction for all k >= 2
rho_pf, t_star = zcdp_exact.permute_and_flip_zcdp(eps=2.0)                     # 0.974422... (14.17% below Laplace)

# 5. Harrison-Manurangsi FORC 2026 mechanisms (all k >= 2 for k-RR, plus RAPPOR)
rho_krr, a_krr = zcdp_exact.k_rr_zcdp(eps=0.5, k=7)
rho_rap = zcdp_exact.rappor_zcdp(eps=2.0)
```

---

## Headline Results Summary

1. **Universal Ternary Master Theorem:** Exact critical mass $\lambda_{\text{crit}}(\varepsilon) = \coth^2(\varepsilon/2) - \frac{2}{\varepsilon\tanh(\varepsilon/2)} \in (\frac{1}{3}, 1)$ marks the global transition between $\rho^* = D_{\mathrm{KL}} = \lambda\varepsilon\tanh(\varepsilon/2)$ ($\lambda \ge \lambda_{\text{crit}}$) and a strictly larger interior order $\alpha^* > 1$.
2. **OUE:** $\lambda_{\text{OUE}} \equiv \frac{1}{2}$ for all $d \ge 2$, threshold $\varepsilon^*_{\text{OUE}} = 3.2122305976\ldots$ (`2.0×–3.48×` tighter below threshold; naive KL is **unsound** above threshold: `2.46654` vs true `2.57332` at $\varepsilon = 5$).
3. **Continuous & Discrete Staircase:** Worst-case shift always at $|\delta| = \Delta$; both $\ell_1$-optimal ($\frac{\varepsilon}{2}(2 - e^{-\varepsilon/2})(1 - e^{-\varepsilon})$) and $\ell_2$-optimal obey exact KL zCDP for ALL $\varepsilon > 0$; Discrete Staircase $(\Delta, r)$ maps identically to Continuous Staircase at $\gamma_{\text{eff}} = \frac{2r-1}{2\Delta}$; cuts zCDP up to **35.49%** (Continuous at $\varepsilon=5$) / **32.85%** (Discrete at $\Delta=5, r=5, \varepsilon=5$) vs Laplace.
4. **Permute-and-Flip / Report Noisy Max (`Exp`):** Exact second-order-statistic memoryless coupling reduces every finite $k \ge 2$ to $k = 2$, attained at $\alpha^* = 1^+$ (KL) for all $\varepsilon > 0$, strictly beating Laplace (`0.32966` vs `0.36788` at $\varepsilon = 1$; `6.05073` vs `7.00034` at $\varepsilon = 8$) with small-$\varepsilon$ expansion $\frac{\varepsilon^2}{2} - \frac{\varepsilon^3}{4} + \frac{11}{96}\varepsilon^4 - \dots$
5. **Sparse Vector Technique (`AboveThreshold`):** Noiseless monotonic SVT reaches $\sup_{m \ge 1}\rho^*_m = \varepsilon + e^{-\varepsilon} - 1$; standard DR14 noisy SVT ($b_1=2/\varepsilon, b_2=4/\varepsilon$) exhibits a genuine interior order $\alpha^* \approx 7\text{–}10/\varepsilon$ and is **9.85×–11.11× tighter** than $\varepsilon^2/2$.

---

## Reproducing All Proofs & Checks

```bash
pip install -r requirements.txt
python -u verify_zcdp_theorems.py
python -u verify_rnm_svt.py
```

---

## Transparency / AI Disclosure

All analytic proofs, symbolic (`SymPy`) and high-precision (`mpmath`) verification scripts, Monte Carlo coupling tests, and the zero-dependency `zcdp_exact.py` implementation were developed with AI assistance (Google Antigravity / Gemini) and verified end-to-end deterministically.
