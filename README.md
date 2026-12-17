# Exact zCDP Characterizations for Optimized Unary Encoding & Staircase Mechanisms

Exact, tight $\rho$-zero-concentrated differential privacy ($\rho$-zCDP) characterizations resolving **3 of the 4 explicit open problems** posed in Harrison & Manurangsi (*"Exact zCDP Characterizations for Fundamental Differentially Private Mechanisms"*, **FORC 2026**, [`arXiv:2510.25746`](https://arxiv.org/abs/2510.25746)):

1. **Optimized Unary Encoding (OUE)** (Wang et al., *USENIX Security 2017*)
2. **Continuous Staircase Mechanism** (Geng & Viswanath, *IEEE TIT 2016*)
3. **Discrete Staircase Mechanism** (Geng & Viswanath, *IEEE TIT 2016*)

All three drop out of a single **Universal Ternary Privacy-Loss zCDP Master Theorem** (with a 1-page elementary hyperbolic proof), which also unifies Harrison & Manurangsi's $k$-RR ($k \le 6$, plus Bae 2026 for $k \ge 7$), RAPPOR, and Discrete Laplace ($\Delta = 1$) bounds as 1-line corollaries.

- **Complete Analytic Proof:** [`ZCDP_THEOREM_PROOF.md`](ZCDP_THEOREM_PROOF.md)
- **Zero-Dependency Drop-In Python Library:** [`zcdp_exact.py`](zcdp_exact.py) (uses only `math`, max relative error `1.506e-13` vs 50-digit `mpmath`)
- **Full Verification Harness:** [`verify_zcdp_theorems.py`](verify_zcdp_theorems.py) (`SymPy` + 50-digit `mpmath` + direct $2^d$ PMF / Staircase PDF checks)

---

## Quick-Start Python Library (`zcdp_exact.py`, Standard Library Only)

```python
import zcdp_exact

# 1. Optimized Unary Encoding (OUE)
rho_oue, alpha_oue = zcdp_exact.oue_zcdp(eps=2.0)        # (0.761594..., 1.0) -> 2.63x tighter than eps^2/2
rho_oue_hi, alpha_hi = zcdp_exact.oue_zcdp(eps=5.0)      # (2.573321..., 1.2690) -> catches KL unsoundness!

# 2. Continuous Staircase (exact closed form for L1-optimal and L2-optimal for ALL eps > 0)
rho_cs_l1, _ = zcdp_exact.continuous_staircase_zcdp(eps=2.0, mode="l1")        # 1.411237...
rho_cs_min, _ = zcdp_exact.continuous_staircase_zcdp(eps=5.0, mode="min_zcdp") # 2.584901 (35.5% below Laplace)

# 3. Discrete Staircase (exact finite-Delta isomorphism gamma_eff = (2r-1)/(2*Delta))
rho_ds, _ = zcdp_exact.discrete_staircase_zcdp(eps=5.0, sensitivity=5, r=5)    # 2.756997 (33.6% below Disc Laplace)

# 4. Harrison-Manurangsi FORC 2026 mechanisms (all k >= 2 for k-RR, plus RAPPOR)
rho_krr, a_krr = zcdp_exact.k_rr_zcdp(eps=0.5, k=7)
rho_rap = zcdp_exact.rappor_zcdp(eps=2.0)
```

---

## Headline Results

### 1. Universal Ternary Privacy-Loss Master Theorem
For any mechanism whose worst-case adjacent privacy loss lies in $\{-\varepsilon, 0, +\varepsilon\}$ with active probability mass $\lambda := 1 - q_0 \in (0, 1]$, define:
$$\lambda_{\text{crit}}(\varepsilon) := \coth^2\!\left(\frac{\varepsilon}{2}\right) - \frac{2}{\varepsilon\tanh(\varepsilon/2)} \in \left(\frac{1}{3},\; 1\right).$$
- **KL Phase ($\lambda \ge \lambda_{\text{crit}}(\varepsilon)$):** $\rho^*(\varepsilon, \lambda) = D_{\mathrm{KL}} = \lambda\,\varepsilon\tanh(\varepsilon/2)$ exactly for all Rényi orders $\alpha > 1$.
- **Interior Phase ($0 < \lambda < \lambda_{\text{crit}}(\varepsilon)$):** $\rho^*(\varepsilon, \lambda) > D_{\mathrm{KL}}$ is achieved at a unique finite order $\alpha^*(\varepsilon, \lambda) > 1$ (so naive KL accounting **underestimates** privacy leakage!).

### 2. OUE vs RAPPOR vs Generic $\varepsilon^2/2$ ($\lambda_{\text{OUE}} \equiv \frac{1}{2}$, Threshold $\varepsilon^*_{\text{OUE}} = 3.2122305976\ldots$)

| $\varepsilon$ | Exact OUE $\rho^*$ | Optimal Order $\alpha^*$ | Naive KL ($\frac{\varepsilon}{2}\tanh\frac{\varepsilon}{2}$) | RAPPOR $\varepsilon\tanh\frac{\varepsilon}{4}$ | Generic $\frac{\varepsilon^2}{2}$ | Tightening vs Generic |
|---:|---:|---:|---:|---:|---:|---:|
| `0.100` | `0.0024979` | `1.0000` | `0.0024979` | `0.0024995` | `0.0050000` | **2.00×** |
| `0.500` | `0.0612297` | `1.0000` | `0.0612297` | `0.0621765` | `0.1250000` | **2.04×** |
| `1.000` | `0.2310586` | `1.0000` | `0.2310586` | `0.2449187` | `0.5000000` | **2.16×** |
| `2.000` | `0.7615942` | `1.0000` | `0.7615942` | `0.9242343` | `2.0000000` | **2.63×** |
| `3.212` | `1.4817761` | `1.0000` | `1.4817761` | `2.1385191` | `5.1592127` | **3.48×** *(Phase boundary)* |
| `4.000` | **`1.9500484`** | `1.1913` | `1.9280552` *(Unsound!)* | `3.0463766` | `8.0000000` | **4.10×** |
| `5.000` | **`2.5733209`** | `1.2690` | `2.4665357` *(Unsound!)* | `4.2414182` | `12.5000000` | **4.86×** |
| `10.000` | **`6.0430888`** | `1.2799` | `4.9995460` *(Unsound!)* | `9.8661430` | `50.0000000` | **8.27×** |

### 3. Continuous & Discrete Staircase vs Laplace

- **L1-Optimal Continuous Staircase ($\gamma^* = \frac{1}{1+e^{\varepsilon/2}}$):** Satisfies exact KL zCDP **for ALL $\varepsilon > 0$**:
  $$\rho^*_{\text{CS-L1}}(\varepsilon) = \frac{\varepsilon}{2}\big(2 - e^{-\varepsilon/2}\big)\big(1 - e^{-\varepsilon}\big).$$
- **L2-Optimal Continuous Staircase:** Satisfies $\gamma^*_{\text{L1}} < \gamma^*_{\text{L2}} < \frac{1}{2}$, hence also satisfies exact KL zCDP **for ALL $\varepsilon > 0$**.
- **Min-zCDP Continuous Staircase ($\gamma \in \{0, 1\}$):** Strictly beats Laplace ($\varepsilon + e^{-\varepsilon} - 1$) for **every $\varepsilon > 0$** (**0.6451×** of Laplace at $\varepsilon = 5$, saving **35.5%** privacy budget).
- **Discrete Staircase ($\Delta \ge 1, r \in \{1, \dots, \Delta\}$):** Identical for every finite $\Delta$ to Continuous Staircase at $\gamma_{\text{eff}} = \frac{2r - 1}{2\Delta}$, cutting Discrete Laplace ($\Delta = 5, \varepsilon = 5$) from `4.1548` down to `2.7570` (**-33.6%**).

---

## Reproducing All Proofs & Checks

```bash
pip install -r requirements.txt
python -u verify_zcdp_theorems.py
```

---

## Transparency / AI Disclosure

The proofs, symbolic verification suite (`SymPy` / `mpmath`), and zero-dependency `zcdp_exact.py` implementation were developed with AI assistance (Google Antigravity / Gemini) and checked end-to-end against deterministic symbolic algebra, 50-digit `mpmath`, and direct PMF/PDF evaluations.
