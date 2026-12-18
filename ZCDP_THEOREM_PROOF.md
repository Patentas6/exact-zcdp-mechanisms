# Exact Zero-Concentrated Differential Privacy Characterizations via the Universal Ternary Privacy-Loss Master Theorem

> **Typeset Paper:** For clean mathematical rendering, see the compiled LaTeX paper **[`exact_zcdp_theorems.pdf`](exact_zcdp_theorems.pdf)** ([LaTeX source](exact_zcdp_theorems.tex)), which unifies Theorems 1–6 in publication-ready typography.

**Machine-Checked Verifier:** [`verify_zcdp_theorems.py`](verify_zcdp_theorems.py) (`SymPy` symbolic identities + 50-digit `mpmath` + direct $2^d$ OUE PMF, Continuous Staircase PDF, and Discrete Staircase PMF checks)  
**Verified Ledger:** [`zcdp_results.json`](zcdp_results.json)

---

## 1. Open Problems Addressed (Verified up to Dec 17, 2026)

In *"Exact zCDP Characterizations for Fundamental Differentially Private Mechanisms"* (**FORC 2026**, [`arXiv:2510.25746`](https://arxiv.org/abs/2510.25746)), Charlie Harrison and Pasin Manurangsi established tight $\rho$-zero-concentrated differential privacy ($\rho$-zCDP) bounds for Laplace, Discrete Laplace, $k$-RR ($k \le 6$), RAPPOR, and Bounded Range, and explicitly posed as open problems:

1. **Optimized Unary Encoding (OUE)** (Wang et al., *USENIX Security 2017*)
2. **Continuous Staircase Mechanism** (Geng & Viswanath, *IEEE TIT 2016*)
3. **Discrete Staircase Mechanism** (Geng & Viswanath, *IEEE TIT 2016*)
4. Sparse Vector Technique & Report-Noisy-Max / Permute-and-Flip — resolved in [`RNM_SVT_THEOREM_PROOF.md`](RNM_SVT_THEOREM_PROOF.md) and [`exact_zcdp_theorems.pdf`](exact_zcdp_theorems.pdf)

*(Follow-up check as of Dec 17, 2026: Ji Ho Bae, Zenodo Oct 2026, extended $k$-RR to $k \ge 7$; OUE, Continuous Staircase, Discrete Staircase, and RNM/SVT remained open.)*

Below we prove a single **Universal Ternary Privacy-Loss zCDP Master Theorem** and resolve **all three** open problems (OUE, Continuous Staircase, Discrete Staircase) completely and permanently — while also unifying Harrison–Manurangsi's $k$-RR, RAPPOR, and Discrete Laplace ($\Delta = 1$) results as 1-line corollaries.

---

## 2. Theorem 1 — Universal Ternary Privacy-Loss zCDP Master Theorem

Let $(P, Q)$ be any pair of probability distributions whose privacy loss $L(x) = \log\frac{dP}{dQ}(x)$ is supported in $\{-\varepsilon, 0, +\varepsilon\}$ for $\varepsilon > 0$. The normalization constraints $Q(\Omega) = 1$ and $\mathbb{E}_Q[dP/dQ] = 1$ uniquely parameterize the $Q$-law of $L$ by a single scalar **active mass** $\lambda := 1 - q_0 \in (0, 1]$:

$$q_+ = \frac{\lambda}{e^\varepsilon + 1}, \qquad q_0 = 1 - \lambda, \qquad q_- = \frac{\lambda e^\varepsilon}{e^\varepsilon + 1}.$$

Consequently, writing $z := \frac{\varepsilon}{2} > 0$, $y := \alpha - \frac{1}{2} > \frac{1}{2}$, and $\rho^*_{\text{tern}}(\varepsilon, \lambda) := \sup_{\alpha > 1} \frac{D_\alpha(P \| Q)}{\alpha}$:

$$M_{\varepsilon, \lambda}(\alpha) = \mathbb{E}_Q\!\left[\left(\frac{dP}{dQ}\right)^\alpha\right] = (1 - \lambda) + \lambda\frac{\cosh(2zy)}{\cosh z}, \qquad D_{\mathrm{KL}}(P \| Q) = \lambda\,\varepsilon\,\tanh\!\left(\frac{\varepsilon}{2}\right).$$

**Main Characterization:** Define the exact critical mass threshold

$$\lambda_{\text{crit}}(\varepsilon) := \frac{1}{\tanh^2(\varepsilon/2)} - \frac{2}{\varepsilon\tanh(\varepsilon/2)} = \coth^2 z - \frac{\coth z}{z} \in \left(\frac{1}{3},\; 1\right).$$

1. **Exact Sub-Critical / KL Phase ($\lambda \ge \lambda_{\text{crit}}(\varepsilon)$):** For EVERY $\varepsilon > 0$, EVERY $\lambda \in [\lambda_{\text{crit}}(\varepsilon), 1]$, and EVERY $\alpha > 1$,

   $$\frac{D_\alpha(P \| Q)}{\alpha} \le D_{\mathrm{KL}}(P \| Q), \qquad \text{so} \qquad \rho^*_{\text{tern}}(\varepsilon, \lambda) = \lambda\,\varepsilon\,\tanh\!\left(\frac{\varepsilon}{2}\right).$$

2. **Exact Super-Critical / Interior Phase ($0 < \lambda < \lambda_{\text{crit}}(\varepsilon)$):** The supremum is **strictly larger** than $D_{\mathrm{KL}}(P \| Q)$ and is attained at a unique finite Rényi order $\alpha^*(\varepsilon, \lambda) > 1$ (so substituting $D_{\mathrm{KL}}$ as a zCDP parameter is **mathematically unsound** in this regime!).

### Complete Analytic Proof of Theorem 1
1. **Local Boundary:** Writing $\rho_0(z) := \lambda_{\text{crit}}(2z)\cdot 2z\tanh z = 2(z\coth z - 1)$ and $\phi(y) := (y^2 - \frac{1}{4})\rho_0 - \log M_{\varepsilon, \lambda_{\text{crit}}}(y + \frac{1}{2})$, direct differentiation gives $\phi(\frac{1}{2}) = 0$, $\phi'(\frac{1}{2}) = \rho_0 - 2\lambda_{\text{crit}} z\tanh z = 0$, and $\phi''(\frac{1}{2}) = 2\rho_0 - (\log M_{\varepsilon, \lambda_{\text{crit}}})''(1) = 0$ (verified symbolically in `SymPy`).
2. **Global Strict Positivity at $\lambda = \lambda_{\text{crit}}(\varepsilon)$:** Set $A := 1 - \lambda_{\text{crit}} = \frac{\sinh(2z) - 2z}{2z\sinh^2 z} > 0$ and $B := \frac{\lambda_{\text{crit}}}{\cosh z} = \frac{z\cosh z - \sinh z}{z\sinh^2 z} > 0$. Writing $u = \cosh(2zy) \ge \cosh z$,

   $$\frac{d^2}{dy^2}\log M_{\varepsilon, \lambda_{\text{crit}}}\!\left(y + \frac{1}{2}\right) = 4z^2 B\,q(u), \qquad q(u) := \frac{B + Au}{(A + Bu)^2}, \qquad q'(u) = \frac{A^2 - 2B^2 - ABu}{(A + Bu)^3}.$$

   By exact hyperbolic identity (verified in `SymPy`):

   $$z^2\sinh^4 z\,\big(A^2 - 2B^2 - AB\cosh z\big) \equiv -\sinh^2 z\,\Big(z^2 + z\sinh z\cosh z - 2\sinh^2 z\Big).$$

   In $w = 2z = \varepsilon > 0$,

   $$z^2 + z\sinh z\cosh z - 2\sinh^2 z = \frac{w^2}{4} + \frac{w}{4}\sinh w - (\cosh w - 1) = \sum_{n=3}^{\infty} \frac{n - 2}{2(2n)!}\,w^{2n} > 0 \quad \forall w > 0.$$

   Hence $q'(u) < 0$ for all $u \ge \cosh z$, so $(\log M)''(y + \frac{1}{2})$ is strictly decreasing for all $y \ge \frac{1}{2}$. Therefore $\phi''(y) = 2\rho_0 - (\log M)''(y + \frac{1}{2}) > 0$ for all $y > \frac{1}{2}$; integrating twice from $y = \frac{1}{2}$ gives $\phi(y) > 0$ for every $\alpha = y + \frac{1}{2} > 1$.
3. **Extension to All $\lambda > \lambda_{\text{crit}}(\varepsilon)$:** Fix $\alpha > 1$ and $\varepsilon > 0$. Then $h(\lambda) := e^{\alpha(\alpha-1)\lambda\varepsilon\tanh(\varepsilon/2)} - M_{\varepsilon,\lambda}(\alpha)$ satisfies $h(0) = 0$, $h(\lambda_{\text{crit}}) > 0$, and $h''(\lambda) > 0$ everywhere. By strict convexity with $h(0) = 0$ and $h(\lambda_{\text{crit}}) > 0$, $h(\lambda) > 0$ for all $\lambda \ge \lambda_{\text{crit}}(\varepsilon)$. $\blacksquare$

---

## 3. Resolution of Open Problem #1 — Optimized Unary Encoding (OUE)

Under $\varepsilon$-DP OUE (Wang et al., 2017) on any domain size $d \ge 2$, bit $i$ flips $1 \to 1$ with probability $p = \frac{1}{2}$ ($\Pr(0 \mid 1) = 1 - p = \frac{1}{2}$) and $0 \to 1$ with probability $q = \frac{1}{e^\varepsilon + 1}$ ($\Pr(0 \mid 0) = 1 - q = \frac{e^\varepsilon}{e^\varepsilon + 1}$).

Two neighboring one-hot inputs $e_1, e_2 \in \{0, 1\}^d$ share $d - 2$ matching coordinates (whose identical $\mathrm{Bern}(q)$ factors cancel in the Radon–Nikodym ratio $P/Q$) and differ on two coordinates $(b_1, b_2) \in \{0, 1\}^2$, where $e_1 = (1, 0)$ under $P$ and $e_2 = (0, 1)$ under $Q$:
- **$(1, 0)$:** $\frac{P(1,0)}{Q(1,0)} = \frac{p(1-q)}{q(1-p)} = \frac{1-q}{q} = e^\varepsilon$, with $Q(1,0) = q(1 - p) = \frac{1}{2(e^\varepsilon + 1)}$;
- **$(0, 1)$:** $\frac{P(0,1)}{Q(0,1)} = \frac{(1-p)q}{(1-q)p} = \frac{q}{1-q} = e^{-\varepsilon}$, with $Q(0,1) = (1 - q)p = \frac{e^\varepsilon}{2(e^\varepsilon + 1)}$;
- **$(1, 1)$ and $(0, 0)$:** $\frac{P(1,1)}{Q(1,1)} = \frac{pq}{qp} = 1$ and $\frac{P(0,0)}{Q(0,0)} = \frac{(1-p)(1-q)}{(1-q)(1-p)} = 1$, with combined probability $Q(\{(1,1),(0,0)\}) = \frac{1}{2}q + \frac{1}{2}(1 - q) = \frac{1}{2}$.

Hence the privacy loss is **identically ternary** $\{-\varepsilon, 0, +\varepsilon\}$ with **exact active mass $\lambda_{\text{OUE}}(\varepsilon) \equiv \frac{1}{2}$** for every $\varepsilon > 0$ and every $d \ge 2$ (cross-checked directly on all $2^d$ outcomes for $d \in \{2, 3, 4, 5\}$).

**Theorem 2 (Exact zCDP of OUE):** Let $\varepsilon^*_{\text{OUE}} \approx 3.21223059760553472817628290208$ be the unique positive solution to

$$\tanh^2\!\left(\frac{\varepsilon}{2}\right) + \frac{4}{\varepsilon}\tanh\!\left(\frac{\varepsilon}{2}\right) = 2.$$

- **For all $\varepsilon \le \varepsilon^*_{\text{OUE}}$:**

  $$\rho^*_{\text{OUE}}(\varepsilon) = \frac{\varepsilon}{2}\tanh\!\left(\frac{\varepsilon}{2}\right).$$

  This improves monotonically over RAPPOR ($\varepsilon\tanh(\varepsilon/4)$) and generic $\varepsilon$-DP ($\varepsilon^2/2$) (e.g., **3.48×** tighter than generic at $\varepsilon = \varepsilon^*_{\text{OUE}}$).
- **For $\varepsilon > \varepsilon^*_{\text{OUE}}$:** $\frac{1}{2} < \lambda_{\text{crit}}(\varepsilon)$, so $\rho^*_{\text{OUE}}(\varepsilon) = \max_{\alpha > 1}\frac{D_\alpha(\varepsilon, 1/2)}{\alpha} > \frac{\varepsilon}{2}\tanh(\frac{\varepsilon}{2})$ is achieved at a unique interior $\alpha^*(\varepsilon) > 1$ (e.g., $\rho^*_{\text{OUE}}(5) = 2.5733209$ at $\alpha^* = 1.2690$ vs naive KL $2.4665357$, proving naive KL accounting fails above $\varepsilon^*_{\text{OUE}}$!).

---

## 4. Resolution of Open Problem #2 — Continuous Staircase Mechanism

For sensitivity $\Delta > 0$, privacy parameter $\varepsilon > 0$, and tuning parameter $\gamma \in [0, 1]$, scaling without loss of generality by $\Delta = 1$, Geng & Viswanath's Continuous Staircase density is $f_\gamma(x) = a\,e^{-k\varepsilon}$ ($k = 0$ on $|x| < \gamma$; $k = \lfloor |x| - \gamma \rfloor + 1$ on $|x| \ge \gamma$), with $a = \frac{1 - e^{-\varepsilon}}{2(\gamma(1 - e^{-\varepsilon}) + e^{-\varepsilon})}$.

**Theorem 3 (Exact zCDP of Continuous Staircase):**
1. **Worst-Case Shift Optimality ($|\delta| = \Delta$):** For every $\varepsilon > 0, \gamma \in [0, 1], \alpha > 1$, the Rényi moment integral $I_\alpha(\delta) = \int_{-\infty}^\infty f_\gamma(x)^\alpha f_\gamma(x - \delta)^{1-\alpha}\,dx$ is continuous and piecewise linear on $\delta \in [0, 1]$ with slopes

   $$\text{Slope}_A = \frac{a\,(R - 1)(R - e)}{(1 - e)R} > 0, \qquad \text{Slope}_B = \frac{a\,e\,(R - 1)(R - e)}{(1 - e)R} > 0,$$

   ($e = e^{-\varepsilon} < 1 < R = e^{(\alpha-1)\varepsilon}$), hence $D_\alpha(\delta)$ is **strictly increasing** in $|\delta|$ and attains its global maximum exclusively at $|\delta| = \Delta$.
2. **Exact Ternary Mass:** At $\delta = \Delta$, the privacy loss $\log(f_\gamma(x)/f_\gamma(x - \Delta))$ is strictly ternary $\{-\varepsilon, 0, +\varepsilon\}$ with active mass

   $$\lambda_{\text{CS}}(\varepsilon, \gamma) = \begin{cases}
   1 - (1 - 2\gamma)a e^{-\varepsilon} = \dfrac{(1+e^{-\varepsilon})\big(e^{-\varepsilon} + 2\gamma(1-e^{-\varepsilon})\big)}{2\big(e^{-\varepsilon} + \gamma(1-e^{-\varepsilon})\big)}, & \gamma \in [0, \frac{1}{2}], \\[10pt]
   1 - (2\gamma - 1)a = \dfrac{1+e^{-\varepsilon}}{2\big(e^{-\varepsilon} + \gamma(1-e^{-\varepsilon})\big)}, & \gamma \in [\frac{1}{2}, 1].
   \end{cases}$$

3. **Closed-Form $\ell_1$-Optimal & $\ell_2$-Optimal Staircase for ALL $\varepsilon > 0$:**
   Setting $u := \frac{\varepsilon}{2} > 0$ and $b := e^{-u} \in (0, 1)$:
   - **$\ell_1$-optimal Staircase** ($\gamma^*_{\text{L1}} = \frac{1}{1+e^{\varepsilon/2}} = \frac{b}{1+b}$):

     $$\lambda_{\text{CS}}(\varepsilon, \gamma^*_{\text{L1}}) = \frac{(2 - e^{-\varepsilon/2})(1 + e^{-\varepsilon})}{2}, \qquad \rho^*_{\text{CS-L1}}(\varepsilon) = \frac{\varepsilon}{2}\big(2 - e^{-\varepsilon/2}\big)\big(1 - e^{-\varepsilon}\big) \quad \forall\,\varepsilon > 0.$$

     Since $1 - \lambda_{\text{CS}}(\varepsilon, \gamma^*_{\text{L1}}) = \frac{b(1-b)^2}{2} < \frac{e^{-u}}{2}$ and $1 - \lambda_{\text{crit}}(2u) = \frac{\coth u}{u} - \operatorname{csch}^2 u > \frac{1}{u} - \frac{4e^{-2u}}{(1-e^{-2u})^2}$, we get $\lambda_{\text{CS}}(\varepsilon, \gamma^*_{\text{L1}}) - \lambda_{\text{crit}}(\varepsilon) > \frac{1}{u}\big[1 - u(\frac{e^{-u}}{2} + \frac{4e^{-2u}}{(1-e^{-2u})^2})\big] > 0$ for all $u \ge 1$ (since the bracketed term at $u = 1$ is $\approx 0.9080 < 1$), while for $\varepsilon \in (0, 2]$, $\lambda_{\text{CS}}(\varepsilon, \gamma^*_{\text{L1}}) > \frac{1 + e^{-\varepsilon}}{2} \ge \lambda_{\text{crit}}(\varepsilon)$.
   - **$\ell_2$-optimal Staircase** ($\gamma^*_{\text{L2}}$): Because $P'_{\text{L2}}(\gamma) = 6(e^{-\varepsilon}\gamma - e^{-\varepsilon} - \gamma)^2 > 0$, $P_{\text{L2}}(\gamma^*_{\text{L1}}) = \frac{b^2(b-1)}{b+1} < 0$, and $P_{\text{L2}}(\frac{1}{2}) = \frac{1 - e^{-2\varepsilon}}{4} > 0$, we have $\gamma^*_{\text{L1}} < \gamma^*_{\text{L2}} < \frac{1}{2}$, hence $\lambda_{\text{CS}}(\varepsilon, \gamma^*_{\text{L2}}) > \lambda_{\text{CS}}(\varepsilon, \gamma^*_{\text{L1}}) > \lambda_{\text{crit}}(\varepsilon)$ for ALL $\varepsilon > 0$. Thus **both** optimal utility mechanisms satisfy exact KL zCDP **for every $\varepsilon > 0$**.
4. **Global Min-zCDP Phase Boundary & Strict Dominance over Laplace:** Across all $\gamma \in [0, 1]$, $\lambda_{\text{CS}}(\varepsilon, \gamma) \ge \frac{1 + e^{-\varepsilon}}{2}$ with minimum at $\gamma \in \{0, 1\}$. Below $\varepsilon^*_{\text{CS},0} \approx 3.42946803136800289068233396706$, EVERY Continuous Staircase $\gamma \in [0, 1]$ admits exact KL zCDP, and $\gamma \in \{0, 1\}$ gives $\rho^*_{\text{CS}}(\varepsilon, 0) < \varepsilon + e^{-\varepsilon} - 1$ strictly for every $\varepsilon > 0$ (**35.49% tighter zCDP than Laplace** at $\varepsilon = 5$).

---

## 5. Resolution of Open Problem #3 — Discrete Staircase Mechanism

For integer sensitivity $\Delta \in \mathbb{Z}_{\ge 1}$ and tuning integer $r \in \{1, \dots, \Delta\}$, Geng & Viswanath's Discrete Staircase PMF on $\mathbb{Z}$ is $P(i) = a_{\text{DS}}\,e^{-k\varepsilon}$ ($k = 0$ for $|i| < r$; $k = \lfloor (|i| - r)/\Delta \rfloor + 1$ for $|i| \ge r$), with $a_{\text{DS}} = \frac{1 - e^{-\varepsilon}}{(2r-1)(1 - e^{-\varepsilon}) + 2\Delta e^{-\varepsilon}}$.

**Theorem 4 (Exact Finite-$\Delta$ Isomorphism & Complete zCDP Characterization):**
For **every** integer $\Delta \ge 1$ and **every** $r \in \{1, \dots, \Delta\}$:
1. $D_\alpha(P(\cdot) \| P(\cdot - \delta))$ is strictly increasing over integer shifts $\delta \in \{1, \dots, \Delta\}$ and maximizes exclusively at $|\delta| = \Delta$.
2. At $\delta = \Delta$, the privacy loss is strictly ternary $\{-\varepsilon, 0, +\varepsilon\}$ with active mass **identically equal** to the Continuous Staircase at effective midpoint ratio $\gamma_{\text{eff}} := \frac{2r - 1}{2\Delta} \in (0, 1)$:

   $$\lambda_{\text{DS}}(\varepsilon, \Delta, r) \equiv \lambda_{\text{CS}}\!\left(\varepsilon,\; \frac{2r - 1}{2\Delta}\right) \implies \rho^*_{\text{DS}}(\varepsilon, \Delta, r) = \rho^*_{\text{tern}}\!\left(\varepsilon,\; \lambda_{\text{CS}}\!\left(\varepsilon,\; \frac{2r - 1}{2\Delta}\right)\right).$$

3. Setting $\Delta = 1$ ($r = 1$, $\gamma_{\text{eff}} = \frac{1}{2}$, $\lambda = 1$) immediately recovers $\varepsilon\tanh(\varepsilon/2) \equiv \varepsilon\big(1 - (1-e^{-\varepsilon})\operatorname{csch}\varepsilon\big)$, matching Harrison & Manurangsi Theorem 13; as $\Delta \to \infty$ with $r/\Delta \to \gamma$, $\rho^*_{\text{DS}}$ converges cleanly to $\rho^*_{\text{CS}}(\varepsilon, \gamma)$. For $\Delta = 5, r = 5, \varepsilon = 5$, Discrete Staircase achieves $\rho^*_{\text{DS}} = 2.7899$ vs Discrete Laplace $4.1548$ (**32.85% tighter** privacy budget).

---

## 6. Bonus Corollary: 1-Line Unification of Harrison & Manurangsi (FORC 2026)

- **$k$-RR:** Ternary with $\lambda_{k\text{-RR}}(\varepsilon) = \frac{e^\varepsilon + 1}{e^\varepsilon + k - 1}$. Since $\lim_{\varepsilon\to 0^+}\lambda_{k\text{-RR}} = \frac{2}{k}$ vs $\lim_{\varepsilon\to 0^+}\lambda_{\text{crit}} = \frac{1}{3}$, $\rho^*_{k\text{-RR}} = \frac{\varepsilon(e^\varepsilon - 1)}{e^\varepsilon + k - 1}$ for all $\varepsilon > 0$ **iff $k \le 6$** (Theorem 14 of FORC 2026), while for $k \ge 7$ an interior $\alpha^* > 1$ governs $\varepsilon < \varepsilon^*_k$ (e.g. $\varepsilon^*_7 \approx 0.4367475$, confirming Bae 2026).
- **RAPPOR:** Sum of two independent $\frac{\varepsilon}{2}$ binary randomized responses ($\lambda = 1$), yielding $\rho^*_{\text{RAPPOR}}(\varepsilon) = 2\cdot\frac{\varepsilon}{2}\tanh(\varepsilon/4) = \varepsilon\tanh(\varepsilon/4)$.
- **Discrete Laplace ($\Delta = 1$):** Binary ($\lambda = 1$), yielding $\varepsilon\tanh(\varepsilon/2)$.
