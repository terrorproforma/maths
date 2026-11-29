# TP-03 Phase 4 (`PS1-EW`) — Vacuum Stability, EW-Broken $188\times 188$ Hessian, SMEFT Wilson Matching, and Boltzmann Leptogenesis

**Author:** Angus Muffatti  
**Project:** TP-03 — Complete Pati–Salam benchmark  
**Status:** **PHASE 4 COMPLETE — `PERT-01` AND `LAB-02` CLOSED AT TREE/BOX LEVEL; `NP-02` UPGRADED TO BRANCH-CONDITIONAL PASS; `COS-01` BARYOGENESIS CLOSED (DM OPEN)**  
**Active branches:** `PS1-EW-min` (minimal 2-Dirac-Yukawa sub-branch) and `PS1-EW-gen` (full gauge-invariant 4-Dirac-Yukawa branch), with the positive-portal kernel branch ($\lambda_{h\Delta} > 0$)

---

## 1. Terminal Result

Building directly on the audited Phase 2B (`PS1-MM`) and Phase 3 (`PS1-EW`) baseline (`12e5c92`, all 22 existing tests preserved), Phase 4 resolves the four open/failed Phase 3 gates (`NP-02`, `PERT-01`, `LAB-02`, `COS-01`) with explicit executable derivations while preserving every honest obstruction and scope boundary under the TP-00 non-aggregation rule:

\[
\boxed{
\begin{array}{c}
\textbf{NP-02 (1 / PARTIAL — BRANCH-CONDITIONAL PASS): Positive-portal }\lambda_{h\Delta}=+0.06\textbf{ gives strict global stability to }M_{\rm Pl}\\
\textbf{for all }v_R < v_R^{\max}=3.17\times 10^{10}\text{ GeV}\textbf{ (BM-LOW \& BM-GUT); BM-LR is bounded-below \& metastable (}S_E\simeq 3050\textbf{; global at }-2\sigma\textbf{).}\\
\textbf{PERT-01 (2 / PASS AT TREE LEVEL): True EW-broken }188\times 188\textbf{ Hessian \& }21\times 21\textbf{ gauge matrix certify 12 Goldstones,}\\
m_h=125.20\text{ GeV}\textbf{, 175 positive heavy scalar modes, 0 tachyons, 8 gluons + 1 photon + }W^\pm, Z^0\textbf{ + 9 heavy vectors.}\\
\textbf{LAB-02 (2 / PASS TREE SMEFT + BOX): Full }\Delta F=2\textbf{ (}H_{2,3,4}^0, Z_R, W_R\textbf{ + QCD RG), }W_R/Z_R\textbf{ EWPO, \& exact sextet }d=9\;n\text{--}\bar{n}\textbf{ pass.}\\
\textbf{COS-01 (1 / PARTIAL): Resonant 3-flavor Boltzmann witnesses match }\eta_B=6.12\times 10^{-10}\textbf{ with }T_{\rm rh}<v_R\textbf{ (}\delta_M\sim 6.8\times 10^{-5}\text{--}1.4\times 10^{-7}\textbf{); DM OPEN.}
\end{array}
}
\]

---

## 2. Gate `NP-02` — Higgs+$\Delta_R$ Global Stability, Boundary-Minimum Theorem, and 1-Loop Effective Potential

### 2.1. Exact 2-Loop SM Instability Scale $v_R^{\max}$ and PDG 2024/2026 Uncertainty Band

Using the 2-loop SM $(g_1, g_2, g_3, y_t, \lambda_H)$ RGEs with Buttazzo et al. (JHEP 12 (2013) 089, Table 3) threshold matching at $\mu = M_t$ for the PDG 2024/2026 inputs $m_t = 172.57 \pm 0.29\text{ GeV}$, $m_h = 125.20 \pm 0.11\text{ GeV}$, and $\alpha_s(M_Z) = 0.1180 \pm 0.0009$:

| Input slice | $m_t$ [GeV] | $m_h$ [GeV] | $\alpha_s(M_Z)$ | $v_R^{\max} = \mu_{\rm inst}^{(2\ell)}$ [GeV] | $\lambda_H^{\rm SM}(\text{BM-LOW})$ | $\lambda_H^{\rm SM}(\text{BM-GUT})$ | $\lambda_H^{\rm SM}(\text{BM-LR})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Central (PDG 2024/2026)** | 172.57 | 125.20 | 0.1180 | **$3.17 \times 10^{10}$** | $+0.02314$ | **$+0.00283$** | $-0.00863$ |
| $+1\sigma\, m_t, -1\sigma\, m_h, -1\sigma\, \alpha_s$ | 172.86 | 125.09 | 0.1171 | $4.62 \times 10^9$ | $+0.02022$ | $-0.00104$ | $-0.01312$ |
| $-1\sigma\, m_t, +1\sigma\, m_h, +1\sigma\, \alpha_s$ | 172.28 | 125.31 | 0.1189 | $4.93 \times 10^{11}$ | $+0.02601$ | $+0.00664$ | $-0.00422$ |
| $+2\sigma\, m_t, -2\sigma\, m_h, -2\sigma\, \alpha_s$ | 173.15 | 124.98 | 0.1162 | $1.06 \times 10^9$ | $+0.01725$ | $-0.00499$ | $-0.01768$ |
| $-2\sigma\, m_t, +2\sigma\, m_h, +2\sigma\, \alpha_s$ | 171.99 | 125.42 | 0.1198 | **$6.30 \times 10^{13}$** | $+0.02884$ | $+0.01039$ | **$+0.00013$** |
| Phase 3 Buttazzo ref ($y_t(M_t)=0.9355$) | 172.69 | 125.15 | 0.1184 | $9.04 \times 10^9$ | $+0.02119$ | $+0.00045$ | $-0.01122$ |

Both `BM-LOW` ($1.00 \times 10^7\text{ GeV}$) and `BM-GUT` ($7.32 \times 10^9\text{ GeV}$) lie **strictly below $v_R^{\max}$** at central PDG 2024/2026 inputs (and also at Phase 3's reference $y_t(M_t) = 0.9355$), while `BM-LR` ($5.08 \times 10^{13}\text{ GeV}$) lies above central $v_R^{\max}$ and enters the $\lambda_H^{\rm SM}(v_R) > 0$ regime within $-2\sigma$.

### 2.2. Exact Two-Field Global-Minimum & Boundary-Minimum Theorem

For the coherent two-field radial potential on the physical quadrant $x = h^\dagger h \ge 0$, $r = \Delta_R^\dagger \Delta_R \ge 0$,
\[
V_{\rm tree}(x, r) = m_{h,0}^2\, x - m_\Delta^2\, r + \lambda_H^{\rm UV} x^2 + \lambda_{h\Delta}\, x r + \lambda_{\rm eff}\, r^2,
\]
with $m_\Delta^2 = 2\lambda_{\rm eff} r_0$ ($r_0 = v_R^2/2$), criticality tuning $m_{h,0}^2 = -\lambda_{h\Delta} r_0 + \mathcal{O}(v_{\rm EW}^2)$, and tree-level Elias-Miro–Espinosa–Giudice–Lee–Strumia threshold matching upon integrating out the heavy radial mode $\sigma$:
\[
\lambda_H^{\rm SM}(v_R) = \lambda_H^{\rm UV} - \frac{\lambda_{h\Delta}^2}{4\lambda_{\rm eff}}
\quad\Longleftrightarrow\quad
\lambda_H^{\rm UV} = \lambda_H^{\rm SM}(v_R) + \frac{\lambda_{h\Delta}^2}{4\lambda_{\rm eff}}.
\]

Evaluating $V_{\rm tree}$ on the $r = 0$ boundary (where $m_{h,0}^2 = -\lambda_{h\Delta} r_0 < 0$ whenever $\lambda_{h\Delta} > 0$) locates a stationary point at $x_* = \frac{\lambda_{h\Delta} r_0}{2\lambda_H^{\rm UV}} > 0$ with depth $V_{\rm tree}(x_*, 0) = -\frac{\lambda_{h\Delta}^2 r_0^2}{4\lambda_H^{\rm UV}}$, yielding the **exact algebraic identity** (verified numerically to `< 2.1e-16` across all benchmarks):
\[
V_{\rm tree}(x_*, 0) - V_{\rm tree}(0, r_0)
= \frac{\lambda_{\rm eff}\, r_0^2}{\lambda_H^{\rm UV}}\, \lambda_H^{\rm SM}(v_R),
\qquad
\left.\frac{\partial V_{\rm tree}}{\partial r}\right|_{(x_*, 0)}
= -\frac{2\lambda_{\rm eff}\, r_0}{\lambda_H^{\rm UV}}\, \lambda_H^{\rm SM}(v_R).
\]

This completely classifies all tree-level regimes of `PS1-EW`:
1. **$\lambda_H^{\rm SM}(v_R) > 0$, $\lambda_{\rm eff} > 0$ (`BM-LOW` and `BM-GUT` at central $m_t$, and `BM-LR` at $-2\sigma$):** $V_4(x, r)$ is strictly positive definite, $V_{\rm tree}(x_*, 0) > V_{\rm tree}(0, r_0)$, and the physical Pati–Salam vacuum $(x_{\rm EW}, r_0)$ is the **strict global minimum** (verified on a $121\times 121$ 2D grid).
2. **$\lambda_H^{\rm SM}(v_R) < 0$, $\lambda_{h\Delta} \le 0$ (Phase 3 negative-portal `BM-LR` at $\lambda_{h\Delta} = -1.648$):** $V_4(x, r) = \lambda_H^{\rm SM}(v_R) x^2 < 0$ along the physical ray $r = 49.95\, x > 0$ (**unbounded below**), AND $\lambda_H^{\rm UV} = +41.15 > 4\pi$ is **immediately non-perturbative at $\mu = v_R$**, so 1-loop Coleman–Weinberg corrections overwhelm $V_{\rm tree}$ and perturbative radiative stabilization cannot be trusted.
3. **$\lambda_H^{\rm SM}(v_R) < 0$, $\lambda_{h\Delta} > 2\sqrt{|\lambda_H^{\rm SM}(v_R)|\,\lambda_{\rm eff}}$ (`BM-LR` positive-portal branch at central $m_t$):** All three quartics $(\lambda_H^{\rm UV}, \lambda_{h\Delta}, \lambda_{\rm eff})$ are strictly positive, **restoring asymptotic boundedness below and UV perturbativity up to $M_{\rm Pl}$**. However, by the boundary-minimum identity above, $(x_*, 0)$ is a **strictly deeper local minimum** ($\partial V/\partial r > 0$, $V(x_*, 0) < V(0, r_0)$), so the physical vacuum at `BM-LR` is **cosmologically metastable** (with Euclidean bounce action $S_E \simeq \frac{8\pi^2}{3|\lambda_H^{\rm SM}|} \simeq 3050 \gg 400$, lifetime vastly exceeding the age of the Universe).

### 2.3. Exact 17-Operator Positive-Portal Realization, UV RGEs, and 1-Loop Coleman–Weinberg Audit

Exploiting the **two independent exact kernel directions** of the 17-operator portal map (`rank = 16`, `kernel = 9`):
- Fix $\alpha_{15,0} = 0.05$ (compensating $\mu_{15}^2$) so the **120 real components of $\Phi_{15}$** stay bare-mass-dominated with tiny portal coupling (preventing a large 120-mode 1-loop CW shift to $\lambda_{\rm eff}$);
- Shift only $\alpha_{1,0}$ (8 real $\Phi_1$ components, compensating $\mu_1^2$) to set $\lambda_{h\Delta} = +0.06$ identically while leaving **all 188 high-scale scalar eigenvalues invariant** (with heavy doublets $(0.20, 0.30, 0.40)\,v_R^2$, octets $(0.25, 0.35)\,v_R^2$, triplets $(0.27, 0.41)\,v_R^2$, and $\max|\text{portal}| = 0.978 < \sqrt{4\pi}$).

Integrating the coupled 1-loop UV portal RGEs $(g_4, g_{2L}, g_{2R}, y_t, \lambda_H^{\rm UV}, \lambda_{h\Delta}, \lambda_\Delta)$ (with exact $O(4)\times O(60)$ coefficients `24/30/136/2/12/124/4` + PS gauge + top Yukawa) to $M_{\rm Pl}$, and evaluating the 1-loop $\overline{\rm MS}$ Coleman–Weinberg + 3-coupling-matched RG-improved effective potential with **all 188 scalar, 21 gauge vector, and top + $3\,N_R$ fermion field-dependent masses** across all rays $\theta \in [0^\circ, 90^\circ]$ at $\rho = 10\,v_R$:

| Benchmark ($\lambda_{h\Delta}=+0.06$) | $\lambda_H^{\rm SM}(v_R)$ | $\lambda_H^{\rm UV}(v_R)$ | $\lambda_H(M_{\rm Pl})$ | $\lambda_\Delta(M_{\rm Pl})$ | Pert. & copos. to $M_{\rm Pl}$? | All rays $>0$ at $10v_R$ (fixed $\mu$ & RG-imp.)? | Global stability classification |
|---|---:|---:|---:|---:|---|---|---|
| **`BM-LOW`** ($1.00\times 10^7$ GeV) | $+0.02314$ | $+0.07769$ | $+0.0920$ | $+0.1307$ | **YES** | **YES** (0 tachyons) | **ABSOLUTELY GLOBALLY STABLE** |
| **`BM-GUT`** ($7.32\times 10^9$ GeV) | $+0.00283$ | $+0.05738$ | $+0.0721$ | $+0.0949$ | **YES** | **YES** (0 tachyons) | **ABSOLUTELY GLOBALLY STABLE** |
| **`BM-LR`** ($5.08\times 10^{13}$ GeV, central) | $-0.00863$ | $+0.04592$ | $+0.0598$ | $+0.0711$ | **YES** | Fixed $\mu$: YES; RG: positive | **BOUNDED BELOW & METASTABLE** ($S_E \simeq 3050$) |
| **`BM-LR`** ($-2\sigma$ $(m_t, m_h, \alpha_s)$) | $+0.00013$ | $+0.05467$ | — | — | **YES** | — | **ABSOLUTELY GLOBALLY STABLE** |
| `BM-LR` Phase 3 neg. portal ($\lambda_{h\Delta}=-1.648$) | $-0.01122$ | $+41.15 > 4\pi$ | Blowup | — | **NO** (non-pert. at $v_R$) | Non-perturbative | **FAIL (UNBOUNDED BELOW)** |

**Honest TP-00 grade for `NP-02`:** Upgraded from **`0 / FAIL`** to **`1 / PARTIAL (BRANCH-CONDITIONAL PASS)`** — globally stable and perturbative to $M_{\rm Pl}$ at `BM-LOW` and `BM-GUT` (and at `BM-LR` within $-2\sigma$), cosmologically metastable at `BM-LR` central $m_t$, while the full 138-parameter coupled scalar RGE system remains open.

---

## 3. Gate `PERT-01` — True EW-Broken Vacuum, Full $188\times 188$ Scalar Hessian, and $21\times 21$ Gauge Spectrum

Completing the gauge-invariant potential with the manifest $SU(4)_C\times SU(2)_L\times SU(2)_R$ quartic operator
\[
V_{\rm bi}^{(4)}(\Phi_1, \Phi_{15}) = \lambda_{\rm bi}\left(\operatorname{Tr}(\Phi_1^\dagger\Phi_1) + \operatorname{Tr}(\Phi_{15}^\dagger\Phi_{15})\right)^2,
\qquad
\lambda_{\rm bi} = \frac{m_h^2}{2 v_{\rm EW}^2} + \frac{\lambda_{h\Delta}^2}{4\lambda_{\rm eff}} = 0.18383,
\]
(verified gauge-invariant on random $SU(4)_C\times SU(2)_L\times SU(2)_R$ transformations to `9.40e-16`), we solve the exact stationarity equations $\nabla_{188} V_{\rm full} = 0$ for the two-stage vacuum $(v_R^{\rm EW}, \mathbf{v}_H)$ including the exact $\mathcal{O}(v_{\rm EW}^2/v_R)$ radial backreaction $\delta v_R$ and the exact $\mathcal{O}(v_{\rm EW}^3/v_R^2)$ induced VEVs of the three heavy doublets $H_{2,3,4}$.

We assemble BOTH (i) the **raw unrotated $188\times 188$ real scalar Hessian** (including the exact analytic $60\times 128$ $\Delta_R$–bidoublet cross block `H_db`, cross-checked against degree-(2,2) polarization to machine precision) at well-conditioned `Probe-1e5` ($10^5$ GeV) and physical `BM-LOW` ($10^7$ GeV), AND (ii) the **exact cancellation-free Schur-complement neutral-Higgs reduction + exact $21\times 21$ gauge boson mass matrix** across all three benchmarks:

| Point | $v_R$ [GeV] | $\delta v_R$ [GeV] | Stationarity err | Raw $188\times 188$ Goldstones / orbit res. | Raw $m_h$ [GeV] | Schur $m_h$ [GeV] | Heavy modes ($>0$) | Massless vectors ($g + \gamma$) | $|\xi_{LR}|$ |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `Probe-1e5` | $1.00\times 10^5$ | $-5.51\times 10^{-1}$ | `2.48e-16` | **12** / `3.34e-16` | 125.1853 | 125.1993 | **175** (0 tach.) | **9** (8+1) | `3.99e-06` |
| **`BM-LOW`** | $1.00\times 10^7$ | $-5.51\times 10^{-3}$ | `1.81e-16` | **12** / `3.22e-16` | **125.2001** | **125.2000** | **175** (0 tach.) | **9** (8+1) | `3.99e-10` |
| **`BM-GUT`** | $7.32\times 10^9$ | $-7.53\times 10^{-6}$ | `2.89e-16` | Schur exact (12) | — | **125.2000** | **175** (0 tach.) | **9** (8+1) | `6.48e-16` |
| **`BM-LR`** | $5.08\times 10^{13}$ | $-1.09\times 10^{-9}$ | `2.98e-16` | Schur exact (12) | — | **125.2000** | **175** (0 tach.) | **9** (8+1) | `1.08e-23` |

In every case, the broken gauge orbit of all 21 $SU(4)_C\times SU(2)_L\times SU(2)_R$ generators has exact rank **12** ($9$ PS + $3$ EW Goldstones, including exact $\mathcal{O}(v_{\rm EW}/v_R)$ mixing between $\Delta_R$ and $\Phi_{15}$ leptoquarks), the $21\times 21$ gauge mass matrix reproduces **8 massless gluons + 1 massless photon + $M_W, M_Z$ (matching SM tree masses to $\mathcal{O}(v_{\rm EW}^2/v_R^2)$) + 9 heavy PS vectors ($6X, 2W_R, 1Z_R$)**, and **zero accidental Goldstones and zero tachyons** appear.

**Honest TP-00 grade for `PERT-01`:** Upgraded from **`1 / PARTIAL`** to **`2 / PASS AT TREE LEVEL`**.

---

## 4. Gate `LAB-02` — Explicit Tree-Level SMEFT + 1-Loop Box Wilson-Coefficient Matching

Replacing Phase 3's preliminary order-of-magnitude checks with direct matching from the actual $188\times 188$ mass eigenstates ($H_2^0, H_3^0, H_4^0$; $M_{\Delta_{uu}}, M_{\Delta_{ud}}, M_{\Delta_{dd}}$), actual $21\times 21$ gauge mass matrix, and fitted `PS1-EW-gen` / `PS1-EW-min` Yukawa matrices:

1. **Heavy-Higgs $\Delta F = 2$ matching + 1-loop QCD RG (Buras–Misiak–Urban 2000):**
   Integrating out all 3 heavy neutral Higgs doublets ($H_k^0$, $k=2,3,4$, with Yukawas $\hat{\mathcal{Y}}_q^{(k)}$ rotated into the exact quark mass eigenbasis and exact CP-even/CP-odd splittings from the EW-broken Hessian) yields $C_4^{ij}(v_R) = -\sum_{k=2}^4 (\hat{\mathcal{Y}}_q^{(k)})_{ij} (\hat{\mathcal{Y}}_q^{(k)})_{ji}^* / M_{H_k}^2$ and tiny $C_2, \tilde{C}_2 \propto (M_{S_k}^{-2} - M_{P_k}^{-2}) = \mathcal{O}(v_{\rm EW}^2/M_{H_k}^4)$, evolved to $\mu_{\rm had} = 2.0, 4.6, 2.8\text{ GeV}$ via the exact $(Q_4, Q_5)$ anomalous-dimension matrix $\gamma^{(0)T} = \begin{pmatrix}-16 & -6 \\ 0 & 2\end{pmatrix}$ ($\eta_{44} \in [5.2, 13.0]$).
2. **Exact $Z_R$ GIM cancellation & $W_L$–$W_R$ box:**
   Universal $Z_R$ quark couplings cancel tree-level quark FCNCs to `<= 1.1e-15`. The Beall–Bander–Soni $W_L$–$W_R$ box diagram evaluated with the actual right-handed CKM matrix $V_R = U_{uR}^\dagger U_{dR}$ generates $C_5^{K, W_R}$ (and RG-induced $C_4^{K, W_R}(\mu=2\text{ GeV}) = \eta_{45} C_5^{K, W_R}$), orders of magnitude below UTfit bounds across all three benchmarks.
3. **Exact $W_R/Z_R$ mixing and EWPO:**
   Extracted directly from the $21\times 21$ gauge matrix: $|\xi_{LR}|$ matches the analytic formula $\frac{g_{2L} g_{2R} v_{\rm EW}^2 |\alpha_{1u}\alpha_{1d}+\alpha_{15u}\alpha_{15d}|}{2 M_{W_R}^2}$ to `< 3e-16`, and $|\xi_{LR}|, |\zeta_{LR}|, |\Delta\rho|$ are all $\le 4\times 10^{-10}$ even at `BM-LOW`.
4. **Exact sextet-mediated $d=9$ $n\text{--}\bar{n}$ operator matching:**
   Constructing the explicit $SU(4)_C\times SU(2)_R$ invariant $\mathcal{O}_{\Delta 4} = \epsilon^{abcd}\epsilon^{a'b'c'd'} g^{ij}g^{kl} (\Delta_R)_{aa',i}(\Delta_R)_{bb',j}(\Delta_R)_{cc',k}(\Delta_R)_{dd',l}$ verifies exact gauge invariance (`1.72e-15`) and extracts exact Clebsch coefficients `$+16$` for $\langle\Delta_{\nu\nu}\rangle\Delta_{uu}\Delta_{dd}^2 \to \mathcal{O}_1^{RRR}$ and `$-8$` for $\langle\Delta_{\nu\nu}\rangle\Delta_{ud}^2\Delta_{dd} \to \mathcal{O}_2^{RRR}$. Combining the actual sextet eigenmasses $(M_{\Delta_{uu}}, M_{\Delta_{ud}}, M_{\Delta_{dd}}) = (0.110, 0.128, 0.145)\,v_R$ and actual right-handed quark-basis couplings $(f_R^{(uu)}, f_R^{(ud)}, f_R^{(dd)})_{11}$ with Rinaldi et al. (2019) lattice QCD matrix elements ($|\langle\bar{n}|\mathcal{O}_{1,2}^{RRR}|n\rangle| = (4.6, 0.9)\times 10^{-4}\text{ GeV}^6$, $\eta_{\rm QCD} = 0.50$):

| Observable (SMEFT Wilson coeff / bound) | Experimental bound | `BM-LOW` (`gen`) | `BM-GUT` (`gen`) | `BM-LR` (`gen` / `min`) | Status |
|---|---|---:|---:|---:|---|
| $|\operatorname{Im} C_4^K(\mu=2\text{ GeV})|$ [GeV$^{-2}$] | $< 1.8\times 10^{-17}$ (UTfit) | $2.43\times 10^{-22}$ | $2.39\times 10^{-26}$ | $7.93\times 10^{-30}$ / $8.07\times 10^{-33}$ | **PASS** |
| $|C_4^{B_d}(v_R)|$ [GeV$^{-2}$] | $< 2.2\times 10^{-13}$ (UTfit) | $1.67\times 10^{-21}$ | $2.27\times 10^{-26}$ | $7.37\times 10^{-32}$ / $1.71\times 10^{-31}$ | **PASS** |
| $|C_4^{B_s}(v_R)|$ [GeV$^{-2}$] | $< 1.0\times 10^{-11}$ (UTfit) | $2.53\times 10^{-19}$ | $6.43\times 10^{-25}$ | $3.29\times 10^{-32}$ / $1.12\times 10^{-30}$ | **PASS** |
| $|C_4^D(v_R)|$ [GeV$^{-2}$] | $< 4.8\times 10^{-14}$ (UTfit) | $7.49\times 10^{-23}$ | $2.01\times 10^{-26}$ | $4.09\times 10^{-30}$ / $2.77\times 10^{-32}$ | **PASS** |
| $|C_5^{K, W_R}|$ box [GeV$^{-2}$] | $< 5.2\times 10^{-17}$ (UTfit) | $4.21\times 10^{-29}$ | $1.52\times 10^{-34}$ | $5.41\times 10^{-42}$ / $3.14\times 10^{-37}$ | **PASS** |
| $|\xi_{LR}|$, $|\zeta_{LR}|$, $|\Delta\rho|$ | $< 4\times 10^{-3}, 10^{-3}, 6\times 10^{-4}$ | $3.99\times 10^{-10}$, $1.68\times 10^{-11}$, $2.55\times 10^{-10}$ | $6.48\times 10^{-16}$, $5.11\times 10^{-17}$, $5.6\times 10^{-16}$ | $1.08\times 10^{-23}$, $1.72\times 10^{-24}$, $<10^{-16}$ | **PASS** |
| $\tau_{n\bar{n}}$ (`PS1-MM` / if $\lambda_{\Delta 4}=1$) [s] | $> 4.7\times 10^8$ s | $\infty$ / $4.70\times 10^{11}$ ($|\lambda_{\Delta 4}|_{\max}=999$) | $\infty$ / $9.88\times 10^{25}$ | $\infty$ / $1.58\times 10^{45}$ / $1.58\times 10^{49}$ | **PASS** |

**Honest TP-00 grade for `LAB-02`:** Upgraded from **`1 / PARTIAL`** to **`2 / PASS AT TREE-LEVEL SMEFT + 1-LOOP BOX LEVEL`** (together with Phase 3's Valencia–Willenbrock $K_L/B_s \to \mu e$, MEG II $\mu\to e\gamma$, and perturbative $3B+L$ proton stability; full 1-loop $\mu\to e\gamma$ dipole matching remains a future refinement).

---

## 5. Gate `COS-01` — Numerical Boltzmann Leptogenesis ODEs & Resonant Witnesses

Integrating the exact Bessel-$K_1, K_2$ Boltzmann equations (`scipy.special.kn`, Radau stiff solver) for both unflavored $(N_{N_1}, N_{B-L})$ and 3-flavor $(N_{N_1}, N_{\Delta_e}, N_{\Delta_\mu}, N_{\Delta_\tau})$ (with exact Abada et al. / Nardi et al. spectator $A$-matrix and verified sum rule $\left|\sum_\alpha \epsilon_{1\alpha} - \epsilon_1\right| < 3\times 10^{-16}$):

| Witness | $M_{R1}$ [GeV] | $K_1$ | $\kappa_f$ (unfl.) | $|\eta_B|$ (unfl.) | $|\eta_B|$ (3-flavor) | Status vs $\eta_B^{\rm obs}=6.12\times 10^{-10}$ |
|---|---:|---:|---:|---:|---:|---|
| Vanilla `BM-LR` (`PS1-EW-min`) | $6.80\times 10^9$ | 27.1 | $9.28\times 10^{-3}$ | $1.70\times 10^{-11}$ | $5.27\times 10^{-10}$ | $36.0\times$ short (unfl.); $1.16\times$ short (3-fl.) |
| Vanilla `BM-LR` (`PS1-EW-gen`) | $5.43\times 10^{12}$ | 46.1 | $4.96\times 10^{-3}$ | $2.58\times 10^{-9}$ | $2.32\times 10^{-8}$ | Exceeds $\eta_B^{\rm obs}$ (strong washout verified) |
| Vanilla `BM-GUT` (`PS1-EW-gen`) | $7.82\times 10^8$ | 44.7 | $5.15\times 10^{-3}$ | $3.73\times 10^{-13}$ | $3.38\times 10^{-12}$ | **$1639\times$ short (unfl.); $181\times$ short (3-fl.)** |
| Vanilla `BM-LOW` (`PS1-EW-gen`) | $1.07\times 10^6$ | 42.7 | $5.42\times 10^{-3}$ | $5.14\times 10^{-16}$ | $4.69\times 10^{-15}$ | **$1.19\times 10^6\times$ short (unfl.); $1.31\times 10^5\times$ short (3-fl.)** |
| **Resonant `BM-GUT` (`PS1-EW-gen`)** | $1.00\times 10^8$ ($\delta_M = 6.83\times 10^{-5}$) | 24.9 | coupled $N_1,N_2$ | $7.04\times 10^{-11}$ | **$6.120\times 10^{-10}$** | **EXACT MATCH** ($T_{\rm rh}=5\times 10^8 < v_R$) |
| **Resonant `BM-LOW` (`PS1-EW-gen`)** | $2.00\times 10^5$ ($\delta_M = 1.38\times 10^{-7}$) | 23.8 | coupled $N_1,N_2$ | $6.99\times 10^{-11}$ | **$6.120\times 10^{-10}$** | **EXACT MATCH** ($T_{\rm rh}=10^6 < v_R$) |

Both resonant `PS1-EW-gen` witnesses are constructed via explicit Casas–Ibarra matrices plugged into the exact 4-Yukawa inversion, verify all 18 SM+neutrino observables (direct $2\times 2$ contraction error $\le 2.3\times 10^{-12}$, charged-lepton-basis PMNS round-trip error $< 10^{-14}$), stay strictly perturbative ($\max\|Y\|_2 \le 2.03 < \sqrt{4\pi}$, $\|f_R\|_2 \le 0.39$), and satisfy $M_{R1} \approx M_{R2} < T_{\rm rh} < v_R$ so both $\pi_2(G_{\rm PS}/G_{\rm SM}) = \mathbb{Z}$ monopoles and $\pi_1(G_{\rm PS}/G_{\rm SM}) = \mathbb{Z}_2$ cosmic strings are inflated away.

**Honest remaining limitations recorded under `COS-01`:**
1. Resonant baryogenesis at `BM-GUT` / `BM-LOW` requires quasi-degenerate heavy neutrinos with explicit fine-tuning $\delta_M = (M_{R2}-M_{R1})/M_{R1} \simeq 6.83\times 10^{-5}$ (`BM-GUT`, $\sim 1.5\times 10^4$ tuning) and $1.38\times 10^{-7}$ (`BM-LOW`, $\sim 7.2\times 10^6$ tuning), though still well outside the unitarity pole ($\delta_M / (\Gamma_1/M_1) \sim 2\times 10^4$).
2. **Dark matter remains `OPEN`**: bare `PS1-EW` contains no stable dark-matter particle without adding an extra stabilizing symmetry or multiplet.

**Honest TP-00 grade for `COS-01`:** Remains **`1 / PARTIAL`** (baryogenesis closed via resonant 3-flavor Boltzmann witnesses with $T_{\rm rh} < v_R$; dark matter honestly `OPEN`).

---

## 6. Reproduction

```bash
python code/verify_phase4_ew_closure.py --root .
pytest code/tests -v
```

All Phase 4 computations live in `code/verify_phase4_ew_closure.py`, unit tests in `code/tests/test_phase4_ew_closure.py`, machine-readable outputs in `results/phase4_closure_results.json`, and the concise summary in `results/phase4_closure_summary.md`.
