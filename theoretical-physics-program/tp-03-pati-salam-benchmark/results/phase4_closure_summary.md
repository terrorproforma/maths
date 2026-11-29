# TP-03 Phase 4 (`PS1-EW`) closure summary

\[
\boxed{
\begin{array}{c}
\textbf{NP-02 (PARTIAL / BRANCH-CONDITIONAL PASS): Positive-portal }\lambda_{h\Delta}=+0.06\textbf{ gives global stability to }M_{\rm Pl}\textbf{ at BM-LOW \& BM-GUT;}\\
\textbf{BM-LR is bounded-below \& metastable (}S_E\simeq 3050\textbf{) at central }m_t\textbf{ (globally stable at }-2\sigma\textbf{).}\\
\textbf{PERT-01 (PASS AT TREE LEVEL): True EW-broken }188\times 188\textbf{ Hessian certifies 12 Goldstones, }m_h=125.20\text{ GeV}\textbf{, 175 heavy modes, 0 tachyons.}\\
\textbf{LAB-02 (PASS TREE SMEFT + BOX): Full }\Delta F=2\textbf{ (}H_{2,3,4}^0, Z_R, W_R\textbf{), }W_R/Z_R\textbf{ EWPO, \& sextet }d=9\;n\text{--}\bar{n}\textbf{ pass across all 3 benchmarks.}\\
\textbf{COS-01 (PARTIAL): Resonant 3-flavor Boltzmann witnesses hit }\eta_B=6.12\times 10^{-10}\textbf{ with }T_{\rm rh}<v_R\textbf{ (}\delta_M\sim 6.8\times 10^{-5}\text{--}1.4\times 10^{-7}\textbf{); DM OPEN.}
\end{array}
}
\]

## Quantitative Closure Highlights

1. **Gate `NP-02` — Higgs+$\Delta_R$ Global Stability & 1-Loop Coleman–Weinberg Effective Potential (`1 / PARTIAL — BRANCH-CONDITIONAL PASS`):**
   - **Exact 2-loop SM instability scale $v_R^{\max}$ (PDG 2024/2026: $m_t = 172.57\pm 0.29$ GeV, $m_h = 125.20\pm 0.11$ GeV, $\alpha_s = 0.1180\pm 0.0009$):**
     central **$v_R^{\max} = 3.17e+10$ GeV**, $\pm 1\sigma$ band $[4.62e+09,\, 4.93e+11]$ GeV, $\pm 2\sigma$ band $[1.06e+09,\, 6.30e+13]$ GeV.
   - **Exact 17-operator positive-portal kernel shift ($\lambda_{h\Delta} = +0.06$, $\max|\text{portal}| = 0.978 < \sqrt{4\pi}$):**
     - `BM-LOW` ($1.00\times 10^7$ GeV): $\lambda_H^{\rm SM} = +0.02314$, $\lambda_H^{\rm UV} = +0.07769$ $\implies$ **strictly globally stable & UV-perturbative to $M_{\rm Pl}$** ($\lambda_H(M_{\rm Pl}) = +0.0920$).
     - `BM-GUT` ($7.32\times 10^9$ GeV): $\lambda_H^{\rm SM} = +0.00283$, $\lambda_H^{\rm UV} = +0.05738$ $\implies$ **strictly globally stable & UV-perturbative to $M_{\rm Pl}$** ($\lambda_H(M_{\rm Pl}) = +0.0721$).
     - `BM-LR` ($5.08\times 10^{13}$ GeV): $\lambda_H^{\rm SM} = -0.00863 < 0$, $\lambda_H^{\rm UV} = +0.04592 > 0$ $\implies$ **asymptotically bounded below & UV-perturbative to $M_{\rm Pl}$**, with exact boundary-minimum theorem $V(x_*, 0) - V(0, r_0) = \frac{\lambda_{\rm eff} r_0^2}{\lambda_H^{\rm UV}}\lambda_H^{\rm SM}(v_R) < 0$ (verified to `2.10e-16`), proving `BM-LR` is **cosmologically metastable** ($S_E \simeq 3050 \gg 400$; becomes **absolutely globally stable** within $-2\sigma$ where $v_R^{\max} = 6.30e+13$ GeV).
     - Phase 3's negative-portal `BM-LR` point ($\lambda_{h\Delta} = -1.648$) is confirmed both **unbounded below** AND **immediately non-perturbative** ($\lambda_H^{\rm UV} = +41.15 > 4\pi$).

2. **Gate `PERT-01` — True EW-Broken Vacuum, Full $188\times 188$ Hessian & $21\times 21$ Gauge Spectrum (`2 / PASS AT TREE LEVEL`):**
   - $V_{\rm bi}^{(4)} = \lambda_{\rm bi}(I_1 + I_{15})^2$ verifies $SU(4)_C\times SU(2)_L\times SU(2)_R$ invariance to `9.40e-16`.
   - Full raw unrotated $188\times 188$ real Hessian at the true EW-broken vacuum:
     - `Probe-1e5`: **12 exact Goldstones** (rank-12 gauge orbit residual `3.34e-16`), $m_h = 125.1853$ GeV, **175 positive heavy modes**, **0 tachyons**.
     - `BM-LOW` ($10^7$ GeV): **12 exact Goldstones** (orbit residual `3.22e-16`), $m_h = 125.2001$ GeV, **175 positive heavy modes**, **0 tachyons**.
   - Exact Schur-complement + $21\times 21$ gauge spectrum across ALL three benchmarks: stationarity residual $< 10^{-12}$, $m_h = 125.2000$ / `125.2000` / `125.2000` GeV, **9 massless gauge bosons** (8 gluons + 1 photon) + exact $M_W, M_Z$ + 9 heavy PS vectors.

3. **Gate `LAB-02` — Full Tree-Level SMEFT + 1-Loop Box Wilson-Coefficient Matching (`2 / PASS AT TREE-LEVEL SMEFT + BOX LEVEL`):**
   - Integrating out ALL 3 heavy neutral Higgs doublets ($H_2^0, H_3^0, H_4^0$) + 1-loop QCD RG running:
     - `BM-LOW` ($10^7$ GeV): $|\operatorname{Im} C_4^K(\mu=2\text{ GeV})| = 2.43e-22\text{ GeV}^{-2}$ (vs UTfit $1.8\times 10^{-17}$), $|C_5^{K, W_R}| = 4.21e-29\text{ GeV}^{-2}$, $Z_R$ GIM residual `1.11e-15`.
     - Exact gauge mixing at `BM-LOW`: $|\xi_{LR}| = 3.99e-10$ ($< 4\times 10^{-3}$), $|\zeta_{LR}| = 1.68e-11$ ($< 10^{-3}$), $|\Delta\rho| = 2.55e-10$ ($< 6\times 10^{-4}$).
     - Exact $SU(4)_C\times SU(2)_R$ sextet $d=9$ $n\text{--}\bar{n}$ matching (invariance `1.72e-15`, Clebsch $+16:-8$, Rinaldi et al. lattice matrix elements): at `BM-LOW`, $\tau_{n\bar{n}}(\lambda_{\Delta 4}=1) = 4.70e+11$ s ($> 4.7\times 10^8$ s; exact $\infty$ in `PS1-MM` by $U(1)_\Delta$).

4. **Gate `COS-01` — Boltzmann & Resonant Leptogenesis (`1 / PARTIAL — BARYOGENESIS CLOSED VIA RESONANT WITNESS; DM OPEN`):**
   - Exact Bessel-$K_1, K_2$ Boltzmann ODEs confirm the vanilla hierarchical shortfall at `BM-GUT` (`1639.1x` unflavored, `181.1x` 3-flavor) and `BM-LOW` (`1.19e+06x` unflavored, `1.31e+05x` 3-flavor).
   - Explicit perturbative `PS1-EW-gen` resonant witnesses (matching all 18 SM+neutrino observables to `< 1e-12` and $T_{\rm rh} < v_R$, avoiding $\pi_2=\mathbb{Z}$ monopoles & $\pi_1=\mathbb{Z}_2$ strings):
     - `BM-GUT`: $M_{R1} = 1.00\times 10^8$ GeV, $\delta_M = 6.830e-05$ $\implies$ $\eta_B^{(3\text{-fl})} = 6.120e-10$ (unflavored: `7.042e-11`).
     - `BM-LOW`: $M_{R1} = 2.00\times 10^5$ GeV, $\delta_M = 1.385e-07$ $\implies$ $\eta_B^{(3\text{-fl})} = 6.120e-10$ (unflavored: `6.992e-11`).
   - Dark matter remains honestly **OPEN** (no ad-hoc DM candidate in bare `PS1-EW`).

All Phase 4 executable mathematical checks pass (`all_pass = True`).
