# TP-03 Phase 4 (`PS1-EW`) post-audit soundness summary

\[
\boxed{
\begin{array}{c}
\textbf{NP-02 (1 / PARTIAL — BRANCH-CONDITIONAL TREE-LEVEL 188D BOUNDED): Balanced }\lambda_{h\Delta}=+0.06\textbf{ proves }c_{\min}=+0.0434>0\textbf{ in }\mathbb{R}^{188}\textbf{;}\\
\textbf{BM-LOW \& BM-GUT have no deeper }r=0\textbf{/188D minimum; BM-LR bounded-below \& metastable (}S_E\textbf{ retracted; RGEs/LP OPEN).}\\
\textbf{PERT-01 (1 / PARTIAL — TREE-LEVEL LOCAL SPECTRUM): Computed Haynsworth inertia }(0,12,176)\textbf{ \& }21\times 21\textbf{ gauge spectrum (loops OPEN).}\\
\textbf{LAB-02 (1 / PARTIAL — TREE SMEFT + BOX): Mixed 6-scalar }\Delta F=2\textbf{ (1 TeV), Blanke }W_L\text{-}W_R\textbf{ }Q_4\textbf{ (}\mathrm{GeV}^{-2}\textbf{), Rinaldi }Q_1/Q_4\;n\text{--}\bar{n}\textbf{.}\\
\textbf{COS-01 (1 / PARTIAL — RESONANT WITNESS; BBN/CMB/DM OPEN): Fixed }+\eta_B=+6.12\times 10^{-10}\textbf{ from }z_{\rm rh}=0.2\textbf{ with }A_{\rm eff}=A+\mathbf{1}(C_H/2)^T\textbf{.}
\end{array}
}
\]

## Quantitative Post-Audit Highlights

1. **Gate `NP-02` — Full 188-Field Boundedness, Two-Field Theorem & Truncated UV RGE/CW Diagnostics (`1 / PARTIAL — BRANCH-CONDITIONAL TREE-LEVEL 188D BOUNDED`):**
   - **Exact 2-loop SM instability scale $v_R^{\max}$ (PDG 2024/2026: $m_t = 172.57\pm 0.29$ GeV, $m_h = 125.20\pm 0.11$ GeV, $\alpha_s = 0.1180\pm 0.0009$):**
     central **$v_R^{\max} = 3.17e+10$ GeV**, $\pm 1\sigma$ band $[4.62e+09,\, 4.93e+11]$ GeV, $\pm 2\sigma$ band $[1.06e+09,\, 6.30e+13]$ GeV.
   - **Balanced 3-kernel 17-operator positive-portal branch ($\lambda_{h\Delta} = +0.06$, heavy scalar $m^2 = (0.006, 0.009, 0.012)\,v_R^2$, $\max|\text{portal}| = 0.0767 < \sqrt{4\pi}$):**
     - **Analytic 188-field Cauchy–Schwarz lower bound:** $V_{\rm portal}(\Phi_1, \Phi_{15}, \Delta_R) \ge +0.04335\, r(I_1 + I_{15}) > 0$ everywhere on $\mathbb{R}^{188}\setminus\{0\}$, **proving $V_4 > 0$ across ALL 188 real fields** (Codex's $\Phi_{15}$–$\Delta_R$ ray gives $V_{\rm portal} = +0.06726\,xr > 0$; tilted $e_{27} + 0.1 e_0$ ray gives $+0.06735\,xr > 0$).
     - **`BM-LOW` ($1.00\times 10^7$ GeV):** $\lambda_H^{\rm SM} = +0.02314$, $\lambda_H^{\rm UV} = +0.07769$, $V_{\min}(r=0)/v_R^4 = -0.003002 > V_{\rm vac}/v_R^4 = -0.004125$, no deeper minimum across `1042` 188D rays.
     - **`BM-GUT` ($7.32\times 10^9$ GeV):** $\lambda_H^{\rm SM} = +0.00283$, $\lambda_H^{\rm UV} = +0.05738$, $V_{\min}(r=0)/v_R^4 = -0.004065 > -0.004125$, no deeper minimum across `1042` 188D rays.
     - **`BM-LR` ($5.08\times 10^{13}$ GeV, central $m_t$):** $\lambda_H^{\rm SM} = -0.00863 < 0$, $\lambda_H^{\rm UV} = +0.04592 > 0$ $\implies$ **188D bounded below, metastable** ($V_{\min}(r=0)/v_R^4 = -0.005080 < -0.004125$). The earlier scale-invariant $S_E \simeq 3050$ bounce claim is **RETRACTED** (no tree-level barrier exists at the critical point; a multi-field RG-improved bounce with the radiative/$v_{\rm EW}$ barrier remains **OPEN**).
     - **Honest UV RGE & 1-loop CW scope:** With the exact $\Delta_R$ gauge trace $6\operatorname{Tr}[(M_V^2)^2] = 12.20$ (`BM-LOW`) / `7.33` (`BM-GUT`) / `5.41` (`BM-LR`), the truncated $O(4)\times O(60)$ radial RGE hits a sub-Planckian Landau pole at `6.50e+10` / `4.79e+14` / `9.28e+18` GeV, and the $O(128)$ bidoublet $272\lambda_{\rm bi}^2$ diagnostic hits a pole at `1.76e+10` / `1.81e+14` / `1.57e+19` GeV. The 1-loop CW scan is a **2-field directional diagnostic** (positive at $10\,v_R$); full 138-parameter RGEs & 188D 1-loop stability remain **OPEN**.
     - Phase 3's negative-portal `BM-LR` point ($\lambda_{h\Delta} = -1.648$) remains confirmed **UNBOUNDED BELOW & NON-PERTURBATIVE** ($\lambda_H^{\rm UV} = +41.15 > 4\pi$).

2. **Gate `PERT-01` — Single-Potential EW-Broken Vacuum, Computed 188D Haynsworth Inertia & $21\times 21$ Gauge Spectrum (`1 / PARTIAL — TREE-LEVEL LOCAL SPECTRUM VERIFIED`):**
   - Uses the **exact same** balanced potential and $\lambda_{\rm bi} = \lambda_H^{\rm UV}(v_R)$ as `NP-02`; running tree-level Higgs mass $m_h(v_R) = \sqrt{2\lambda_H^{\rm SM}(v_R)}\,v_{\rm EW}$ = `52.9698` GeV (`BM-LOW`), `18.5401` GeV (`BM-GUT`), `3.9352` GeV (`BM-LR` $-2\sigma$ stable slice), running down via 2-loop SM RGEs to $m_h^{\rm pole} = 125.20$ GeV at $M_t$.
   - Exact computed Haynsworth inertia $\operatorname{In}(H_{188}) = \operatorname{In}(H_{HH}[175\times 175]) + \operatorname{In}(S_{13}[13\times 13]) = (0, 0, 175) + (0, 12, 1) = (0, 12, 176)$ across all benchmarks (ZERO hardcoded literals; max Goldstone eigenvalue in $S_{13}$ $\le 5.53e-12\text{ GeV}^2$), cross-checked against raw unrotated $188\times 188$ Hessians at `Probe-1e5` and `BM-LOW`.

3. **Gate `LAB-02` — Tree-Level SMEFT + Exact Blanke/BBS $W_L$–$W_R$ Box & Rinaldi $n\text{--}\bar{n}$ (`1 / PARTIAL — TREE-LEVEL SMEFT & BOX CHECKS`):**
   - Contracting the **6 actual diagonalized mixed heavy neutral scalar eigenvectors** + 1-loop QCD RG for $(C_4, C_5)$ AND $(C_2, C_3), (\tilde{C}_2, \tilde{C}_3)$ evaluated cleanly at the **1 TeV UTfit scale** (no scale mixing):
     - `BM-LOW`: $|\operatorname{Im} C_4^K(1\text{ TeV})| = 2.58e-21\text{ GeV}^{-2}$ ($< 1.8\times 10^{-17}$), $|C_2^K(1\text{ TeV})| = 2.40e-31\text{ GeV}^{-2}$ ($< 1.2\times 10^{-17}$), $Z_R$ GIM residual `1.11e-15`.
   - **Exact Blanke et al. (arXiv:1111.5014 §3.3.1) $W_L$–$W_R$ box onto $Q_4 = Q_2^{LR}$ ($\mathrm{GeV}^{-2}$):**
     dimensional check at manifest-LRSM $M_{W_R} = 3\text{ TeV}$ gives $|C_4^{K, W_R}(M_W)| = 3.92e-15\text{ GeV}^{-2}$ (matching the classic $\sim 3\text{ TeV}$ BBS bound); at `BM-LOW` $|C_4^{K, W_R}(1\text{ TeV})| = 3.08e-26\text{ GeV}^{-2}$.
   - **Exact Rinaldi et al. (2019, Table V) $d=9$ $n\text{--}\bar{n}$ matching (LO + 1-loop QCD RG $\gamma_{Q_1}^{(0)}=+4$):**
     exact $Q_1, Q_4$ decomposition ($\langle\bar{n}|O^1_{RRR}|n\rangle / \langle\bar{n}|O^2_{RRR}|n\rangle = -4:1$, $\eta_{\rm QCD}(\text{BM-LOW}) = 0.624$); noting $\lambda_{\Delta 4}=1$ violates $\Delta_R$ quartic boundedness ($|\lambda_{\Delta 4}|_{\rm stab,global} = 0.132$), at `BM-LOW` $\tau_{n\bar{n}}(|\lambda_{\Delta 4}|_{\rm stab}) = 3.87e+12$ s ($> 4.7\times 10^8$ s; $\infty$ in `PS1-MM`).

4. **Gate `COS-01` — Consistent-Sign Boltzmann & Resonant Leptogenesis Witnesses (`1 / PARTIAL — RESONANT LEPTOGENESIS WITNESS; BBN/CMB/DM OPEN`):**
   - Fixed consistent baryon sign $\eta_B = +\frac{28}{79}\frac{3}{4}\frac{g_{*s,0}}{g_{*s,{\rm SM}}} N_{B-L}^{\rm final}$ (NO second sign flip), exact Onsager-symmetric spectator + Higgs-asymmetry washout $A_{\rm eff} = A_{\rm lep} + \mathbf{1}(C_H/2)^T$, and ODEs started at the actual declared reheating temperature $z_{\rm rh} = M_1/T_{\rm rh} = 0.2$:
     - Vanilla hierarchical shortfalls: `BM-GUT` (`1639.1x` unfl. / `386.8x` 3-fl.) and `BM-LOW` (`1.19e+06x` unfl. / `2.80e+05x` 3-fl.).
     - Resonant `PS1-EW-gen` witnesses (zero initial abundance at $z_{\rm rh} = 0.2$, $T_{\rm rh} = 5 M_1 < v_R$):
       - `BM-GUT`: $M_{R1} = 1.00\times 10^8$ GeV, $\delta_M = 6.190e-05$ $\implies$ $\eta_B^{(3\text{-fl}, 0)} = +6.120e-10$ (thermal init: `+6.139e-10`).
       - `BM-LOW`: $M_{R1} = 2.00\times 10^5$ GeV, $\delta_M = 1.250e-07$ $\implies$ $\eta_B^{(3\text{-fl}, 0)} = +6.120e-10$ (thermal init: `+6.144e-10`).
   - Kinetic approximations (omitted $\Delta L=1$ scatterings/thermal masses/density-matrix transport), BBN, CMB/recombination, and dark matter remain honestly **OPEN**.

All Phase 4 executable mathematical checks pass (`all_pass = True`).
