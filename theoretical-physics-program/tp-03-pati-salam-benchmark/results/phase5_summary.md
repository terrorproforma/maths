# TP-03 Phase 5 (`PS1-EW`) Quantitative Summary

## 1. Target 3A (`NP-02`, `PERT-01`, `PERT-05`) — Exact Machacek–Vaughn UV RGEs, Sharp Landau-Pole Floor & Full 188D CW
- **Exact Machacek–Vaughn group-theory verification:** Casimir error `2.22e-16`, 5-invariant $\Delta_R^4$ Euler error `1.33e-15`, scalar closure `1.99e-13`, gauge closure `2.84e-14`, portal Casimir $A$-term check `4.44e-15`.
- **Sharp Gauge-Generated Landau-Pole Floor:** Even at ZERO initial scalar quartics, $SU(4)_C\times SU(2)_R$ gauge box loops into $\Phi_{15}$ ($256\lambda_{15}^2$) and $\Delta_R$ ($136\lambda_\Delta^2$) force a sub-Planckian Landau pole for ALL $v_R < v_R^{\rm Pl,min} = 1.12e+12$ GeV:
  - `BM-LOW` ($10^7$ GeV): Phase 4 LP `2.06e+10` GeV (zero-quartic floor `5.54e+11` GeV).
  - `BM-GUT` ($7.32\times 10^9$ GeV): Phase 4 LP `1.60e+14` GeV (zero-quartic floor `1.90e+16` GeV $< M_{\rm GUT} = 8.15\times 10^{16}$ GeV).
  - `BM-LR` ($5.08\times 10^{13}$ GeV): Phase 4 uniform LP `5.24e+18` GeV; decoupled small-quartic witness ($\lambda_1=0.1258, \lambda_{15}=0.003, \lambda_\Delta=0.008, \lambda_{h\Delta}=0.025$) is **PERTURBATIVE TO $M_{\rm Pl}$** (`max|lam(M_Pl)| = 0.3109`) and **188D quartic bounded below** (`c_min = 0.01803 > 0`, globally stable at $-2\sigma$).
- **Full Direct $188\times 188$ + $21\times 21$ 1-Loop Coleman–Weinberg & Threshold $\Delta\lambda_H^{(1\text{-loop})}(v_R)$:**
  - Direct $H_{188}(\phi)$ verified vs Phase 3 vacuum to `7.81e-18` and vs random 188D finite differences to `7.20e-08`.
  - All 6 physical & adversarial rays (radial $\Delta_R$, Higgs $h$, $45^\circ$ $(h,\Delta_R)$, $\Phi_{15}$–$\Delta_R$, tilted $e_{27}+0.1e_0$, color-octet $\Omega$–$\Delta_R$) are strictly positive at $10\,v_R$ (both $\mu=v_R$ and $\mu=\rho$).
  - Exact 1-loop finite threshold at `BM-GUT`: direct $\Delta\lambda_H^{\rm direct}(v_R) = -0.01772$ (`175` heavy scalars `-0.01474`, `9` heavy vectors `-0.00297`); at the natural heavy-scalar scale $\mu_S = 0.101\,v_R$, $\Delta\lambda_H^{\rm direct}(\mu_S) = +0.01094$, shifting $v_R^{\max}$ from `3.17e+10` GeV to `2.93e+08` GeV (status: `FINITE_BELOW_M_PL`).

## 2. Target 3B (`LAB-02`) — Vector Leptoquark $X_\mu$ Decays & 1-Loop LFV / $b\to s\gamma$ Dipoles
- **Tree-level $X_\mu$ ($\eta_S(M_X\to 2\text{ GeV}) = 2.529$ at `BM-LOW`):**
  - Aligned Valencia–Willenbrock floor: $M_X \ge 2369$ TeV ($v_R \ge 4.13e+06$ GeV).
  - `BM-LOW` ($M_X = 5738$ TeV): $\mathrm{BR}(K_L\to\mu e) = 1.37e-13$ (`aligned: 1.37e-13 < 4.7e-12`), $\mathrm{BR}(K^+\to\pi^+\mu^+ e^-) = 8.72e-17$, $\mathrm{BR}(B_s\to\mu e) = 1.04e-22$.
- **1-Loop Charged-Lepton FV & $b\to s\gamma$ at `BM-LOW` (`BM-GUT` / `BM-LR` deeply suppressed):**
  - $\mathrm{BR}(\mu\to e\gamma) = 2.47e-25$ (`< 3.1e-13` MEG II; `< 1.5e-13` combined), $\mathrm{BR}(\mu\to 3e) = 4.70e-21$ (`< 1.0e-12`), $\mathrm{CR}(\mu\to e,\mathrm{Au}) = 1.22e-24$ (`< 7.0e-13`), $\mathrm{CR}(\mu\to e,\mathrm{Ti}) = 1.68e-24$ (`< 4.3e-12`).
  - $b\to s\gamma$: $|\Delta C_7^{\rm eff}(m_b)| = 6.53e-09$ (`BM-LOW`), `1.22e-14` (`BM-GUT`), `2.53e-22` (`BM-LR`) — all $\ll 0.05$ (manifest-LRSM $\xi_{LR}=4\times 10^{-3}$ sanity check gives `0.132 > 0.05`).

## 3. Target 3C (`COS-01`) — $\Delta L=1$ Scatterings + Thermal Masses + DMPT Quantum Transport & BBN / DM Audit
- **`BM-GUT` ($M_1 = 10^8$ GeV, $z_{\rm rh} = 0.2$):** adding $\Delta L=1$ scatterings + thermal masses shifts $\eta_B$ at fixed Phase 4 $\delta_M$ by `-2.1%` (refit $\delta_M = 6.057e-05$); adding DMPT coherent oscillations boosts $\eta_B$ by `2.00x` (decay-only) / `1.96x` (full $\Delta L=1$+thermal), relaxing degeneracy tuning to $\delta_M = 1.211e-04$ (`1.96x` Phase 4).
- **`BM-LOW` ($M_1 = 2\times 10^5$ GeV, $z_{\rm rh} = 0.2$):** $\Delta L=1$ + thermal masses shifts $\eta_B$ by `-2.7%` (refit $\delta_M = 1.216e-07$); DMPT coherent oscillations boost $\eta_B$ by `2.00x` (decay-only) / `1.95x` (full), relaxing tuning to $\delta_M = 2.433e-07$ (`1.95x` Phase 4).
- **BBN / $\Delta N_{\rm eff}$ & Bare-`PS1-EW` DM No-Go:** Active benchmarks have $\tau_{N_1} \le 9.60e-21$ s ($\Delta N_{\rm eff} = 0$); even 3 hypothetical light $\nu_R$ decouple at $T_{\rm dec} \ge 5.69e+03$ GeV giving $\Delta N_{\rm eff} = 0.141 < 0.285$. Bare `PS1-EW` has **zero** stable DM particles on the active benchmarks, and a hypothetical thermal keV $N_1$ ($\ge 5.3$ keV Ly-$\alpha$ floor) overcloses by `>= 47x` and violates X-ray bounds against $m_1 = 0.015$ eV — confirming honestly why `COS-01` stays `1 / PARTIAL`.

All Phase 5 executable mathematical checks pass (`all_pass = True`, `failed_checks = []`).
