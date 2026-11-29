# TP-03 Phase 6 (`PS1-EW`) Quantitative Summary

## 1. Target 4A (`PERT-01` / `NP-02`) — Exact 1-Loop Higgs Wave-Function Matching ($\delta Z_H^{(1\ell)}$) & 1-Loop RG-Scale-Invariance Proof
- **Exact 188D+21D+$N_R$ identities (`BM-GUT`):** Goldstone Ward identity $V_{h, G_V, b} = \pm (m_b^2/M_V) g_{Vhb}$ verified across all $9\times 188$ pairs to `1.90e-17`; heavy-gauge Casimir sum rule $\sum g_{Vhb}^2 = 4 w_{15} g_4^2 + \frac34 g_{2R}^2 - \frac14 g_{Y,\rm tree}^2 = 1.023987$ verified to `2.22e-16`; Landau-gauge anomalous-dimension slope $\mu\partial_\mu \delta Z_H^{\rm gauge} = 2\gamma_H^{\rm heavy\,gauge}(\xi=0)$ verified to `4.16e-16`.
- **Exact $\delta Z_H^{(1\ell)}(\mu = v_R)$ breakdown (`BM-GUT` / `BM-LOW` / `BM-LR`):**
  - `BM-GUT`: $\delta Z_H = -0.042583$ (scalars `+4.739365e-04`, Landau-gauge 9 heavy vectors `-0.043057`, 3 $N_R$ `+1.160e-07`), giving $2\lambda_H^{\rm EFT}\delta Z_H = -2.414434e-04$.
  - `BM-LOW`: $\delta Z_H = -0.048868$, $2\lambda_H^{\rm EFT}\delta Z_H = -2.261677e-03$.
  - `BM-LR` ($-2\sigma$, $Y_\nu \sim O(0.2)$): $\delta Z_H = -0.037169$ ($N_R$ piece `+8.295493e-04`), $2\lambda_H^{\rm EFT}\delta Z_H = -9.494490e-06$.
- **1-Loop RG-Scale-Invariance Proof ($\mu \in [0.1 v_R, 2 v_R]$):** Exact $\mu\partial_\mu \Delta\lambda_H^{\rm UV\leftarrow EFT}(\mu) = +0.111310$ matches $\beta_{\lambda_H^{\rm tree}}^{\rm UV} - \beta_{\lambda_H}^{\rm EFT} = +0.111310$ to `2.58e-08` (`BM-GUT`), canceling the raw `0.3341` valley scale variation down to an $O(\text{2-loop})$ residual `4.30e-04` (suppression `777x`).
- **Honest Higgs-stability window:** EFT stability below $v_R$ retains $v_R^{\max} = 3.17e+10$ GeV (central) / `6.30e+13` GeV ($-2\sigma$); at `BM-GUT` ($\mu = v_R$), $\Delta\lambda_H^{\rm UV\leftarrow EFT} = -0.03195$ partially offsets the `+0.05455` tree portal boost, leaving matched $\lambda_{\rm bi}(v_R) = +0.02543 > 0$. 2-loop matching & full 131-quartic UV RGEs remain OPEN.

## 2. Target 4B (`COS-01`) — Complete $SU(2)_R$ $W_R$-Mediated Gauge Transport in Resonant Leptogenesis
- **Exact $W_R$ asymptotics:** Fermi 4-fermion limit $\gamma_s / \gamma_s^{\rm ana} = 0.99928$, $t_1:t_2:s = 3.0020:1.0007:1$, $T^8$ scaling `1.00029`; narrow-width on-shell $W_R$ pole `1.00143`; 3-body $f_3(r)$ error `2.14e-13`.
- **`BM-GUT` ($v_R = 7.32\times 10^9$ GeV, $M_1 = 10^8$ GeV):** 2-to-2 $W_R$ scattering at $z \sim 0.2\text{--}2$ shifts $\eta_B$ by **`-5.76%`** (honestly larger than 1% despite tiny 3-body $K_{W_R} = 0.094$, because $2\to 2$ scales as $T^8/M_{W_R}^4$); easily refits Planck $\eta_B = +6.12\times 10^{-10}$ at $\delta_M = 1.159e-04$.
- **`BM-LOW` ($v_R = 10^7$ GeV, $M_1 = 2\times 10^5$ GeV):** Full $W_R$ transport suppresses $\eta_B$ by **`211x`** (`-99.53%`) at Phase 4's $\delta_M$, YET refitting deeper into the resonant regime STILL reproduces Planck $\eta_B = +6.12\times 10^{-10}$ at $\delta_M = 1.17e-09$ (peak = `11.9x` Planck).
- **Concrete $W_R$-washout floor ($M_1/v_R = 0.02$):** $v_R^{\min, \rm lepto} = 4.18e+06$ GeV on the Phase 4/5 `BM-LOW` Casas–Ibarra slice (relaxes if $M_1/v_R$ is lowered: $M_1/v_R = 0.01$ restores `128.8x` Planck at $3.5\times 10^6$ GeV).

## 3. Target 4C (`COS-01` Dark Matter Extension) — Minimal Gauge-Invariant `PS1-EW + DM` Audit
- **Candidate A — Accidental Fermionic Triplet $\Sigma_L \sim (1, 3, 1)$ (Pati–Salam Wino):**
  - Exact all-orders gauge matter-parity stability $P_{\rm DM} = (-1)^{2s} z_4^2 = (-1)^{2s+3(B-L)}$ (NO ad-hoc $\mathbb{Z}_2$, zero local/Witten anomalies); exact 1-loop $\Delta M = 166.9$ MeV; exact Boltzmann ODE freeze-out $M_\Sigma^{\rm pert} = 2331$ GeV / $M_\Sigma^{\rm Somm} = 2880$ GeV ($\Omega h^2 = 0.120$); 1-loop $\sigma_{\rm SI} = 2.3\times 10^{-47}\text{ cm}^2$ (`7.9x` below LZ 2024).
  - **Two honest tensions:** (1) **Breaks `BM-GUT` 2-loop $SO(10)$ triple unification** ($g_4 = g_{2L}$ drops to $\le 4.66e+13$ GeV with $|g_{2R} - g_{2L}| \ge 0.057$); (2) H.E.S.S. Galactic Center $\gamma$-rays exclude cuspy NFW/Einasto profiles (cored Burkert viable).
- **Candidate B — $SU(4)_C$-Singlet Real Scalar $S \sim (1, 1, 1)$ Higgs-Portal DM ($\mathbb{Z}_2$):**
  - **Higgs-resonance funnel ($m_S = 62.0$ GeV, $\lambda_{HS} = 0.00026$):** Exact Gondolo–Gelmini Boltzmann ODE hits $\Omega h^2 = 0.1200$; $\sigma_{\rm SI} = 1.49e-49\text{ cm}^2$ (**`21.4x` below LZ 2024**); $\mathrm{BR}(h\to\mathrm{inv}) = 1.10e-05 \ll 0.107$; today's $\langle\sigma v\rangle = 3.41e-29\text{ cm}^3/\text{s}$ passes Fermi-LAT dSph; **ZERO impact on 2-loop `BM-GUT` gauge unification**; perturbative to $M_{\rm Pl}$; positive $\Delta\beta_{\lambda_H} > 0$ (requires explicit $\mathbb{Z}_2$ and $\sim 1\%$ resonance tuning).
  - **High-mass exclusion:** LZ 2024 excludes the entire perturbative high-mass thermal window $m_S \in [0.065, 13.5]$ TeV (`12.8x` at 1 TeV, `2.7x` at 5 TeV, `1.35x` at 10 TeV).
- **Honest TP-00 grades:** `PERT-01`, `NP-02`, and `COS-01` all remain honestly **`1 / PARTIAL`** pending 2-loop matching / full 131-quartic UV RGEs / multi-field bounce (`PERT-01`/`NP-02`), and bare-model DM closure + CMB/recombination + subleading $Z_R$/$H\to N\ell$/RIS $\Delta L=2$ transport (`COS-01`).

Phase 6 executable checks status: `all_pass = True`, `failed_checks = []`.
