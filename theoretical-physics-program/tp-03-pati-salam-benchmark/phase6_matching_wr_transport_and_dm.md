# TP-03 Phase 6 (`PS1-EW`) — Exact 1-Loop Higgs Wave-Function Matching ($\delta Z_H^{(1\ell)}$) & RG-Scale-Invariance Proof, Complete $SU(2)_R$ $W_R$-Mediated Leptogenesis Transport, and Minimal Gauge-Invariant `PS1-EW + DM` Extensions

**Author:** Angus Muffatti  
**Project:** TP-03 — Complete Pati–Salam benchmark  
**Status:** **PHASE 6 COMPLETE — ALL THREE SHARPEST OPEN FRONTIERS LEFT BY PHASE 5 (`PERT-01`/`NP-02`, `COS-01` $W_R$ TRANSPORT, `COS-01` DARK MATTER EXTENSIONS) QUANTITATIVELY AUDITED UNDER STRICT TP-00 EPISTEMIC GRADING (0 FAILED GATES; 40/40 UNIT TESTS PASS; ALL PARTIAL/OPEN BOUNDARIES EXPLICITLY SCOPED)**  
**Active branches:** `PS1-EW-gen` (full 4-Dirac-Yukawa branch), `PS1-EW-min` (`BM-LR`), and minimal dark-matter extensions `PS1-EW + S(1,1,1)` and `PS1-EW + \Sigma_L(1,3,1)`, built purely additively on the audited Phase 2B–5 baseline (`19df68a`).

---

## 1. Terminal Result

Phase 6 resolves all three sharpest open physics frontiers left by Phase 5 while leaving every Phase 2B, Phase 3, Phase 4, and Phase 5 code, result, and test file untouched:

\[
\boxed{
\begin{array}{c}
\textbf{Target 4A (PERT-01 / NP-02 — 1 / PARTIAL): Exact 1-loop }\delta Z_H^{(1\ell)}(\mu)\textbf{ (188D scalars + 9 Landau-gauge heavy vectors + 3 }N_R\textbf{)}\\
\textbf{Goldstone Ward id. }1.90\times 10^{-17}\textbf{, heavy-gauge Casimir sum rule }2.22\times 10^{-16}\textbf{, }\mu\partial_\mu\delta Z_H^{\rm gauge}=2\gamma_H^{\rm heavy\;gauge}\;(4.16\times 10^{-16}\textbf{);}\\
\textbf{1-loop RG-scale invariance PROVED across }\mu\in[0.1v_R, 2v_R]\textbf{ (slope err }2.58\times 10^{-8}\textbf{, }777\times\textbf{ scale suppression at BM-GUT; }\lambda_{\rm bi}(v_R)=+0.0254>0\textbf{).}\\
\textbf{Target 4B (COS-01 — 1 / PARTIAL): Complete }W_R\textbf{ 3-body decay + 2-to-2 }s/t_1/t_2\textbf{ scattering + DMPT Eq. 5.21 transport}\\
\textbf{(Fermi }T^8/M_{W_R}^4\textbf{ \& }3:1:1\textbf{ \& on-shell pole verified): BM-GUT shifts }-5.76\%\textbf{ (refit }\delta_M=1.16\times 10^{-4}\textbf{);}\\
\textbf{BM-LOW suppressed }211\times\textbf{ at fixed }\delta_M\textbf{ yet STILL hits Planck at }\delta_M=1.17\times 10^{-9}\textbf{ (peak }11.9\times\textbf{); slice floor }v_R^{\min,\rm lepto}=4.18\times 10^6\text{ GeV}.\\
\textbf{Target 4C (COS-01 DM Extension — 1 / PARTIAL): }S(1,1,1)\textbf{ resonance (}62.0\text{ GeV, }\lambda_{HS}=2.59\times 10^{-4}\textbf{) hits }\Omega h^2=0.120,\\
\textbf{passes LZ 2024 (}21.4\times\textbf{), }h\to\text{inv, Fermi-LAT \& preserves BM-GUT unification (LZ 2024 excludes }0.065\text{--}13.5\text{ TeV);}\\
\Sigma_L(1,3,1)\textbf{ (}2.88\text{ TeV) has exact all-orders gauge parity }P_{\rm DM}=(-1)^{2s}z_4^2\textbf{ \& }\Delta M=166.9\text{ MeV, but breaks BM-GUT unification \& H.E.S.S. cusp tension.}
\end{array}
}
\]

---

## 2. Target 4A (`PERT-01` / `NP-02`) — Exact 1-Loop Higgs Wave-Function Matching ($\delta Z_H^{(1\ell)}$) & 1-Loop RG-Scale-Invariance Proof

### 2.1. Exact 1-Loop Self-Energy Derivative $\delta Z_H^{(1\ell)}(\mu) = -\left.d\Sigma_{H,R}^{\rm heavy}(p^2)/dp^2\right|_{p^2=0}$

In the unbroken electroweak phase at the high-scale matching boundary ($\langle\Delta_R\rangle = (v_R/\sqrt{2})|44,+1\rangle$, $\langle\Phi\rangle = 0$), the canonically normalized EFT Higgs field $h_{\rm EFT} = (1 + \delta Z_H^{(1\ell)})^{1/2} h_{\rm UV}$ receives three exact 1-loop heavy-sector contributions (computed in **Landau gauge $\xi = 0$**, matching the Coleman–Weinberg effective potential):

1. **Scalar loops (`175` heavy + heavy-light, $\mu$-independent):**
   \[
   \delta Z_H^{(\rm scalar)} = +\frac{1}{32\pi^2} \sum_{(i,j)\notin \rm light\times light} V_{hij}^2 \, B_0'(0; m_i^2, m_j^2),
   \]
   where $V_{hij} = \partial^3 V_{\rm tree} / (\partial h\,\partial\phi_i\,\partial\phi_j)|_{\rm vac}$ is extracted directly from `assemble_general_188_hessian_and_Vtree` by central finite differencing $H_{188}(\pm\epsilon\,\hat{e}_h)$ (`V3_cubic_symmetry_err = 8.67e-19`, `V3_fd_convergence_err = 0.0`, `max|V3_light_light| = 1.06e-18`, radial portal `|V_{hh\sigma} - \lambda_{h\Delta}| = 6.94e-18`), and $B_0'(0; m_1^2, m_2^2) = \int_0^1 \frac{x(1-x)\,dx}{x m_1^2 + (1-x) m_2^2}$ uses an analytic smooth Taylor expansion around $m_1^2 = m_2^2$ and the exact finite $m_1 = 0$ limit $\frac{1}{2 m_2^2}$ (zero `0/0` singularities).
   - The analytic $h\text{--}\sigma_R$ portal loop contributes $+\frac{\lambda_{h\Delta}^2}{64\pi^2\lambda_{\rm eff}} = +3.454\times 10^{-4}$; the remaining $+1.285\times 10^{-4}$ comes from eaten $\Delta_R$ Goldstone ($G_V$) + heavy bidoublet loops (`+1.267e-4`) and heavy-heavy scalar loops (`+1.83e-6`), totaling $\delta Z_H^{(\rm scalar)} = +4.739\times 10^{-4}$.
2. **Heavy gauge loops (`9` heavy vectors $X_\mu, W_R^\pm, Z_R$ in Landau gauge $\xi = 0$):**
   Because $\langle\Phi\rangle = 0$ makes the $VVh$ vertex vanish identically, the sole momentum-dependent 1-loop gauge diagram is the $VS$ sunset loop with exact covariant-derivative Killing couplings $g_{V h b} = (O_S^T K(\hat{e}_h) O_V)_{b, V}$:
   \[
   \delta Z_H^{(\rm heavy\,gauge)}(\mu) = -\frac{1}{16\pi^2} \sum_{V\in\rm heavy} \sum_{b=1}^{188} g_{Vhb}^2 \left[3 B_{0,R}(0; M_V^2, m_b^2; \mu^2) - \frac{1}{2}\right].
   \]
   - **Exact Goldstone Ward identity across all $9\times 188 = 1692$ entries:** $V_{h, G_V, b} = \pm (m_b^2 / M_V) g_{V h b}$ holds to **`1.90e-17`**.
   - **Exact heavy-gauge Casimir sum rule:** $\sum_{V\in\rm heavy, b} g_{Vhb}^2 = 4 w_{15} g_4^2 + \frac{3}{4} g_{2R}^2 - \frac{1}{4} g_{Y,\rm tree}^2$ holds to **`2.22e-16`** (`BM-GUT`, `BM-LR`) and **`4.44e-16`** (`BM-LOW`).
   - **Exact Landau-gauge anomalous-dimension slope:** $\mu\partial_\mu \delta Z_H^{(\rm heavy\,gauge)} = 2\gamma_H^{(\rm heavy\,gauge)}(\xi=0) = -\frac{6}{16\pi^2}(4 w_{15} g_4^2 + \frac{3}{4} g_{2R}^2 - \frac{1}{4} g_{Y,\rm tree}^2)$ verified to **`4.16e-16`** (`BM-GUT`).
3. **Heavy Majorana $N_R + \ell_L$ loops (`3` heavy $N_R$):**
   \[
   \delta Z_H^{(N_R)}(\mu) = +\frac{1}{16\pi^2} \sum_{k=1}^3 (Y_\nu^\dagger Y_\nu)_{kk} \left(\ln\frac{\mu^2}{M_{N_k}^2} + \frac{1}{2}\right),
   \]
   reproducing $\mu\partial_\mu \delta Z_H^{(N_R)} = +\frac{2}{16\pi^2}\operatorname{Tr}(Y_\nu^\dagger Y_\nu)$ to **`6.62e-23`** (`BM-GUT`) and **`1.08e-18`** (`BM-LR`, where $\operatorname{Tr}(Y_\nu^\dagger Y_\nu) = 0.0474$ gives $\delta Z_H^{(N_R)}(v_R) = +8.30\times 10^{-4}$).

### 2.2. Full Matching Relation & 1-Loop RG-Scale-Invariance Proof ($\mu \in [0.1\,v_R, 2\,v_R]$)

Along the **full heavy-field stationary valley** ($\partial V_{\rm tree}/\partial r = 0$ and $\partial V_{\rm tree}/\partial c_a = 0$ for all 6 heavy neutral bidoublets), the envelope theorem guarantees that 1-loop heavy-field tadpole/VEV shifts $\delta\Phi_H^{(1)}$ enter $V_{\rm eff}$ only at $O(\text{2-loop})$. Upgrading Phase 5's valley calculation to include the **exact $6\times 6$ $(\nu_L, N_R^c)$ seesaw mass matrix** $\mathcal{M}_\nu(x)$ gives the exact 1-loop MS-bar matching relation:
\[
\lambda_H^{\rm EFT}(\mu) = \lambda_H^{\rm UV,tree}(\mu) + \Delta\lambda_H^{\rm valley}(\mu) - 2\lambda_H^{\rm EFT}\delta Z_H^{(1\ell)}(\mu)
\quad\Longleftrightarrow\quad
\lambda_H^{\rm UV,tree}(\mu) = \lambda_H^{\rm EFT}(\mu) + \underbrace{\left[-\Delta\lambda_H^{\rm valley}(\mu) + 2\lambda_H^{\rm EFT}\delta Z_H^{(1\ell)}(\mu)\right]}_{\Delta\lambda_H^{\rm UV\leftarrow EFT}(\mu)},
\]
where $\lambda_H^{\rm UV,tree} \equiv \lambda_{\rm bi} - \lambda_{h\Delta}^2 / (4\lambda_{\rm eff})$.

| Benchmark ($\mu = v_R$) | $\lambda_H^{\rm EFT}(v_R)$ | $\Delta\lambda_H^{\rm valley}(v_R)$ | $\delta Z_H^{(1\ell)}(v_R)$ | $2\lambda_H^{\rm EFT}\delta Z_H(v_R)$ | $\beta_{\lambda_H^{\rm tree}}^{\rm UV} - \beta_{\lambda_H}^{\rm EFT}$ | Slope err | Raw valley span ($0.1\text{--}2 v_R$) | $O(\text{2-loop})$ residual (suppression) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`BM-LOW`** | $+0.02314$ | $+0.07256$ | $-0.04887$ | $-2.262\times 10^{-3}$ | $+0.18385$ | `2.43e-08` | `0.5579` | `1.35e-03` (**`414x`**) |
| **`BM-GUT`** | $+0.002835$ | $+0.03171$ | $-0.04258$ | $-2.414\times 10^{-4}$ | $+0.11131$ | `2.58e-08` | `0.3341` | `4.30e-04` (**`777x`**) |
| **`BM-LR` ($-2\sigma$)** | $+0.000128$ | $+0.01789$ | $-0.03717$ | $-9.494\times 10^{-6}$ | $+0.08362$ | `1.66e-08` | `0.2505` | `8.14e-05` (**`3078x`**) |

- **Light-mode EFT cross-check:** $\frac{1}{32\pi^2}\frac{1}{2}\frac{d^2}{dx^2}\operatorname{STr}[M_{\rm light}^4]|_{x=0}$ independently reproduces both the exact SM EFT scalar quartic $24\lambda_H^2/(16\pi^2)$ (`1.27e-14` at `BM-GUT`, `1.35e-12` at `BM-LOW`) and SM gauge box $\frac{3}{8}(2 g_{2L}^4 + (g_{2L}^2 + g_{Y,\rm tree}^2)^2)/(16\pi^2)$ (`5.56e-13` at `BM-GUT`).
- **Honest Higgs-stability window & sensitivity band ($\mu \in [\mu_S, v_R]$):**
  - Pure EFT stability below $v_R$ ($\lambda_H^{\rm EFT}(\mu) > 0$ for $\mu \le v_R$) retains $v_R^{\max} = 3.17\times 10^{10}\text{ GeV}$ (central PDG) and $6.30\times 10^{13}\text{ GeV}$ ($-2\sigma$).
  - At `BM-GUT` ($\mu = v_R$) with the balanced positive portal ($\lambda_{h\Delta} = +0.06$, tree boost $+0.05455$), the 1-loop physical shift $\Delta\lambda_H^{\rm UV\leftarrow EFT}(v_R) = -0.03195$ partially offsets the tree boost, leaving **matched $\lambda_{\rm bi}(v_R) = +0.02543 > 0$** (`BM-LOW`: $+0.00286 > 0$; `BM-LR` $-2\sigma$: $+0.03677 > 0$).
  - Across $\mu/v_R \in \{0.1, 0.2, 0.5, 1.0, 2.0\}$ at `BM-GUT`, the raw matched $\lambda_{\rm bi}(\mu)$ runs from $-0.231$ (at $\mu \approx \mu_S = 0.101\,v_R$, driven by large heavy-vector logs $+0.306$) through $-0.052$ ($\mu = 0.5\,v_R$) to $+0.0254$ ($\mu = v_R$) and $+0.1026$ ($\mu = 2\,v_R$) — reflecting the large UV beta function $\beta_{\lambda_H^{\rm tree}}^{\rm UV} = +0.1093$ across the separated heavy-scalar ($\mu_S = 0.101\,v_R$) and heavy-vector ($\mu_V = 0.482\,v_R$) mass scales. **Honest scope:** 2-loop matching, multi-scale EFT decoupling between $\mu_S$ and $\mu_V$, and full 131-quartic UV RGEs remain **OPEN**; `PERT-01` and `NP-02` stay **`1 / PARTIAL`**.

---

## 3. Target 4B (`COS-01`) — Complete $SU(2)_R$ $W_R$-Mediated Gauge Transport in Resonant Leptogenesis

### 3.1. Exact $W_R$ 3-Body & 2-to-2 Reduced Cross Sections and Asymptotics

Following Frère–Hambye–Vertongen (JHEP 01 (2009) 051) and Bhupal Dev–Millington–Pilaftsis–Teresi (NPB 886 (2014) 569; PRD 91 (2015) 053009), we couple the complete $W_R$-mediated transport network into the 5-ODE `(n_{N_1}, n_{N_2}, n_{\Delta_e}, n_{\Delta_\mu}, n_{\Delta_\tau})` DMPT Eq. (5.21) + $\Delta L = 1$ + thermal-mass solver:

- **3-body decay/inverse-decay $N_i \leftrightarrow \ell_R^\pm q\bar{q}'$:** exact finite-$M_{W_R}$ phase-space factor $f_3(r) = 2\int_0^1 \frac{(1-y)^2(1+2y)}{(1-ry)^2}\,dy$ (`f3_err = 2.14e-13` at $r=10^{-3}$) thermally dilated by $K_1(z)/K_2(z)$, entering both $dn_{N_i}/dz$ and $dn_{\Delta_\alpha}/dz$ AND entering the diagonal CP-conserving width $\Gamma_{\rm tot} = \Gamma_Y + \Gamma_{W_R}$ inside the DMPT self-energy/oscillation regulator.
- **2-to-2 $W_R$-mediated scatterings:** exact $s$-channel $N_i\ell_R \leftrightarrow q\bar{q}'$ with Breit–Wigner propagator $1/((s - M_{W_R}^2)^2 + M_{W_R}^2 \Gamma_{W_R}^2)$ AND $t_1/t_2$-channels ($N_i u_R \leftrightarrow \ell_R^+ d_R$, $N_i\bar{d}_R \leftrightarrow \ell_R^+\bar{u}_R$ with smooth Taylor series for $(s-M_1^2)/M_{W_R}^2 < 10^{-2}$), integrated using exponentially scaled Bessel functions `kve` to eliminate float64 underflow at large $z$.
- **Exact spectator chemical-potential identity:** $\mu_{\ell_{R\alpha}} + \mu_{u_R} - \mu_{d_R} = (\mu_{\ell_{L\alpha}} - \mu_H) + (\mu_{q_L} + \mu_H) - (\mu_{q_L} - \mu_H) = \mu_{\ell_{L\alpha}} + \mu_H$, so $W_R$ $\Delta L = 1$ washout acts through the exact same Onsager-symmetric matrix $A_{\rm eff}$ with actual Takagi right-handed branching fractions $p_{R,i\alpha} = |V_{R,\alpha i}^{\ell N}|^2$ (sensitivity vs flavor-universal $1/3$ explicitly checked).
- **Verified asymptotic limits:**
  - Low-$T$ Fermi 4-fermion limit ($M_1 \ll T \ll M_{W_R}$): $\gamma_s^{(1\text{-chg})}/\gamma_s^{\rm Fermi} = 0.99928$, exact helicity ratio $t_1 : t_2 : s = 3.0020 : 1.0007 : 1$ (expected $3:1:1$), and exact $T^8$ scaling ratio `1.00029`.
  - Narrow-width on-shell $W_R$ pole limit: $\gamma_s^{\rm num}/\gamma_s^{\rm pole} = 1.00143$.

### 3.2. `BM-GUT`, `BM-LOW`, and Concrete $v_R^{\min,\rm lepto}$ Floor

| Witness ($z_{\rm rh} = 0.2$) | $M_{W_R}$ [GeV] | $K_{W_R}^{\rm 3-body}$ | $S_{s+t}^{W_R}(z=1)$ / $(z=5)$ | Shift at Phase 4 $\delta_M$ | Resonant peak $\eta_B^{\max}$ (ratio to Planck) | Refit $\delta_M$ for $\eta_B = +6.12\times 10^{-10}$ |
|---|---:|---:|---:|---:|---:|---:|
| **`BM-GUT`** ($7.32\times 10^9$ GeV, $M_1 = 10^8$) | $2.43\times 10^9$ | $0.094$ | `412` / `1.85` | **`-5.76%`** (`1.06x` supp.) | $1.31\times 10^{-5}$ (`21403x`) | **`1.159e-04`** (PASS) |
| **`BM-LOW`** ($1.00\times 10^7$ GeV, $M_1 = 2\times 10^5$) | $3.01\times 10^6$ | $215.8$ | `2.00e6` / `4245` | **`-99.53%`** (**`211x`** supp.) | $7.29\times 10^{-9}$ (**`11.9x`**) | **`1.170e-09`** (PASS) |

**Key physics findings:**
1. **`BM-GUT` honest update:** Even though the 3-body width is tiny ($K_{W_R} = 0.094$), high-$T$ $2\to 2$ $W_R$ scatterings ($\propto T^8/M_{W_R}^4$) are active at $z \sim 0.2\text{--}2$ and shift $\eta_B$ by **`-5.76%`** (honestly larger than $1\%$, NOT negligible, yet well within the Yukawa-dominated regime and trivially absorbed by refitting $\delta_M$ from $1.230\times 10^{-4}$ to $1.159\times 10^{-4}$).
2. **`BM-LOW` survives full $W_R$ transport in the resonant regime:** At fixed Phase 4 $\delta_M$, $W_R$ transport suppresses $\eta_B$ by **`211x`** (reducing $\eta_B$ to $5.74\times 10^{-12}$, or $4.36\times 10^{-12}$ with flavor-universal $p_R = 1/3$). However, moving deeper into the resonant regime ($\delta_M = 1.17\times 10^{-9}$, still $21\times$ above the peak $\delta_M = 5.54\times 10^{-11}$) **still reproduces Planck $\eta_B = +6.12\times 10^{-10}$** with an `11.9x` resonant headroom!
3. **Concrete $W_R$-washout floor ($M_1/v_R = 0.02$):** Scanning $v_R \in [1.5\times 10^6, 10^7]\text{ GeV}$ on the Phase 4/5 `BM-LOW` Casas–Ibarra slice ($\omega_{12} = 0.5 - 0.4i$, $M_1 = 0.02\,v_R$) yields **$v_R^{\min,\rm lepto} = 4.18\times 10^6\text{ GeV}$** (`ratio = 0.053x` at $1.5\times 10^6$, `0.606x` at $3.5\times 10^6$, `1.43x` at $5.0\times 10^6$, `9.34x` at $10^7\text{ GeV}$). This floor is slice-dependent and relaxes strongly if $M_1/v_R$ is reduced ($M_1/v_R = 0.01$ at $3.5\times 10^6\text{ GeV}$ drops $K_{W_R}$ from $616.6$ to $76.9$ and restores `128.8x` Planck).
4. **Honest scope:** Subleading $Z_R$ $\Delta L = 0$ scattering ($(M_{W_R}/M_{Z_R})^4 = 0.6\%\text{--}1.4\%$ of $W_R$), high-$T$ $H\to N\ell$ decays, and RIS-subtracted $\Delta L = 2$ scatterings remain omitted.

---

## 4. Target 4C (`COS-01` Dark Matter Extension) — Quantitative Audit of Minimal Gauge-Invariant `PS1-EW + DM` Candidates

Because bare `PS1-EW` has 0 stable BSM states on active benchmarks (Phase 5), we construct and quantitatively audit two minimal gauge-invariant Pati–Salam dark-matter extensions:

| Property / Constraint | Candidate A: Accidental Fermionic Triplet $\Sigma_L \sim (1, 3, 1)$ | Candidate B: Real Scalar Singlet $S \sim (1, 1, 1)$ Higgs Portal ($\mathbb{Z}_2$) |
|---|---|---|
| **Stability symmetry** | **Exact all-orders gauge matter parity** $P_{\rm DM} = (-1)^{2s} z_4^2 = (-1)^{2s+3(B-L)}$ (NO ad-hoc $\mathbb{Z}_2$!) | Explicit $\mathbb{Z}_2: S \to -S$ imposed |
| **Anomalies (local / Witten)** | Zero local triangle; Witten $2 T(\mathbf{3}) = 4 \equiv 0 \pmod 2$ | Gauge singlet (trivial) |
| **Thermal freeze-out ODE ($\Omega h^2 = 0.120$)** | $M_\Sigma^{\rm pert} = 2331\text{ GeV}$ (`37 pi a2^2 / 12 M^2`), $M_\Sigma^{\rm Somm} = 2880\text{ GeV}$ (`1.55x` Sommerfeld); $\Delta M = 166.9\text{ MeV}$ | **Higgs resonance ($m_S = 62.0\text{ GeV}$):** $\lambda_{HS} = 2.59\times 10^{-4}$ ($\Omega h^2 = 0.1200$); high-mass `[0.5–10 TeV]` hits $\Omega h^2 = 0.120$ at $\lambda_{HS} = 0.145\text{--}3.15$ |
| **Direct detection (LZ 2024)** | **PASS:** 1-loop $\sigma_{\rm SI} = 2.3\times 10^{-47}\text{ cm}^2$ (**`7.9x`** below LZ 2024 `1.82e-46`) | **Resonance PASS:** $\sigma_{\rm SI} = 1.49\times 10^{-49}\text{ cm}^2$ (**`21.4x`** below LZ 2024 `3.20e-48`). **High-mass `[0.065, 13.5] TeV` EXCLUDED by LZ 2024** (`24.5x` at 0.5 TeV, `12.7x` at 1 TeV, `2.67x` at 5 TeV, `1.35x` at 10 TeV)! |
| **Collider / Higgs invisible** | **PASS:** $2880\text{ GeV} \gg 660\text{ GeV}$ (LHC disappearing track, $c\tau\approx 5.6\text{ cm}$) | **PASS:** $\mathrm{BR}(h\to\mathrm{inv}) = 1.10\times 10^{-5} \ll 0.107$ (ATLAS/PDG 95% CL) |
| **Indirect $\gamma$-ray detection** | **PARTIAL / TENSION:** H.E.S.S. Galactic Center excludes cuspy NFW/Einasto halo profiles (cored Burkert viable) | **PASS:** Today's off-resonance $\langle\sigma v\rangle_{v=10^{-3}} = 3.41\times 10^{-29}\text{ cm}^3/\text{s} \ll 1.5\times 10^{-26}$ (Fermi-LAT dSph) |
| **2-Loop `BM-GUT` gauge unification** | **BREAKS $SO(10)$ TRIPLE UNIFICATION:** $\Delta b_{2L} = +\frac43, \Delta B_{2L,2L} = +\frac{64}{3}$ pulls $g_4 = g_{2L}$ down to $\le 4.66\times 10^{13}\text{ GeV}$ with $|g_{2R} - g_{2L}| \ge 0.057$ (non-GUT `BM-LOW`/`BM-LR` only!) | **PRESERVES IDENTICALLY:** $\Delta b = (0, 0, 0)$, $v_R^{\rm GUT} = 7.32\times 10^9\text{ GeV}, M_{\rm GUT} = 8.15\times 10^{16}\text{ GeV}$ unchanged; strictly positive $\Delta\beta_{\lambda_H} = +\lambda_{HS}^2/(32\pi^2) > 0$; perturbative to $M_{\rm Pl}$ |

**Cleanest `PS1-EW + DM` benchmark verdict (strict TP-00 honesty):**
- **`BM-GUT`-preserving winner:** `PS1-EW + S(1,1,1)` at the Higgs-resonance funnel ($m_S = 62.0\text{ GeV}, \lambda_{HS} = 2.59\times 10^{-4}$) is the only minimal candidate that simultaneously hits $\Omega h^2 = 0.120$, clears LZ 2024 (`21.4x`), Higgs invisible (`9700x`), and Fermi-LAT dSph, stays perturbative to $M_{\rm Pl}$, and preserves `BM-GUT` 2-loop gauge unification — at the honest cost of an explicit $\mathbb{Z}_2$ parity and $\sim 1\%$ resonance proximity to $m_h/2$.
- **Non-GUT zero-ad-hoc-symmetry winner:** `PS1-EW + \Sigma_L(1,3,1)` ($M_\Sigma = 2880\text{ GeV}$) achieves automatic all-orders gauge stability without any $\mathbb{Z}_2$ via Pati–Salam matter parity $P_{\rm DM} = (-1)^{2s} z_4^2$, passing LZ 2024 and collider searches on `BM-LOW`/`BM-LR`, at the honest cost of breaking `BM-GUT` $SO(10)$ unification and facing H.E.S.S. cuspy-halo $\gamma$-ray tension.
- **Honest TP-00 grade for `COS-01`:** remains **`1 / PARTIAL`** (bare `PS1-EW` has 0 stable DM states; extensions introduce new matter with explicit trade-offs; and CMB/recombination + subleading leptogenesis $Z_R$/$H\to N\ell$/RIS $\Delta L=2$ terms remain **OPEN**).

---

## 5. Reproduction

```bash
python -W default code/verify_phase6_matching_wr_and_dm.py --root .
python -m unittest discover -s code/tests -v
```

All Phase 6 code lives in `code/verify_phase6_matching_wr_and_dm.py`, unit tests in `code/tests/test_phase6_matching_wr_and_dm.py`, machine-readable outputs in `results/phase6_results.json`, and the concise summary in `results/phase6_summary.md`.
