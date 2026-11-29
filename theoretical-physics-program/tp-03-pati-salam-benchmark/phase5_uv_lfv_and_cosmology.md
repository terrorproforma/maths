# TP-03 Phase 5 (`PS1-EW`) — Projected 10-Quartic UV RGEs, 188D 1-Loop CW Diagnostics, Leptoquark/LFV Estimates, and Quantum Leptogenesis / BBN / Dark-Matter Audit

**Author:** Angus Muffatti  
**Project:** TP-03 — Complete Pati–Salam benchmark  
**Status:** **PHASE 5 COMPLETE (POST-AUDIT SOUNDNESS REVISION) — ALL THREE OPEN FRONTIERS (`NP-02`/`PERT-01`/`PERT-05`, `LAB-02`, `COS-01`) QUANTITATIVELY AUDITED UNDER STRICT TP-00 EPISTEMIC GRADING (0 FAILED GATES; 34/34 UNIT TESTS PASS; ALL PARTIAL/OPEN BOUNDARIES EXPLICITLY SCOPED)**  
**Active branches:** `PS1-EW-gen` (full 4-Dirac-Yukawa branch) and `PS1-EW-min` (minimal 2-Dirac-Yukawa branch at `BM-LR`), built purely additively on the audited Phase 2B–4 baseline (`c9dca39`).

---

## 1. Terminal Result

Phase 5 quantitatively audits the three open technical frontiers left by Phase 4 while preserving every Phase 2B, Phase 3, and Phase 4 file and test untouched:

\[
\boxed{
\begin{array}{c}
\textbf{Target 3A (NP-02 / PERT-01 / PERT-05 — 1 / PARTIAL): Projected 10-quartic UV RGE truncation}\\
\textbf{(5-inv }\Delta_R^4\textbf{ closed, directional }g_{2L}^2 g_{2R}^2\textbf{ bidoublet terms exit basis); }f_R=0\textbf{ gauge benchmark hits }4\pi\textbf{ below }M_{\rm Pl}\\
\textbf{for }v_R<1.12\times 10^{12}\text{ GeV (NOT universal: }f_R=1.3\text{ at }1.10\times 10^{12}\text{ GeV reaches }M_{\rm Pl}\textbf{); BM-LR (}-2\sigma\textbf{) }r=0\textbf{-safe witness;}\\
\textbf{188D+21D bosonic+simplified-fermion CW ray diagnostic \& valley }\Delta\lambda_H^{(1\ell)}\textbf{ (fixed-}r\;2.93\times 10^8\text{ GeV retracted; }Z_H\textbf{ OPEN).}\\
\textbf{Target 3B (LAB-02 — 1 / PARTIAL): Tree }X_\mu\;(K_L, K^+, B_s\to\mu e\textbf{, running VW floor }2.24\text{--}2.40\times 10^3\text{ TeV) +}\\
\textbf{1-loop }\mu\to e\gamma\textbf{, coherent }\mu\to 3e\textbf{, rephasing-invariant KKO }\mu\text{--}e\textbf{ (Au/Ti, with }S^{(s)}\textbf{), leading }b\to s\gamma\textbf{ PASS.}\\
\textbf{Target 3C (COS-01 — 1 / PARTIAL): BM-GUT }\Delta L=1\textbf{ (}-0.68\%\textbf{) + DMPT Eq. 5.21 (}1.99\times\textbf{) + 7-ODE check + BBN/}\Delta N_{\rm eff}\textbf{ PASS;}\\
\textbf{BM-LOW }W_R\textbf{ 3-body width dominates (}9\times\Gamma_Y, 215\times H\implies\textbf{ Yukawa-only diagnostic); bare DM conditional obstruction.}
\end{array}
}
\]

---

## 2. Target 3A (`NP-02`, `PERT-01`, `PERT-05`) — Projected 10-Quartic UV RGE Truncation, `r=0`-Safe `BM-LR` Witness & Valley 1-Loop CW Matching

### 2.1. Projected 10-Quartic Machacek–Vaughn UV Truncation & Explicit Non-Closure Diagnostic

We construct a **projected 10-quartic 1-loop UV RGE truncation** for the `PS1-EW` scalar sector:
\[
V_4^{\rm proj}(\Phi_1, \Phi_{15}, \Delta_R)
= \lambda_1 I_1^2 + \lambda_{15} I_{15}^2 + 2\lambda_{1,15} I_1 I_{15}
+ \lambda_{1\Delta} I_1 r + \lambda_{15\Delta} I_{15} r
+ \lambda_\Delta r^2 - \kappa_4 \|\mu_4\|^2 - \kappa_R \|\mu_R\|^2
+ \rho_1 I_{35,1} + \rho_2 I_{20',1},
\]
coupled to the 2-loop Pati–Salam gauge couplings $(g_4, g_{2L}, g_{2R})$ and 1-loop third-generation Yukawas $(y_t, y_b, y_\tau, f_R)$.

- **Verified closed 5-invariant $\Delta_R^4$ subsector & Casimirs (error $\le 1.99\times 10^{-13}$):**
  - Casimirs & real multiplicities verified from explicit $SU(4)_C\times SU(2)_L\times SU(2)_R$ generators (`2.22e-16`): $\Phi_1(1,2,2)$ ($N_1=8$, $(0,\frac{3}{4},\frac{3}{4})$), $\Phi_{15}(15,2,2)$ ($N_{15}=120$, $(4,\frac{3}{4},\frac{3}{4})$), $\Delta_R(10,1,3)$ ($N_\Delta=60$, $(\frac{9}{2},0,2)$).
  - The 5-invariant $\Delta_R^2\Delta_R^{\dagger 2}$ subsector $(\lambda_\Delta, \kappa_4, \kappa_R, \rho_1, \rho_2)$ closes under 1-loop scalar (`1.99e-13`), gauge (`2.84e-14`), and $f_R^4$ (`8.88e-16`) loops, with $\operatorname{Tr}[H_{\Delta,k}] = [124,-18,-8,+28,+16]$, exact radial gauge trace $22.5 g_4^4 + 18 g_4^2 g_{2R}^2 + 9 g_{2R}^4$ (`1.42e-14`), and $c_{f_R^4} = [-0.25,+0.5,0,+0.5,-0.25]$.
  - Portal Casimir singlet $A$-terms verified against direct $21\times 21$ gauge traces to `4.44e-15` ($\Phi_1\text{--}\Delta_R: +6 g_{2R}^4$; $\Phi_{15}\text{--}\Delta_R$ singlet average: $+14.4 g_4^4 + 6 g_{2R}^4$; $\Phi_1\text{--}\Phi_{15}: +2.25(g_{2L}^4+g_{2R}^4)$).
- **Explicit non-closure of the full 10-quartic system (projected truncation scope):**
  - Direct evaluation of $\frac{3}{2}\operatorname{Tr}[(M_V^2)^2]$ proves that the 10-quartic basis is **NOT** a closed full-theory RGE: the $g_{2L}^2 g_{2R}^2$ gauge box gives **`0.75`** on rank-1 $\Phi_1 = \mathrm{diag}(0,1)$ vs **`2.25`** on rank-2 $\Phi_1 = I_2/\sqrt{2}$ (both $I_1=1$), and **`+1.5`** vs **`-1.5`** on diagonal vs off-diagonal mixed $\Phi_1\text{--}\Phi_{15}$ backgrounds. These directional invariants exit the 10-quartic truncation; full 131-quartic RGEs remain **OPEN**.

### 2.2. $f_R = 0$ Zero-Initial-Quartic Benchmark, Non-Universality Counterexample & `r=0`-Safe `BM-LR` Witness

Stopping integration when $\max_i|\lambda_i(\mu)| = 4\pi$ defines the **1-loop perturbativity cutoff** $\Lambda_{\rm pert}$ (not an exact Landau pole), with `sol.success` and reaching $\mu = M_{\rm Pl}$ explicitly enforced:

| Benchmark / Trajectory | $v_R$ [GeV] | Phase 4 uniform $\Lambda_{\rm pert}$ [GeV] | $f_R=0$ zero-quartic $\Lambda_{\rm pert}$ [GeV] | Leading driver | Scope / Status |
|---|---:|---:|---:|---|---|
| **`BM-LOW`** | $1.00\times 10^7$ | $2.06\times 10^{10}$ | $5.54\times 10^{11}$ | $\lambda_{15\Delta}$ | Sub-Planckian $4\pi$ cutoff in projected 10q truncation |
| **`BM-GUT`** | $7.32\times 10^9$ | $1.60\times 10^{14}$ | $1.90\times 10^{16}$ | $\lambda_{15\Delta}$ | Cutoff below $M_{\rm GUT} = 8.15\times 10^{16}$ GeV on these trajectories |
| **$f_R=0$ zero-quartic benchmark** | **$1.12\times 10^{12}$** | — | $1.22\times 10^{19}$ ($M_{\rm Pl}$) | $\lambda_{15\Delta}$ | **Benchmark trajectory only — NOT a universal floor** |
| **Non-universality counterexample ($f_R=1.3$)** | **$1.10\times 10^{12}$** | — | **None ($\max|\lambda(M_{\rm Pl})| = 2.0414$)** | $\lambda_{15\Delta}$ | **Reaches $M_{\rm Pl}$ below $4\pi$ (`sol.success=True`)** |
| **`BM-LR` ($-2\sigma$, `r=0`-safe small-quartic)** | $5.08\times 10^{13}$ | **None ($\max|\lambda(M_{\rm Pl})| = 0.3048$)** | None ($\max 0.245$) | $\lambda_{15\Delta}$ | **Tree 188D bounded + `r=0`-safe + projected 10q $<4\pi$** |

**Key structural findings & retractions:**
1. **Universal floor claim RETRACTED:** The $1.12\times 10^{12}\text{ GeV}$ scale characterizes the **$f_R=0$, zero-initial-quartic gauge-driven benchmark trajectory** in the projected 10-quartic truncation. It is **not** a universal Planck-perturbativity floor: turning on $f_R = 1.3$ with $\lambda_1=0.005, \lambda_{15}=\lambda_{1,15}=\lambda_\Delta=10^{-4}$ at $v_R = 1.10\times 10^{12}\text{ GeV}$ reaches $M_{\rm Pl}$ with $\max|\lambda(M_{\rm Pl})| = 2.0414 < 4\pi$ (`sol.success = True`) in the same solver.
2. **Repaired `r=0`-safe `BM-LR` ($-2\sigma$) witness:** Using Phase 3/4 $\Delta_R$ quartics ($\lambda_\Delta = 0.030, \kappa_4 = 0.006, \kappa_R = 0.0045 \implies \lambda_{\rm eff} = 0.0165$), positive portal $\lambda_{h\Delta} = 0.010$, uniform $\lambda_{\rm bi} = \lambda_H^{\rm UV}(-2\sigma) = 0.001643$, and $0.20\times$ scaled heavy scalar mass-squareds eliminates the earlier `r=0` $\Phi_{15}$ deeper-minimum failure:
   - Analytic 188D quartic boundedness: $c_{\min} = +0.00667 > 0$.
   - Direct diagonalization of **all 128 bare bidoublet modes at $r=0$**: $V_{\min}(r=0)/v_R^4 = -0.003972 > V_{\rm vac}/v_R^4 = -0.004125$ (`margin = +1.53e-4`, `no_deeper_r0_minimum = True`).
   - No deeper minimum found across the 742-ray 188D bank, and projected 10-quartic flow stays below $4\pi$ to $M_{\rm Pl}$ (`max|lam| = 0.3048`, $\min\lambda_1 = \min\lambda_{15} = +0.00164 > 0$, $\min\lambda_{\rm eff} = +0.01650 > 0$).
   - **Honest scope:** This does **not** prove full 138-parameter Planck perturbativity or 188D vacuum stability along the RG flow (both remain **OPEN**).

### 2.3. Bosonic 188D+21D + Simplified-Fermion CW Ray Diagnostic & Valley 1-Loop Threshold Matching

- **CW Ray Diagnostic Scope:** `assemble_general_188_hessian_and_Vtree` (matching Phase 3 vacuum to `7.81e-18` and random 188D finite differences to `7.20e-08`) and `build_exact_gauge_mass_matrix_arbitrary` directly diagonalize the 188 scalar and 21 gauge modes along 6 rays (using the real-part $\ln|m^2|/\mu^2$ diagnostic without Goldstone IR resummation, simplified fermion masses $m_t^2 = \frac{1}{2}y_t^2|h_{\rm proj}|^2$ and $m_{N_i}^2 = f_i^2\|\Delta_R\|^2$ that are valid on vacuum/Higgs/radial rays rather than arbitrary color-triplet/octet rays, and ray-averaged projected 10-quartic RG running). All 6 rays stay positive at $10\,v_R$ (`BM-GUT` table preserved in `results/phase5_results.json`).
- **Valley-Matched 1-Loop Heavy-Mode Threshold $\Delta\lambda_H^{\rm valley}(\mu)$ (Invalid Fixed-$r$ `2.93e8 GeV` RETRACTED):**
  - Computing $\frac{1}{2} d^2 [V_{\rm CW}^{\rm UV}(x, r_*(x), c_*(x)) - V_{\rm CW}^{\rm EFT}(x)]/dx^2|_{x=0}$ along the **full tree-level heavy-field stationary valley** solving $\partial V_{\rm tree}/\partial r = 0$ and $\partial V_{\rm tree}/\partial c_a = 0$ across all 6 heavy neutral bidoublets (max heavy-field tree gradient $\le 1.99\times 10^{-18}$; all other 168 heavy modes vanish by symmetry) with explicit UV-minus-EFT light-mode subtraction yields light-scalar residual $+1.48\times 10^{-9}$ at `BM-GUT` (confirming exact EFT matching of the SM Higgs + 3 EW Goldstones) and flips the sign of the heavy-mode curvature relative to the invalid fixed-$r$ slice:
    - **`BM-LOW` ($\mu = v_R$):** full stationary valley `$+0.07256$` (restricted 2-field `$+0.06517$`) vs invalid fixed-$r$ `$-0.02841$` ($\mu_S = 0.1015\,v_R$, $\mu_V = 0.5335\,v_R$).
    - **`BM-GUT` ($\mu = v_R$):** full stationary valley **`$+0.03171$`** (175 heavy scalars `$-0.00127$`, 9 heavy vectors `$+0.02746$`, 3 $N_R$ `$+0.00553$`; restricted 2-field `$+0.02693$`) vs invalid fixed-$r$ `$-0.01772$` ($\mu_S = 0.1015\,v_R$, $\mu_V = 0.4818\,v_R$).
    - **`BM-LR` ($\mu = v_R$):** full stationary valley `$+0.01725$` (restricted 2-field `$+0.01419$`) vs invalid fixed-$r$ `$-0.01280$` ($\mu_S = 0.1015\,v_R$, $\mu_V = 0.4466\,v_R$).
  - Because heavy scalar logs ($\mu_S \approx 0.10\,v_R$) and heavy vector logs ($\mu_V \approx 0.45\text{–}0.53\,v_R$) sit at separated scales — evaluating at $\mu_S$ enlarges vector logs (`+0.287` at `BM-GUT`) rather than removing them — and because **1-loop Higgs wave-function matching ($\delta Z_H^{(1\ell)}$) and 2-loop matching remain OPEN**, the earlier fixed-$r$ `2.93e8 GeV` stability crossing is **RETRACTED** and no shifted $v_R^{\max}$ boundary is claimed.

---

## 3. Target 3B (`LAB-02`) — Vector Leptoquark $X_\mu$ Decays & 1-Loop LFV / $b \to s\gamma$ Estimates

All quark–lepton misalignment matrices $V_{L,R}^{d\ell} = U_{d L,R}^\dagger U_{e L,R}$ verify unitarity to $\le 1.11\times 10^{-15}$:

1. **Tree-level vector leptoquark $X_\mu \sim (3,1,2/3)$ ($\gamma_S^{(0)} = -8$, $\eta_S(M_X \to 2\text{ GeV}) = 2.529 / 2.994 / 3.547$):**
   - **Running aligned floor** solving $\mathrm{BR}(K_L\to\mu e; M_X, g_4(M_X), \eta_S(M_X)) = 4.7\times 10^{-12}$ (BNL E871): **$M_X \ge 2244\text{ TeV}$** (tree $g_4 = g_3$) / **$2403\text{ TeV}$** (`PS1-EW` 1-loop matched $g_4$), compared with $2369\text{ TeV}$ frozen at `BM-LOW` and Valencia & Willenbrock's (1994) original $\sim 1400\text{ TeV}$ (with 1994 inputs $\mathrm{BR} < 3.3\times 10^{-11}$ and larger $m_s + m_d$).
   - **$K_L \to \mu^\pm e^\mp$** uses the exact charge-conjugation chirality pairing for the $LL/RR$ axial-vector interference (exact chiral $U(1)_{e_L}\times U(1)_{e_R}$ invariance and $|A_R(e^-\mu^+)| = |A_L(\mu^- e^+)|$) and additionally records the quark-rephasing-invariant upper envelope maximizing over the relative $(d, s)$ vector phase (tied to $\arg M_{12}^K$, $\le 1.37\times 10^{-13}$ at `BM-LOW`, $\le 3.95\times 10^{-40}$ at `BM-LR-min`); **$B_s \to \mu^\pm e^\mp$** includes the corresponding axial-vector interference terms; **$K^+ \to \pi^+ \mu^\pm e^\mp$** is the leading chiral-enhanced scalar Dalitz estimate (vector $LL/RR$ terms $O(10^{-3})$ subleading).
2. **1-Loop Charged-Lepton FV ($\mu \to e\gamma$, $\mu \to 3e$, $\mu\text{--}e$ conversion in Au/Ti):**
   - **$\mu \to e\gamma$:** Smooth Cheng–Li / Ilakovac–Pilaftsis $G_\gamma(x)$ ($G_\gamma(1) = \frac{1}{8}$, $G_\gamma'(1) = \frac{3}{40}$), $W_R + N_R$, leading chirality-enhanced $X_\mu + d_k$ term with exact chirality assignment ($V_{L,ke}^* V_{R,k\mu} \to c_R^X$, $V_{R,ke}^* V_{L,k\mu} \to c_L^X$; omitting subleading non-chiral $X_\mu$, mixed $W_L\text{--}W_R$ neutrino, and charged-scalar loops), and all 6 mixed heavy neutral scalars with corrected Harnik–Kopp–Zupan (2013, Eq. 16) normalization $\frac{1}{32\pi^2 M_a^2}$.
   - **$\mu \to 3e$:** Photonic dipole + tree $\Delta_R^{--}$ + **coherent complex-sum** 6-scalar Wilson coefficients $C_{S,RR}, C_{S,LL}, C_{S,RL}, C_{S,LR}$ (Kuno & Okada 2001 Eq. 128).
   - **$\mu\text{--}e$ conversion (Au/Ti):** Rephasing-invariant Kitano–Koike–Okada (2002) amplitude (fixed dipole-vs-contact phase conjugation) including the **nonzero strange scalar overlap** $G_S^{(s,p)} = G_S^{(s,n)} = 2.5$ alongside $d$-quark scalar and vector terms.
3. **Leading 1-Loop $b \to s\gamma$ Estimate:**
   - Combines the Cho–Misiak (1994) / Blanke et al. $m_t/m_b$-enhanced $W_L\text{--}W_R$ mixing dipole (evaluated at $|\xi_{LR}|$, unknown relative mixing phase) with the heavy pure-$W_R$ Inami–Lim dipole and LO QCD RG to $\mu_b = 4.6\text{ GeV}$ (using pole $m_t / m_b(m_b)$; charged-Higgs and NLO matching omitted).

| Observable | Experimental bound (90/95% CL) | `BM-LOW` (`gen`) | `BM-GUT` (`gen`) | `BM-LR` (`gen` / `min`) | Status |
|---|---|---:|---:|---:|---|
| $\mathrm{BR}(K_L \to \mu^\pm e^\mp)$ (fitted) | $< 4.7\times 10^{-12}$ (E871) | $1.37\times 10^{-13}$ | $6.68\times 10^{-25}$ | $4.06\times 10^{-40}$ / $3.86\times 10^{-40}$ | **PASS** |
| $\mathrm{BR}(K^+ \to \pi^+ \mu^+ e^-)$ (scalar Dalitz) | $< 1.3\times 10^{-11}$ (NA62) | $8.72\times 10^{-17}$ | $4.25\times 10^{-28}$ | $2.58\times 10^{-43}$ / $2.40\times 10^{-43}$ | **PASS** |
| $\mathrm{BR}(B_s \to \mu^\pm e^\mp)$ (fitted) | $< 5.4\times 10^{-9}$ (LHCb) | $1.03\times 10^{-22}$ | $9.23\times 10^{-34}$ | $9.03\times 10^{-49}$ / $3.34\times 10^{-45}$ | **PASS** |
| $\mathrm{BR}(\mu \to e\gamma)$ (coherent 1-loop) | $< 1.5\times 10^{-13}$ (MEG+MEG II) | $8.01\times 10^{-25}$ | $1.67\times 10^{-36}$ | $7.13\times 10^{-50}$ / $2.01\times 10^{-45}$ | **PASS** |
| $\mathrm{BR}(\mu \to 3e)$ (dipole + $\Delta_R^{--}$ + coherent $S_a$) | $< 1.0\times 10^{-12}$ (SINDRUM) | $4.70\times 10^{-21}$ | $1.64\times 10^{-32}$ | $1.46\times 10^{-46}$ / $1.23\times 10^{-47}$ | **PASS** |
| $\mathrm{CR}(\mu \to e, \mathrm{Au})$ (KKO + $S^{(s)}$) | $< 7.0\times 10^{-13}$ (SINDRUM II) | $1.43\times 10^{-24}$ | $1.31\times 10^{-35}$ | $1.51\times 10^{-50}$ / $5.41\times 10^{-43}$ | **PASS** |
| $\mathrm{CR}(\mu \to e, \mathrm{Ti})$ (KKO + $S^{(s)}$) | $< 4.3\times 10^{-12}$ (SINDRUM II) | $1.91\times 10^{-24}$ | $1.76\times 10^{-35}$ | $1.98\times 10^{-50}$ / $7.52\times 10^{-43}$ | **PASS** |
| $|\Delta C_7^{\rm eff}(m_b)|$ ($b \to s\gamma$ leading) | $< 0.05$ (HFLAV 95% CL) | $6.53\times 10^{-9}$ | $1.22\times 10^{-14}$ | $2.53\times 10^{-22}$ / $1.15\times 10^{-23}$ | **PASS** |

**Honest TP-00 grade for `LAB-02`:** remains **`1 / PARTIAL`** (full 1-loop SMEFT matching and global flavour likelihood remain **OPEN**).

---

## 4. Target 3C (`COS-01`) — $\Delta L = 1$ Scatterings, Thermal Masses, DMPT Eq. (5.21) Quantum Transport, $W_R$ Width & BBN / Dark-Matter Audit

### 4.1. Upgraded Resonant Leptogenesis Kinetics & $W_R$ 3-Body Gauge-Width Audit ($z_{\rm rh} = 0.2$)

Using the corrected Giudice et al. (2004) single-channel $\Delta L = 1$ top-Yukawa scattering prefactor $\frac{3 y_t^2}{32\pi^2}$, thermal masses ($m_H(T), m_\ell(T)$), and Bhupal Dev–Millington–Pilaftsis–Teresi (NPB 886 (2014) 569, arXiv:1404.1003, **Eq. 5.21**) mixing + coherent oscillation asymmetry (noting omitted $H \to N_i \ell$ high-$T$ decays, RIS-subtracted $\Delta L = 2$ scatterings, and decay-asymmetry approximation for scattering CP violation):

| Witness ($z_{\rm rh} = 0.2$) | $\Gamma_{W_R}(N_1\to\ell_R q\bar{q}')$ | $\Gamma_{W_R}/\Gamma_Y$ & $\Gamma_{W_R}/H(M_1)$ | Level 2 ($\Delta L=1$ + thermal) shift | Level 3 (DMPT Eq. 5.21) boost & refit $\delta_M$ | Kinetic Regime Verdict |
|---|---:|---:|---:|---:|---|
| **`BM-GUT`** ($M_1 = 10^8$ GeV) | $1.32\times 10^{-3}$ GeV | $3.75\times 10^{-3}$ / $0.094$ | **$-0.68\%$** (refit $6.148\times 10^{-5}$) | **$1.99\times$** (refit **$1.230\times 10^{-4}$**) | **Yukawa-dominated** ($W_R$ strongly suppressed by $1/M_{W_R}^4$) |
| **`BM-LOW`** ($M_1 = 2\times 10^5$ GeV) | **$1.21\times 10^{-5}$ GeV** | **`9.0x` / `215x`** | $-0.83\%$ (refit $1.239\times 10^{-7}$) | $1.98\times$ (refit $2.479\times 10^{-7}$) | **Yukawa-only diagnostic ONLY — $W_R$ transport dominates & remains OPEN** |

- **Direct 7-ODE Majorana Quantum Density-Matrix Verification:** Directly integrating the 7-variable Majorana density-matrix ODEs ($\frac{dn^N}{dz} = -i\operatorname{fac}[E, \delta n] - \frac{1}{2}\operatorname{fac}\{2\operatorname{Re} G_{\rm tot}, \delta n\}$ with flavor-summed CP source $-\operatorname{Tr}((G_a - G_a^*)\delta n) \propto \operatorname{Im}(H_{12}^2) \neq 0$) matches DMPT Eq. (5.21) to:
  - **`0.151%`** ($\omega_0/K_{\rm avg} = 5$) and **`0.0015%`** ($\omega_0/K_{\rm avg} = 50$) in the pure-oscillation regime with non-zero $\operatorname{Im}(H_{12}^2)/H_{11}H_{22} = +0.5721$;
  - **`0.0050%`** ($\omega_0/K_{\rm avg} = 10$) and **`0.0028%`** ($\omega_0/K_{\rm avg} = 100$) on the **actual `BM-GUT` Yukawa and spectator $A_{\rm eff}$ matrices** ($\operatorname{Im}(H_{12}^2)/H_{11}H_{22} = +0.06941$), reproducing the `1.9999x` vs `2.0000x` mixing+oscillation boost (while the actual `BM-GUT` witness sits deeper in the Markovian regime at $\omega_0/K_{\rm avg} = 1.62\times 10^4$).

### 4.2. BBN / $\Delta N_{\rm eff}$ & Conditional Bare-`PS1-EW` Dark-Matter Obstruction

1. **BBN & $\Delta N_{\rm eff}$ (PASS):**
   - On all three active benchmarks (`BM-LOW`, `BM-GUT`, `BM-LR`), $N_1$ decays in $\tau_{N_1} \le 1.25\times 10^{-23}\text{ s} \ll t_{\rm BBN}$ (including 3-body $W_R$ width), yielding $\Delta N_{\rm eff} = 0$.
   - A charged-current $W_R$ scaling estimate from SM $W_L$ decoupling ($Z_R$ neutral-current scattering adds an $O(1)$ correction) gives $T_{\rm dec} \approx 5.69\times 10^3\text{ GeV}$ (`BM-LOW`), $3.53\times 10^7\text{ GeV}$ (`BM-GUT`), and $4.32\times 10^{12}\text{ GeV}$ (`BM-LR`), yielding $\Delta N_{\rm eff}^{\text{3 light }\nu_R} = 0.141 < 0.285$ (Planck+BBN 95% CL).
2. **Conditional Bare-`PS1-EW` Dark-Matter Audit (`OPEN`):**
   - **Active benchmarks:** `0` stable BSM particles exist.
   - **Hypothetical keV sterile $N_1$:** Conditional on (i) thermal $W_R$ equilibration ($T_{\rm rh} > T_{\rm dec}$), (ii) the thermal-relic Lyman-$\alpha$ lower-bound mapping ($m_{N_1} \ge 5.3\text{ keV}$), and (iii) the 3-state type-I seesaw $m_1 = 0.015\text{ eV}$ benchmark fit, a keV $N_1$ overcloses by $47\times\text{–}134\times$ without late entropy dilution, and X-ray bounds (using the standard Majorana radiative width $\Gamma = \frac{9\alpha G_F^2}{1024\pi^4}\sin^2(2\theta) m_N^5$, giving $\tau = 4.07\times 10^{27}\text{ s}$ at $7.1\text{ keV}, \sin^2 2\theta = 10^{-10}$) force $m_{\nu_1} \le 4.3\times 10^{-7}\text{ eV}$ (conflicting with $m_1 = 0.015\text{ eV}$, though $m_1 \to 0$ remains allowed by oscillation data if non-thermal production or entropy dilution is invoked).
   - **Honest TP-00 grade for `COS-01`:** remains **`1 / PARTIAL`** pending full $W_R$ gauge transport at low $v_R$, a dedicated dark-matter extension, and CMB/recombination closure.

---

## 5. Reproduction

```bash
python -W default code/verify_phase5_uv_lfv_and_cosmo.py --root .
python -m unittest discover -s code/tests -v
```

All Phase 5 code lives in `code/verify_phase5_uv_lfv_and_cosmo.py`, unit tests in `code/tests/test_phase5_uv_lfv_and_cosmo.py`, machine-readable outputs in `results/phase5_results.json`, and the concise summary in `results/phase5_summary.md`.
