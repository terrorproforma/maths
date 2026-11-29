# TP-03 Phase 6 (`PS1-EW`) — Truncated-Spectrum 1-Loop Higgs Matching ($\delta Z_H^{(1\ell)}$ & Bent-Valley $\Delta\lambda_H^{\rm valley}$) + Internal RG Consistency, Repaired $SU(2)_R$ $W_R$-Mediated Leptogenesis Transport, and Minimal Gauge-Invariant `PS1-EW + DM` Extensions

**Author:** Angus Muffatti  
**Project:** TP-03 — Complete Pati–Salam benchmark  
**Status:** **PHASE 6 COMPLETE (POST-AUDIT SOUNDNESS REVISION) — ALL THREE SHARPEST OPEN FRONTIERS LEFT BY PHASE 5 (`PERT-01`/`NP-02`, `COS-01` $W_R$ TRANSPORT, `COS-01` DARK MATTER EXTENSIONS) QUANTITATIVELY AUDITED UNDER STRICT TP-00 EPISTEMIC GRADING (0 FAILED GATES; 43/43 UNIT TESTS PASS; ALL PARTIAL/OPEN BOUNDARIES EXPLICITLY SCOPED)**  
**Active branches:** `PS1-EW-gen` (full 4-Dirac-Yukawa branch), `PS1-EW-min` (`BM-LR`), and minimal dark-matter extensions `PS1-EW + S(1,1,1)` and `PS1-EW + \Sigma_L(1,3,1)`, built purely additively on the audited Phase 2B–5 baseline (`19df68a`).

---

## 1. Terminal Result

Phase 6 quantitatively audits all three sharpest open physics frontiers left by Phase 5 while leaving every Phase 2B, Phase 3, Phase 4, and Phase 5 code, result, and test file untouched:

\[
\boxed{
\begin{array}{c}
\textbf{Target 4A (PERT-01 / NP-02 — 1 / PARTIAL): 1-loop }\delta Z_H^{(1\ell)}(\mu)\textbf{ (188D scalars + 9 Landau-gauge heavy vectors + 3 }N_R\textbf{)}\\
\textbf{+ bent-valley }m_D(h)=\sqrt{x}(Y_\nu+xD_\nu+\cdots)\textbf{ (}D_\nu\textbf{ shift }+7.68\times 10^{-6}\textbf{ BM-GUT, }+5.64\times 10^{-4}\textbf{ BM-LR);}\\
\textbf{Internal 1-loop RG consistency across }\mu\in[0.1v_R, 2v_R]\textbf{ (FD residual }3.15\times 10^{-8}\textbf{, }777\times\textbf{ scale cancellation at BM-GUT; }\lambda_{\rm bi}(v_R)=+0.0254>0\textbf{).}\\
\textbf{Target 4B (COS-01 — 1 / PARTIAL): Repaired }W_R\textbf{ 3-body + 2-to-2 }s/t_1/t_2\textbf{ transport (16-species spectator closure, exact }r_N\textbf{ affinities, 3-gen }\Gamma_{W_R}\textbf{):}\\
\textbf{BM-GUT shifts }+0.90\%\textbf{ in decoupled 1st-gen regime (refit }\delta_M=1.241\times 10^{-4}\textbf{); BM-LOW suppressed }54.1\times\textbf{ yet hits Planck at }\delta_M=4.58\times 10^{-9}\\
\textbf{(peak }44.3\times\textbf{ vac / }23.7\times\textbf{ thermal-damped; slice floor }v_R^{\min,\rm lepto}=4.18\times 10^6\text{ / }4.66\times 10^6\text{ GeV; QKE thermal coherence OPEN).}\\
\textbf{Target 4C (COS-01 DM Extension — 1 / PARTIAL): }S(1,1,1)\textbf{ resonance (}62.0\text{ GeV, }\lambda_{HS}=2.62\times 10^{-4}\textbf{) hits }\Omega h^2=0.120,\\
\textbf{clears official LZ 2024 (}16.4\times\textbf{), }h\to\text{inv, Fermi-LAT \& preserves 2-loop gauge }\beta\textbf{-functions (4 high-mass pts }0.5\text{--}10\text{ TeV excluded; kin.\ dec.\ & UV }S^4\textbf{ OPEN);}\\
\Sigma_L(1,3,1)\textbf{ (Beneke et al.\ }2.842\text{ TeV) has exact gauge parity }P_{\rm DM}=(-1)^{2s}z_4^2\textbf{ \& }\Delta M=166.9\text{ MeV, but breaks BM-GUT on 6-pt scan \& H.E.S.S.-excluded.}
\end{array}
}
\]

---

## 2. Target 4A (`PERT-01` / `NP-02`) — Truncated-Spectrum 1-Loop Higgs Matching ($\delta Z_H^{(1\ell)}$ & Bent-Valley $\Delta\lambda_H^{\rm valley}$) + Internal RG Consistency

### 2.1. 1-Loop Self-Energy Derivative $\delta Z_H^{(1\ell)}(\mu) = -\left.d\Sigma_{H,R}^{\rm heavy}(p^2)/dp^2\right|_{p^2=0}$ and Gauge-Invariance Scope

In the unbroken electroweak phase at the high-scale matching boundary ($\langle\Delta_R\rangle = (v_R/\sqrt{2})|44,+1\rangle$, $\langle\Phi\rangle = 0$), the canonically normalized EFT Higgs field $h_{\rm EFT} = (1 + \delta Z_H^{(1\ell)})^{1/2} h_{\rm UV}$ receives three 1-loop heavy-sector contributions (computed in **Landau gauge $\xi = 0$**, matching the Coleman–Weinberg effective potential):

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
   - **Explicit Nielsen gauge-invariance note:** Isolated Landau-gauge ($\xi = 0$) heavy-vector $\delta Z_H^{(\rm heavy\,gauge)}$ and heavy-vector Coleman–Weinberg pieces are individually gauge-dependent; only the physical matched quartic combination $\Delta\lambda_H^{\rm UV\leftarrow EFT}(\mu) = -\Delta\lambda_H^{\rm valley}(\mu) + 2\lambda_H^{\rm EFT}\delta Z_H^{(1\ell)}(\mu)$ is Nielsen gauge-invariant.
3. **Heavy Majorana $N_R + \ell_L$ loops (`3` heavy $N_R$):**
   \[
   \delta Z_H^{(N_R)}(\mu) = +\frac{1}{16\pi^2} \sum_{k=1}^3 (Y_\nu^\dagger Y_\nu)_{kk} \left(\ln\frac{\mu^2}{M_{N_k}^2} + \frac{1}{2}\right),
   \]
   reproducing $\mu\partial_\mu \delta Z_H^{(N_R)} = +\frac{2}{16\pi^2}\operatorname{Tr}(Y_\nu^\dagger Y_\nu)$ to **`6.62e-23`** (`BM-GUT`) and **`1.08e-18`** (`BM-LR`, where $\operatorname{Tr}(Y_\nu^\dagger Y_\nu) = 0.0474$ gives $\delta Z_H^{(N_R)}(v_R) = +8.30\times 10^{-4}$).

### 2.2. Bent-Valley Neutrino Determinant $m_D(h)$, Matching Relation & Internal 1-Loop RG Consistency ($\mu \in [0.1\,v_R, 2\,v_R]$)

Along the **exact heavy-field stationary valley** ($\partial V_{\rm tree}/\partial r = 0$ and $\partial V_{\rm tree}/\partial c_a = 0$ for all 6 heavy neutral bidoublets), the heavy bidoublets develop an $O(h^3)$ displacement $c(h) = \vec{\alpha}\,x^{3/2} + \cdots$ ($x = h^2/2$). Evaluating the full bidoublet Yukawa contraction (`verify_yukawa_forward_contraction`) on the **same bent tree valley** $(h, c(h))$ used for the scalar and vector Hessians gives
\[
m_D(h) = \sqrt{x}\left(Y_\nu + x D_\nu + O(x^2)\right),
\]
which shifts the $x^2$ coefficient of each heavy Majorana neutrino squared mass $M_{N_i}^2(x)$ by $+4\operatorname{Re}(Y_\nu^\dagger D_\nu)_{ii}$! Finite-difference evaluation on the exact bent valley matches the analytic $4\operatorname{Re}(Y_\nu^\dagger D_\nu)_{ii}$ formula to `<= 1.85e-07` across all three benchmarks, restoring the exact bent-valley $D_\nu$ threshold shifts:
- **$\Delta\lambda_H^{\rm valley}(v_R)$ shift from $D_\nu$:** **`+3.19e-07`** (`BM-LOW`), **`+7.68e-06`** (`BM-GUT`), **`+5.64e-04`** (`BM-LR`).
- **Truncated beta-jump shift from $D_\nu$:** **`-3.02e-07`** (`BM-LOW`), **`-7.27e-06`** (`BM-GUT`), **`-5.34e-04`** (`BM-LR`).

Along the stationary valley, the envelope theorem guarantees that 1-loop heavy-field tadpole/VEV shifts $\delta\Phi_H^{(1)}$ enter $V_{\rm eff}$ only at $O(\text{2-loop})$. Combining the bent-valley $6\times 6$ $(\nu_L, N_R^c)$ seesaw determinant, 175 heavy scalars, 9 heavy vectors, and $\delta Z_H^{(1\ell)}(\mu)$ gives the truncated-spectrum 1-loop $\overline{\mathrm{MS}}$ matching relation:
\[
\lambda_H^{\rm EFT}(\mu) = \lambda_H^{\rm UV,tree}(\mu) + \Delta\lambda_H^{\rm valley}(\mu) - 2\lambda_H^{\rm EFT}\delta Z_H^{(1\ell)}(\mu)
\quad\Longleftrightarrow\quad
\lambda_H^{\rm UV,tree}(\mu) = \lambda_H^{\rm EFT}(\mu) + \underbrace{\left[-\Delta\lambda_H^{\rm valley}(\mu) + 2\lambda_H^{\rm EFT}\delta Z_H^{(1\ell)}(\mu)\right]}_{\Delta\lambda_H^{\rm UV\leftarrow EFT}(\mu)},
\]
where $\lambda_H^{\rm UV,tree} \equiv \lambda_{\rm bi} - \lambda_{h\Delta}^2 / (4\lambda_{\rm eff})$.

| Benchmark ($\mu = v_R$) | $\lambda_H^{\rm EFT}(v_R)$ | $\Delta\lambda_H^{\rm valley}(v_R)$ | $\delta Z_H^{(1\ell)}(v_R)$ | $2\lambda_H^{\rm EFT}\delta Z_H(v_R)$ | $\Delta\beta_{\lambda_H}^{\rm trunc}$ | FD slope residual | Raw valley span ($0.1\text{--}2 v_R$) | $O(\text{2-loop})$ residual (suppression) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`BM-LOW`** | $+0.02314$ | $+0.07257$ | $-0.04887$ | $-2.262\times 10^{-3}$ | $+0.18385$ | `4.51e-08` | `0.5579` | `1.35e-03` (**`414x`**) |
| **`BM-GUT`** | $+0.002835$ | $+0.03172$ | $-0.04258$ | $-2.414\times 10^{-4}$ | $+0.11130$ | `3.15e-08` | `0.3341` | `4.30e-04` (**`777x`**) |
| **`BM-LR` ($-2\sigma$)** | $+0.000128$ | $+0.01846$ | $-0.03717$ | $-9.494\times 10^{-6}$ | $+0.08308$ | `1.77e-08` | `0.2489` | `8.14e-05` (**`3058x`**) |

- **Honest epistemic scope of the RG identity:** The $\sim 10^{-8}$ slope residual and `777x` scale cancellation test **internal 1-loop Callan–Symanzik consistency of the matched truncated-spectrum threshold** (between two evaluations of the same 175-scalar + 9-vector + 3-$N_R$ bent-valley spectrum). They do **not** claim "exact one-loop matching closure" and do **not** bound omitted 1-loop UV/light-fermion or 2-loop matching contributions.
- **Light-mode EFT cross-check:** $\frac{1}{32\pi^2}\frac{1}{2}\frac{d^2}{dx^2}\operatorname{STr}[M_{\rm light}^4]|_{x=0}$ independently reproduces both the exact SM EFT scalar quartic $24\lambda_H^2/(16\pi^2)$ (`1.27e-14` at `BM-GUT`, `1.35e-12` at `BM-LOW`) and SM gauge box $\frac{3}{8}(2 g_{2L}^4 + (g_{2L}^2 + g_{Y,\rm tree}^2)^2)/(16\pi^2)$ (`5.56e-13` at `BM-GUT`).
- **Honest Higgs-stability window & sensitivity band ($\mu \in [\mu_S, v_R]$):**
  - Pure EFT stability below $v_R$ ($\lambda_H^{\rm EFT}(\mu) > 0$ for $\mu \le v_R$) retains $v_R^{\max} = 3.17\times 10^{10}\text{ GeV}$ (central PDG) and $6.30\times 10^{13}\text{ GeV}$ ($-2\sigma$).
  - At `BM-GUT` ($\mu = v_R$) with the balanced positive portal ($\lambda_{h\Delta} = +0.06$, tree boost $+0.05455$), the 1-loop physical shift $\Delta\lambda_H^{\rm UV\leftarrow EFT}(v_R) = -0.03196$ partially offsets the tree boost, leaving **matched $\lambda_{\rm bi}(v_R) = +0.02542 > 0$** (`BM-LOW`: $+0.00286 > 0$; `BM-LR` $-2\sigma$: $+0.03621 > 0$).
  - Across $\mu/v_R \in \{0.1, 0.2, 0.5, 1.0, 2.0\}$ at `BM-GUT`, the raw matched $\lambda_{\rm bi}(\mu)$ runs from $-0.231$ (at $\mu \approx \mu_S = 0.101\,v_R$, driven by large heavy-vector logs $+0.306$) through $-0.052$ ($\mu = 0.5\,v_R$) to $+0.0254$ ($\mu = v_R$) and $+0.1026$ ($\mu = 2\,v_R$) — reflecting the large truncated UV beta function $\beta_{\lambda_H^{\rm tree}}^{\rm UV,trunc} = +0.1093$ across the separated heavy-scalar ($\mu_S = 0.101\,v_R$) and heavy-vector ($\mu_V = 0.482\,v_R$) mass scales. **Honest scope:** 2-loop matching, multi-scale EFT decoupling between $\mu_S$ and $\mu_V$, and full 131-quartic UV RGEs remain **OPEN**; `PERT-01` and `NP-02` stay **`1 / PARTIAL`**.

---

## 3. Target 4B (`COS-01`) — Repaired $SU(2)_R$ $W_R$-Mediated Gauge Transport in Resonant Leptogenesis

### 3.1. Self-Consistent 16-Species Spectator Closure, Exact Channel-Specific $r_N$ Affinities & 3-Generation $\Gamma_{W_R}$

Following Frère–Hambye–Vertongen (JHEP 01 (2009) 051) and Bhupal Dev–Millington–Pilaftsis–Teresi (NPB 886 (2014) 569; PRD 91 (2015) 053009), we couple the repaired $W_R$-mediated transport network into the DMPT Eq. (5.21) + $\Delta L = 1$ + thermal-mass Boltzmann solver using exact deviation variables $\delta_i = n_{N_i} - n_{N_i}^{\rm eq}(z)$ (eliminating stiff float64 cancellation) and exact analytic Jacobians:

- **Self-consistent 16-species SM spectator chemical-potential solver:** Rather than assuming $\mu_{\ell_R} + \mu_u - \mu_d = \mu_{\ell_L} + \mu_H$ (which fails whenever first-generation Yukawas are out of equilibrium), we solve the exact 16-species linear system $(\mu_{q_1..3}, \mu_{u_1..3}, \mu_{d_1..3}, \mu_{\ell_1..3}, \mu_{e_1..3}, \mu_H)$ matching the benchmark temperature regime of `verify_phase4_ew_closure.py:2349`:
  - **`decoupled_1st_gen` ($10^5 \le M_1 < 10^9\text{ GeV}$, active for `BM-GUT` and `BM-LOW`):** $y_e, y_u, y_d$ are switched off while $y_{\mu,\tau,c,s,t,b}$, electroweak sphalerons, QCD sphalerons, and hypercharge neutrality hold (`max residual = 2.22e-16`, QCD sphaleron residual `9.02e-17`, exact recovery of Phase 4's $A_{\rm eff}$ at $N_{e_R} = D_{q1} = 0$ to `1.11e-16`). Because $W_R$ reactions change the otherwise-conserved 1st-generation right-handed charges $N_{e_R}$ and $D_{q1} := \frac{1}{2}(N_{u_R} - N_{d_R})$ (under aligned right-handed quarks, where reconstructed $V_R$ first-row off-diagonal probabilities are $O(10^{-11})$), we track all **5 dynamical charges** $(N_{\Delta_e}, N_{\Delta_\mu}, N_{\Delta_\tau}, N_{e_R}, D_{q1})$ explicitly!
  - **`all_yukawa` ($M_1 < 10^5\text{ GeV}$, active in the $v_R^{\min}$ floor scan and checked as a separate full-run bracketing sensitivity on `BM-LOW`):** all 9 SM Yukawas are equilibrated (`3` charges $N_{\Delta_e}, N_{\Delta_\mu}, N_{\Delta_\tau}$, `max residual < 1e-15`).
- **Exact channel-specific off-equilibrium $r_N$-weighted $W_R$ scattering affinities ($r_N \equiv n_N / n_N^{\rm eq}$):**
  - 3-body decay/inverse-decay $N \leftrightarrow \ell_R^\pm q\bar{q}'$: linearized washout affinity $\mu_{\ell_R} + \bar{\mu}_u - \bar{\mu}_d$ (with exact finite-$M_{W_R}$ phase-space factor $f_3(r)$, `f3_err = 2.14e-13`).
  - $s$-channel $N \ell_R^- \leftrightarrow d_R \bar{u}_R$: linearized affinity **`r_N \mu_{\ell_R} + \bar{\mu}_u - \bar{\mu}_d`** (NOT $r_N(\mu_{\ell_R} + \bar{\mu}_u - \bar{\mu}_d)$).
  - $t_1$-channel $N u_R \leftrightarrow \ell_R^+ d_R$: linearized affinity **`\mu_{\ell_R} - \bar{\mu}_d + r_N \bar{\mu}_u`**.
  - $t_2$-channel $N d_R \leftrightarrow \ell_R^- u_R$: linearized affinity **`\mu_{\ell_R} + \bar{\mu}_u - r_N \bar{\mu}_d`**.
  Each channel's reaction density ($\gamma_s, \gamma_{t_1}, \gamma_{t_2}$) is tabulated separately with exponentially scaled Bessel functions `kve` and interpolated via `CubicSpline`.
- **Exact 3-generation $W_R$ width & inclusive Breit–Wigner pole note:** $\Gamma_{W_R}$ uses the actual benchmark right-handed neutrino masses $(M_1, M_2, M_3)$ (including the kinematic suppression of $W_R \to \ell_R N_3$ when $M_3$ approaches $M_{W_R}$), giving **`3.944e+07 GeV`** (`BM-GUT`) and **`4.121e+04 GeV`** (`BM-LOW`). In the inclusive $s$-channel Breit–Wigner treatment ($W_R$ integrated out, not tracked as a dynamical species), no real-intermediate-state (RIS) subtraction is required; tracking dynamical $W_R$ with explicit RIS subtraction remains outside this scope.
- **Flavor projector provenance:** Benchmark right-handed branching fractions $p_{R,i\alpha} = |V_{R,\alpha i}^{\ell N}|^2$ come from the separate $f_R$ Takagi orientation reconstructed in `reconstruct_ps1_ew_gen_matrices` ($p_{R,1} = [0.737, 0.161, 0.101]$, $p_{R,2} = [0.250, 0.622, 0.128]$); flavor-universal $p_R = 1/3$ is explicitly checked alongside them and used in the $v_R^{\min}$ slice scan.
- **Thermal gauge-scattering coherence damping & dual regulators:** At `BM-LOW`, the thermal $W_R$ scattering relaxation rate $\Gamma_{W_R}^{\rm scat}(z=5) = 9.53\times 10^{-5}\text{ GeV}$ exceeds both the vacuum width $\Gamma_{\rm vac} = 1.35\times 10^{-5}\text{ GeV}$ and the resonant mass splitting $\Delta M$ near the peak! Because thermal gauge scattering damps $N_1$–$N_2$ coherence, we report **both**:
  1. the **vacuum-width DMPT regulator** ($\Gamma_{\rm vac} = \Gamma_Y + \Gamma_{W_R}^{\rm 3b}$), and
  2. a **thermal-scattering-damped regulator** ($\Gamma_{\rm eff}(z) = \Gamma_{\rm vac} + \Gamma_{W_R}^{\rm scat}(z)$), explicitly noting that a full QKE / density-matrix derivation of gauge-damped thermal coherence remains **OPEN**.
- **Verified asymptotic limits:**
  - Low-$T$ Fermi 4-fermion limit ($M_1 \ll T \ll M_{W_R}$): $\gamma_s^{(1\text{-chg})}/\gamma_s^{\rm Fermi} = 0.99928$, exact helicity ratio $t_1 : t_2 : s = 3.0020 : 1.0007 : 1$ (expected $3:1:1$), and exact $T^8$ scaling ratio `1.00029`.
  - Narrow-width inclusive on-shell $W_R$ pole limit: $\gamma_s^{\rm num}/\gamma_s^{\rm pole} = 1.00143$.

### 3.2. `BM-GUT`, `BM-LOW`, and Slice-Dependent $v_R^{\min,\rm lepto}$ Floor

| Witness ($z_{\rm rh} = 0.2$, `decoupled_1st_gen`) | $M_{W_R}$ / $\Gamma_{W_R}$ [GeV] | $K_{W_R}^{\rm 3b}$ | $\Gamma_{\rm vac}$ / $\Gamma_{W_R}^{\rm scat}(z=5)$ [GeV] | Shift at Phase 4 $\delta_M$ | Resonant peak $\eta_B^{\max}$ (vac / therm-damp) | Refit $\delta_M$ for $\eta_B = +6.12\times 10^{-10}$ (vac / therm-damp) |
|---|---:|---:|---:|---:|---:|---:|
| **`BM-GUT`** ($7.32\times 10^9$ GeV, $M_1 = 10^8$) | `2.43e9` / `3.94e7` | `0.094` | `3.52e-1` / `1.04e-2` | **`+0.90%`** (`-4.14%` unif.\ $p_R$) | `22236x` / `21804x` Planck | **`1.241e-04`** / **`1.241e-04`** (PASS) |
| **`BM-LOW`** ($1.00\times 10^7$ GeV, $M_1 = 2\times 10^5$) | `3.01e6` / `4.12e4` | `215.8` | `1.35e-5` / `9.53e-5` | **`-98.15%`** (**`54.1x`** supp.) | **`44.3x`** / **`23.7x`** Planck | **`4.578e-09`** / **`4.575e-09`** (PASS) |

**Key physics findings:**
1. **`BM-GUT` self-consistent update:** Starting from Phase 4's $\delta_M = 6.190\times 10^{-5}$ (`eta_B_no_WR = 1.216e-9` under DMPT Eq. 5.21), in the self-consistent `decoupled_1st_gen` regime $p_{R,1e} = 0.737$ channels most $W_R$ reactions into decoupled $e_R$ (with $y_e = 0$ blocking direct transfer to $\Delta_e$), so early $W_R$ thermal population slightly wins over washout (`+0.90%` shift, vs `-4.14%` for flavor-universal $p_R = 1/3$). Refitting $\delta_M$ to Planck gives **`1.241e-04`** under both regulators.
2. **`BM-LOW` survives repaired $W_R$ transport under both regulators & spectator sensitivities:** At Phase 4 $\delta_M = 1.250\times 10^{-7}$, $W_R$ transport suppresses $\eta_B$ by **`54.1x`** (`2.24e-11`, or `2.04e-11` for uniform $p_R = 1/3$). Moving deeper into resonance reproduces Planck $\eta_B = +6.12\times 10^{-10}$ at $\delta_M = 4.58\times 10^{-9}$ with **`44.3x`** headroom under the vacuum regulator, dropping to **`23.7x`** under thermal gauge-scattering coherence damping ($\Gamma_{\rm eff}(z) = \Gamma_{\rm vac} + \Gamma_{W_R}^{\rm scat}(z)$). In a separate bracketing sensitivity run with `all_yukawa` applied throughout from $z_{\rm rh} = 0.2$ (bounding maximal Yukawa equilibration), the headroom tightens to **`12.8x`** (vac, refit $\delta_M = 1.32\times 10^{-9}$) / **`8.90x`** (thermal-damped, refit $\delta_M = 1.32\times 10^{-9}$), still cleanly reproducing Planck.
3. **Slice-dependent $W_R$-washout floor ($M_1/v_R = 0.02$, uniform $p_R = 1/3$):** Scanning $v_R \in [1.5\times 10^6, 10^7]\text{ GeV}$ on the Phase 4/5 `BM-LOW` Casas–Ibarra slice ($\omega_{12} = 0.5 - 0.4i$, $M_1 = 0.02\,v_R$) yields:
   - **Vacuum-width regulator:** **$v_R^{\min,\rm lepto} = 4.18\times 10^6\text{ GeV}$** (`0.053x` at $1.5\times 10^6$, `0.608x` at $3.5\times 10^6$, `1.56x` at $4.9\times 10^6\text{ GeV}$, all continuously in the `all_yukawa` regime $M_1 < 10^5\text{ GeV}$).
   - **Thermal-damped regulator:** **$v_R^{\min,\rm lepto} = 4.66\times 10^6\text{ GeV}$** (`0.042x` at $1.5\times 10^6$, `0.456x` at $3.5\times 10^6$, `1.14x` at $4.9\times 10^6\text{ GeV}$).
   - Both floors are slice-dependent and relax strongly if $M_1/v_R$ is reduced ($M_1/v_R = 0.01$ at $3.5\times 10^6\text{ GeV}$ drops $K_{W_R}$ from `616.6` to `76.9` and restores `128.9x` / `86.8x` Planck).
4. **Honest scope:** Full QKE / density-matrix treatment of gauge-damped thermal coherence, subleading $Z_R$ $\Delta L = 0$ scattering ($(M_{W_R}/M_{Z_R})^4 = 0.6\%\text{--}1.4\%$ of $W_R$), high-$T$ $H\to N\ell$ decays, and RIS-subtracted $\Delta L = 2$ scatterings remain **OPEN**.

---

## 4. Target 4C (`COS-01` Dark Matter Extension) — Quantitative Audit of Minimal Gauge-Invariant `PS1-EW + DM` Candidates

Because bare `PS1-EW` has 0 stable BSM states on active benchmarks (Phase 5), we construct and quantitatively audit two minimal gauge-invariant Pati–Salam dark-matter extensions against the **official LZ 2024 HEPData Fig. 5 combined observed curve** (`DOI: 10.17182/hepdata.155182.v2/t1`, arXiv:2410.17036, 26 points spanning $[9, 10000]\text{ GeV}$, raising `ValueError` outside that domain):

| Property / Constraint | Candidate A: Accidental Fermionic Triplet $\Sigma_L \sim (1, 3, 1)$ | Candidate B: Real Scalar Singlet $S \sim (1, 1, 1)$ Higgs Portal ($\mathbb{Z}_2$) |
|---|---|---|
| **Stability symmetry** | **Exact all-orders gauge matter parity** $P_{\rm DM} = (-1)^{2s} z_4^2 = (-1)^{2s+3(B-L)}$ (NO ad-hoc $\mathbb{Z}_2$!) | Explicit $\mathbb{Z}_2: S \to -S$ imposed |
| **Anomalies (local / Witten)** | Zero local triangle; Witten $2 T(\mathbf{3}) = 4 \equiv 0 \pmod 2$ | Gauge singlet (trivial) |
| **Thermal freeze-out ($\Omega h^2 = 0.120$)** | Converged Born s-wave ODE ($x_{\max}=10^4$ + analytic tail, conv err `9.3e-12`): $M_\Sigma^{\rm Born\,ODE} = 2362\text{ GeV}$; anchored to **Beneke et al. (arXiv:2009.00640)** NLO Sommerfeld **`2842 GeV`** (`2207 GeV` Born); $\Delta M = 166.9\text{ MeV}$ | **Higgs resonance ($m_S = 62.0\text{ GeV}$):** smooth double-off-shell $\Gamma_{h^*}$ + converged Gondolo–Gelmini ODE (quad err `1.4e-7`) gives $\lambda_{HS} = 2.620\times 10^{-4}$ ($\Omega h^2 = 0.1200$); **explicit kinetic-decoupling caveat** near $m_h/2$ (Binder et al., arXiv:1706.07433). 4 sampled high-mass points `{0.5, 1, 5, 10}` TeV need $\lambda_{HS} = 0.141\text{--}3.08$ |
| **Direct detection (official LZ 2024 Fig. 5)** | **PASS:** 1-loop $\sigma_{\rm SI} = 2.3\times 10^{-47}\text{ cm}^2$ (**`3.55x`** below official LZ 2024 `8.17e-47` at `2842 GeV`) | **Resonance PASS:** $\sigma_{\rm SI} = 1.53\times 10^{-49}\text{ cm}^2$ (**`16.4x`** below official LZ 2024 `2.51e-48`). **All 4 sampled high-mass points EXCLUDED** (`45.6x` at 0.5 TeV, `24.8x` at 1 TeV, `5.64x` at 5 TeV, `2.86x` at 10 TeV; LZ Fig. 5 ends at 10 TeV — no continuous interval or $>10\text{ TeV}$ extrapolation claimed) |
| **Collider / Higgs invisible** | **PASS:** $2842\text{ GeV} \gg 660\text{ GeV}$ (LHC disappearing track, $c\tau\approx 5.6\text{ cm}$) | **PASS:** $\mathrm{BR}(h\to\mathrm{inv}) = 1.12\times 10^{-5} \ll 0.107$ (ATLAS/PDG 95% CL) |
| **Indirect $\gamma$-ray detection** | **EXCLUDED ACROSS H.E.S.S. TESTED HALOS:** 2026 H.E.S.S. Inner Galaxy Survey spectral-line analysis (arXiv:2608.07234) excludes a 100% thermal Wino across Einasto, NFW, and its **cored NFW** model (the earlier 2022 continuum analysis PRL 129 (2022) 111101 excluded cored profiles) | **PASS:** Today's off-resonance $\langle\sigma v\rangle_{v=10^{-3}} = 3.42\times 10^{-29}\text{ cm}^3/\text{s} \ll 1.5\times 10^{-26}$ (Fermi-LAT dSph) |
| **2-Loop `BM-GUT` gauge unification & UV RG** | **BREAKS `BM-GUT` ON 6-PT SCAN:** $\Delta b_{2L} = +\frac43, \Delta B_{2L,2L} = +\frac{64}{3}$ pulls $g_4 = g_{2L} \le 4.65\times 10^{13}\text{ GeV}$ with $|g_{2R} - g_{2L}| \ge 0.057$ across the 6-point benchmark threshold scan (not a global UV bound) | **PRESERVES 2-LOOP GAUGE $\beta$-FUNCTIONS:** $\Delta b = (0, 0, 0)$ leaves `BM-GUT` gauge running unchanged at fixed charged inputs; $\Delta\beta_{\lambda_H} > 0$; **$S^4$ and $S$–$\Delta_R/\Phi$ UV portal RGEs NOT audited here** (Planck perturbativity NOT claimed) |

**Cleanest `PS1-EW + DM` benchmark verdict (strict TP-00 honesty):**
- **`BM-GUT` gauge-$\beta$-preserving candidate:** `PS1-EW + S(1,1,1)` at the Higgs-resonance funnel ($m_S = 62.0\text{ GeV}, \lambda_{HS} = 2.620\times 10^{-4}$) hits $\Omega h^2 = 0.1200$ under chemical/kinetic equilibrium, clears official LZ 2024 Fig. 5 (`16.4x`), Higgs invisible (`9500x`), and Fermi-LAT dSph, and leaves 2-loop gauge beta functions unchanged at fixed charged inputs — at the honest cost of an explicit $\mathbb{Z}_2$ parity, $\sim 1\%$ resonance proximity to $m_h/2$, open early kinetic-decoupling corrections (Binder et al., arXiv:1706.07433), and un-evolved UV $S^4$/$S$–$\Delta_R/\Phi$ portal RGEs.
- **Accidental-symmetry candidate:** `PS1-EW + \Sigma_L(1,3,1)` (Beneke et al. NLO Sommerfeld anchor $M_\Sigma = 2842\text{ GeV}$) achieves automatic all-orders gauge stability without any $\mathbb{Z}_2$ via Pati–Salam matter parity $P_{\rm DM} = (-1)^{2s} z_4^2$ and clears official LZ 2024 (`3.55x`), at the honest cost of breaking `BM-GUT` $SO(10)$ triple unification on the 6-point benchmark threshold scan and facing **2026 H.E.S.S. Inner Galaxy Survey spectral-line (arXiv:2608.07234) exclusion across all adopted halos (including its cored NFW model)** as a 100% thermal relic.
- **Honest TP-00 grade for `COS-01`:** remains **`1 / PARTIAL`** (bare `PS1-EW` has 0 stable DM states; extensions carry explicit caveats; and full QKE gauge-damped coherence, kinetic decoupling, CMB/recombination, and subleading leptogenesis $Z_R$/$H\to N\ell$/RIS $\Delta L=2$ terms remain **OPEN**).

---

## 5. Reproduction

```bash
python -W default code/verify_phase6_matching_wr_and_dm.py --root .
python -W default -m unittest discover -s code/tests -v
```

All Phase 6 code lives in `code/verify_phase6_matching_wr_and_dm.py`, unit tests in `code/tests/test_phase6_matching_wr_and_dm.py`, machine-readable outputs in `results/phase6_results.json`, and the concise summary in `results/phase6_summary.md`.
