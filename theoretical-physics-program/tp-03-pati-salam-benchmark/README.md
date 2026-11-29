# TP-03 — Complete Pati–Salam benchmark

**Author:** Angus Muffatti  
**Project status:** **ACTIVE — Phase 6 complete (post-audit soundness revision; 0 fatal/failed gates; `NP-02`, `PERT-01`, `PERT-05`, `LAB-01`, `LAB-02`, and `COS-01` honestly graded `1 / PARTIAL` with truncated-spectrum 1-loop Higgs matching $\delta Z_H^{(1\ell)}$ & bent-valley $m_D(h)$ + internal RG consistency, repaired $SU(2)_R$ $W_R$-mediated leptogenesis transport, and minimal gauge-invariant `PS1-EW + DM` benchmark extensions; 43/43 unit tests pass)**  
**Current version:** 0.7.0

## Research question

Can a complete, anomaly-free and phenomenologically viable model based on

\[
SU(4)_C\times SU(2)_L\times SU(2)_R
\]

recover the Standard Model, generate neutrino masses, preserve matter stability and produce at least
one discriminating observable?

## Current result

\[
\boxed{
\begin{array}{c}
\textbf{Chiral anomaly cancellation: PASS. \quad Strict one-bidoublet Yukawa branch: FAIL.}\\
\textbf{General gauge-only scalar potential: 138 real parameters. \quad Certified }PS1\textbf{-MM }\Delta_R\textbf{-only vacuum: PASS.}\\
\textbf{Phase 4 }PS1\textbf{-EW (0 failed gates; all 5 Phase 4 physics gates honestly 1 / PARTIAL):}\\
\textbf{NP-02 (1 / PARTIAL): Balanced }\lambda_{h\Delta}=+0.06\textbf{ proves }c_{\min}=+0.0434>0\textbf{ in }\mathbb{R}^{188}\textbf{; no deeper }r=0\textbf{/188D min at BM-LOW/GUT;}\\
\textbf{BM-LR bounded-below \& metastable (}S_E\textbf{ retracted; sub-Planckian scalar Landau poles \& 138-param RGEs OPEN).}\\
\textbf{PERT-01 (1 / PARTIAL): Single-potential EW-broken }188\times 188\textbf{ computed inertia }(0,12,176)\textbf{ \& }21\times 21\textbf{ gauge spectrum (loops OPEN).}\\
\textbf{LAB-01/02 (1 / PARTIAL): Mixed 6-scalar }\Delta F=2\textbf{ (1 TeV), Blanke }W_L\text{-}W_R\;Q_4\textbf{ (}\mathrm{GeV}^{-2}\textbf{), EWPO, Rinaldi }Q_1/Q_4\;n\text{--}\bar{n}\textbf{ (1-loop SMEFT OPEN).}\\
\textbf{COS-01 (1 / PARTIAL): Consistent-sign resonant 3-fl. }+\eta_B=+6.12\times 10^{-10}\textbf{ from }z_{\rm rh}=0.2\textbf{ (}T_{\rm rh}<v_R\textbf{; kinetics/BBN/CMB/DM OPEN).}
\end{array}
}
\]

### Phase 1

For \(F_L\sim(4,2,1)\) and \(F_R^c\sim(\bar4,1,2)\), local anomalies and both \(SU(2)\) Witten parities cancel generation by generation. The hypercharge embedding \(Y=T_R^3+\frac{B-L}{2}\) reproduces one Standard Model family plus \(\nu^c\). The strict \(\Phi_1(1,2,2)\)-only branch forces \(M_d=M_e, M_u=M_D^\nu\) and is rejected; adding \(\Phi_{15}(15,2,2)\) provides the \(+1:-3\) quark–lepton Clebsch.

### Phase 2A & 2B

The neutral component of \(\Delta_R\sim(10,1,3)\) breaks \(SU(4)_C\times SU(2)_R\to SU(3)_C\times U(1)_Y\) with heavy vectors \(m_X^2=\frac12 g_4^2 v_R^2\), \(m_{W_R}^2=\frac12 g_R^2 v_R^2\), \(m_{Z_R}^2=(\frac32 g_4^2+g_R^2)v_R^2\). Exact multigraded Molien–Weyl integration yields \(7+0+131=138\) real scalar parameters. The declared `PS1-MM` moment-map potential certifies the SM-preserving coherent orbit as the global minimum of \(V_\Delta\) with 9 Goldstones and 179 positive physical modes.

### Phase 3 (`PS1-EW`, post-referee revision)

Extending `PS1-MM` with all 17 gauge-invariant quadratic and \(\Delta_R^\dagger\Delta_R\) bidoublet portal operators (25 real parameters) yields a rank-16 surjective linear map (9-dim kernel) onto the \(4\times 4\) colour-singlet doublet mass matrix \(\mathcal{M}_H^2\). Gauge-only 2-loop PS RGEs + 1-loop Weinberg–Hall thresholds stay perturbative to \(M_{\rm Pl}\) across \(v_R\in[10^{5.5}, 10^{16}]\text{ GeV}\), with an approximate \(SO(10)\) triple crossing at \(v_R = 7.32\times 10^9\text{ GeV}, M_{\rm GUT} = 8.15\times 10^{16}\text{ GeV}\), and rescaled \(\Delta_R\) quartics (\(\lambda_\Delta=0.03, \kappa_4=0.006, \kappa_R=0.0045, \lambda_{\rm eff}=0.0165\)) staying below the corrected \(136\lambda_\Delta^2\) pure-self-coupling Planck cap. Both `PS1-EW-min` (real & complex ratios at `BM-LR`, refitted at \(6\times 10^{11}\text{ GeV}\)) and `PS1-EW-gen` (all 3 benchmarks) have verified perturbative existence witnesses with direct \(2\times 2\) contraction and charged-lepton-basis PMNS round-trip recovery (`< 1e-12`).

### Phase 4 (`PS1-EW` post-audit soundness revision)

Phase 4 establishes tree-level 188D vacuum boundedness, computed EW-broken spectra, tree-level SMEFT + 1-loop box matching, and consistent-sign resonant Boltzmann witnesses while preserving every honest obstruction and open UV/loop/cosmology boundary:

- **Full 188-field vacuum stability & truncated UV diagnostics (`NP-02` = `1 / PARTIAL — BRANCH-CONDITIONAL TREE-LEVEL 188D BOUNDED`):** The exact 2-loop SM Higgs instability scale at PDG 2024/2026 central inputs (\(m_t=172.57\pm 0.29\), \(m_h=125.20\pm 0.11\text{ GeV}\), \(\alpha_s=0.1180\pm 0.0009\)) is \(v_R^{\max} = 3.17\times 10^{10}\text{ GeV}\) (\(\pm 1\sigma: [4.62\times 10^9, 4.93\times 10^{11}]\text{ GeV}\); \(\pm 2\sigma: [1.06\times 10^9, 6.30\times 10^{13}]\text{ GeV}\)). Using the balanced 3-kernel positive-portal branch (\(\lambda_{h\Delta}=+0.06\), heavy scalar \(m^2=(0.006, 0.009, 0.012)\,v_R^2\), \(\max|\text{portal}|=0.0767\)), an analytic Cauchy–Schwarz bound \(c_{\min}=+0.04335>0\) **proves \(V_4>0\) everywhere on \(\mathbb{R}^{188}\setminus\{0\}\)**, excluding \(\Phi_{15}\)–\(\Delta_R\) and tilted-\(\Delta_R\) runaways, and **`BM-LOW` and `BM-GUT` have no deeper \(r=0\) bare-mass minimum and no deeper minimum across 1042 188D rays** (2-field 1-loop CW diagnostic positive at \(10\,v_R\)). At `BM-LR` (\(5.08\times 10^{13}\text{ GeV}\)), 188D boundedness holds but \(r=0\) is deeper with no tree-level critical-point barrier (earlier \(S_E\simeq 3050\) retracted; globally stable at \(-2\sigma\)). With the exact \(6\operatorname{Tr}[(M_V^2)^2]\) gauge trace, the truncated \(O(4)\times O(60)\) RGE and the \(O(128)\) \(272\lambda_{\rm bi}^2\) diagnostic hit sub-Planckian Landau poles; full 138-parameter RGEs & 188D 1-loop stability remain **OPEN**.
- **Single-potential EW-broken \(188\times 188\) Hessian & \(21\times 21\) gauge spectrum (`PERT-01` = `1 / PARTIAL — TREE-LEVEL LOCAL SPECTRUM VERIFIED`):** Sharing the exact same potential and \(\lambda_{\rm bi}=\lambda_H^{\rm UV}(v_R)\) as `NP-02` (running tree-level \(m_h(v_R)=52.97/18.54/3.94\text{ GeV}\) at `BM-LOW`/`BM-GUT`/`BM-LR`(\(-2\sigma\)), running via 2-loop SM RGEs to \(m_h^{\rm pole}=125.20\text{ GeV}\)), the exact two-stage broken vacuum is solved to `<= 3.12e-15`. Raw \(188\times 188\) diagonalization (`Probe-1e5`, `BM-LOW`) and exact Ward-identity \(175\times 175\) + \(13\times 13\) Haynsworth inertia directly compute **\((0, 12, 176)\)** with zero hardcoded literals (`max|gold_S13| <= 5.53e-12 GeV^2`), plus exact **8 gluons + 1 photon + \(M_W, M_Z\) + 9 heavy PS vectors**. Loop-level pole-mass & unitarity closure remain **OPEN**.
- **Explicit tree-level SMEFT + 1-loop box matching (`LAB-01`, `LAB-02` = `1 / PARTIAL`):** Direct contraction of all 6 actual diagonalized mixed heavy neutral scalar eigenvectors + 1-loop QCD RG for \((C_4, C_5)\) and \((C_2, C_3, \tilde{C}_2, \tilde{C}_3)\) compared cleanly at the **1 TeV UTfit scale**, exact \(Z_R\) GIM (`<= 1.11e-15`), exact Blanke et al. / BBS \(W_L\)–\(W_R\) box onto \(Q_4=Q_2^{LR}\) with exact \(\mathrm{GeV}^{-2}\) dimension (3 TeV BBS sanity check \(3.92\times 10^{-15}\text{ GeV}^{-2}\)), exact \(21\times 21\) gauge EWPO (\(|\xi_{LR}|, |\zeta_{LR}|, |\Delta\rho|\le 4.03\times 10^{-10}\)), and exact Rinaldi (2019, Table V) \(Q_1/Q_4\) \(d=9\) \(n\text{--}\bar{n}\) matching (\(-4:1\) isospin ratio, LO + 1-loop QCD RG \(\gamma_{Q_1}^{(0)}=+4\), stability-capped \(|\lambda_{\Delta 4}|_{\rm stab,global}=0.132\implies \tau_{n\bar{n}}\ge 3.87\times 10^{12}\text{ s}\) at `BM-LOW`, \(\infty\) in `PS1-MM`) all pass. Full 1-loop SMEFT, \(\mu\to e\gamma\) dipole, and global EW/flavour likelihoods remain **OPEN**.
- **Consistent-sign Boltzmann & resonant leptogenesis (`COS-01` = `1 / PARTIAL — RESONANT LEPTOGENESIS WITNESS; BBN/CMB/DM OPEN`):** Fixed baryon sign \(\eta_B = +\frac{28}{79}\frac{3}{4}\frac{g_{*s,0}}{g_{*s,{\rm SM}}} N_{B-L}^{\rm final}\), exact Onsager-symmetric spectator + Higgs washout \(A_{\rm eff} = A_{\rm lep} + \mathbf{1}(C_H/2)^T\), and Bessel-\(K_1, K_2\) ODEs started at actual \(z_{\rm rh}=0.2\). Confirms vanilla shortfalls (`BM-GUT` `1639x`/`387x`, `BM-LOW` `1.19e6x`/`2.80e5x`); resonant `PS1-EW-gen` witnesses hit \(+\eta_B = +6.120\times 10^{-10}\) with \(T_{\rm rh}=5 M_1 < v_R\) at \(\delta_M = 6.19\times 10^{-5}\) (`BM-GUT`) and \(1.25\times 10^{-7}\) (`BM-LOW`). Kinetic approximations, BBN, CMB/recombination, and dark matter remain honestly **OPEN**.

### Phase 5 (`PS1-EW` projected 10-quartic UV RGEs, 188D CW diagnostics, LFV/quark estimates & quantum leptogenesis/BBN/DM — post-audit revision)

Phase 5 quantitatively audits the three open frontiers from Phase 4 as an additive layer while preserving all Phase 2B–4 files and 28 existing tests untouched:

- **Target 3A — Projected 10-Quartic UV RGE Truncation, `r=0`-Safe `BM-LR` Witness & Valley 1-Loop CW Matching (`NP-02`, `PERT-01`, `PERT-05` = `1 / PARTIAL`):** Verifies the closed 5-invariant \(\Delta_R^4\) subsector and Casimirs (\(\le 2\times 10^{-13}\)) while recording directional \(g_{2L}^2 g_{2R}^2\) bidoublet non-closure (`0.75` vs `2.25`, `±1.5`) proving the 10-quartic system is a projected truncation. The \(f_R=0\) zero-quartic gauge benchmark hits the \(4\pi\) perturbativity cutoff below \(M_{\rm Pl}\) for \(v_R < 1.12\times 10^{12}\text{ GeV}\), but is **not universal** (\(f_R=1.3\) at \(1.10\times 10^{12}\text{ GeV}\) reaches \(M_{\rm Pl}\) with `max|lam|=2.0414`). A repaired `r=0`-safe `BM-LR` (\(-2\sigma\)) small-quartic witness satisfies `c_min = +0.00667 > 0`, `V_min(r=0) = -0.003972 > V_vac = -0.004125` across all 128 bare bidoublet modes, no deeper minimum across 742 rays, and projected 10-quartic flow \(< 4\pi\) to \(M_{\rm Pl}\) (`max|lam| = 0.305`). Bosonic 188D+21D + simplified-fermion CW ray diagnostic is positive on all 6 rays at \(10\,v_R\), and valley matching along \(r_{\rm tree}(x)\) gives \(\Delta\lambda_H^{\rm valley}(v_R) = +0.02693\) at `BM-GUT` (retracting the invalid fixed-\(r\) `2.93e8 GeV` crossing; \(\delta Z_H\) OPEN).
- **Target 3B — Vector Leptoquark \(X_\mu\) Rare Decays & 1-Loop LFV / \(b\to s\gamma\) Estimates (`LAB-02` = `1 / PARTIAL`):** Verifies tree-level \(X_\mu\) rare decays (chirality-paired \(K_L\to\mu e\), leading scalar Dalitz \(K^+\to\pi^+\mu e\), axial-corrected \(B_s\to\mu e\); running aligned floor \(M_X \ge 2244\text{ TeV}\) tree / \(2403\text{ TeV}\) 1-loop matched vs \(2369\text{ TeV}\) frozen and VW 1994 \(\sim 1400\text{ TeV}\); `BM-LOW` passes at \(1.37\times 10^{-13} < 4.7\times 10^{-12}\)), coherent 1-loop \(\mu\to e\gamma\) (smooth \(G_\gamma(1)=1/8\), HKZ \(1/(32\pi^2 M_a^2)\), leading chiral \(X_\mu\): \(7.99\times 10^{-25} < 1.5\times 10^{-13}\)), \(\mu\to 3e\) with coherent complex-sum 6-scalar exchange (\(4.70\times 10^{-21} < 1.0\times 10^{-12}\)), rephasing-invariant KKO \(\mu\text{--}e\) conversion in Au/Ti including strange scalar overlap \(S^{(s)}\) (\(1.43\times 10^{-24} / 1.91\times 10^{-24}\)), and leading 1-loop \(b\to s\gamma\) \(W_L\)–\(W_R\) mixing + pure-\(W_R\) estimate (\(|\Delta C_7^{\rm eff}(m_b)| \le 6.53\times 10^{-9} \ll 0.05\)).
- **Target 3C — \(\Delta L=1\)/Thermal/DMPT Eq. 5.21 Quantum Leptogenesis, \(W_R\) Width & BBN / Conditional DM Audit (`COS-01` = `1 / PARTIAL`):** Corrected Giudice \(\Delta L=1\) (\(3 y_t^2/(32\pi^2)\)) + thermal masses shift \(\eta_B\) by \(-0.68\%\) at `BM-GUT` (`-0.83%` Yukawa-only diagnostic at `BM-LOW`); DMPT (arXiv:1404.1003, Eq. 5.21) oscillations boost \(\eta_B\) by \(1.99\times\) (`BM-GUT` refit \(\delta_M = 1.23\times 10^{-4}\)), verified to \(0.0028\%\) by direct 7-ODE Majorana density-matrix integration with nonzero \(\operatorname{Im}(H_{12}^2)\) on the actual `BM-GUT` Yukawa/spectator structure. Explicit 3-body \(W_R\) width confirms `BM-GUT` is Yukawa-dominated whereas `BM-LOW` (\(\Gamma_{W_R} = 1.21\times 10^{-5}\text{ GeV} = 9.0\times\Gamma_Y = 215\times H\)) requires full \(W_R\) gauge transport (OPEN). BBN/\(\Delta N_{\rm eff}\) passes (\(\Delta N_{\rm eff}=0\) on active benchmarks; \(0.141 < 0.285\) under charged-current \(W_R\) decoupling estimate for 3 light \(\nu_R\)); active benchmarks have `0` stable DM states and conditional keV \(N_1\) overcloses by \(47\times\text{–}134\times\) and conflicts with X-ray bounds (Majorana width \(1024\pi^4\)).

### Phase 6 (`PS1-EW` truncated-spectrum 1-loop $\delta Z_H$ & bent-valley matching, repaired $W_R$ leptogenesis transport, and minimal `PS1-EW + DM` extensions — post-audit revision)

Phase 6 quantitatively audits the three sharpest open physics frontiers left by Phase 5 as a strictly additive layer (preserving all Phase 2B–5 code, results, and 34 tests untouched):

- **Target 4A — Truncated-Spectrum 1-Loop Higgs Matching ($\delta Z_H^{(1\ell)}$ & Bent-Valley $m_D(h)$) + Internal RG Consistency (`PERT-01`, `NP-02` = `1 / PARTIAL`):** Computes 1-loop $\overline{\mathrm{MS}}$ $\delta Z_H^{(1\ell)}(\mu) = -d\Sigma_{H,R}^{\rm heavy}/dp^2|_{p^2=0}$ across all 188 scalars (smooth $B_0'$, Goldstone Ward identity $V_{h, G_V, b} = \pm (m_b^2/M_V) g_{Vhb}$ to `1.90e-17`), 9 Landau-gauge ($\xi=0$) heavy vectors (heavy-gauge Casimir sum rule to `2.22e-16`, anomalous-dimension slope to `4.16e-16`; isolated Landau-gauge vector pieces are gauge-dependent while $-\Delta\lambda_H^{\rm valley} + 2\lambda_H^{\rm EFT}\delta Z_H$ is Nielsen gauge-invariant), and 3 heavy Majorana $N_R$. Evaluates the neutrino determinant $m_D(h) = \sqrt{x}(Y_\nu + x D_\nu + \cdots)$ on the **same bent tree valley** $(h, c(h))$ via full bidoublet Yukawa contraction (shifting $\Delta\lambda_H^{\rm valley}(v_R)$ by `+3.19e-7` / `+7.68e-6` / `+5.64e-4` at `BM-LOW`/`BM-GUT`/`BM-LR`), and verifies **internal 1-loop RG consistency** of the matched truncated spectrum across $\mu \in [0.1\,v_R, 2\,v_R]$ (FD slope residual `3.15e-08`, canceling raw `0.3341` valley scale variation by `777x` to `4.30e-04` at `BM-GUT`, where matched $\lambda_{\rm bi}(v_R) = +0.0254 > 0$; does not bound omitted UV/light-fermion or 2-loop contributions). 2-loop matching & full 131-quartic UV RGEs remain OPEN.
- **Target 4B — Repaired $SU(2)_R$ $W_R$-Mediated Gauge Transport in Resonant Leptogenesis (`COS-01` = `1 / PARTIAL`):** Couples exact 3-body decay ($f_3(r)$) AND 2-to-2 $s$-channel (inclusive Breit–Wigner with exact 3-gen $\Gamma_{W_R} = 3.94\times 10^7 / 4.12\times 10^4\text{ GeV}$) + $t_1/t_2$-channel $W_R$ scatterings (Fermi $T^8/M_{W_R}^4$, $t_1:t_2:s = 3:1:1$, and inclusive pole limits verified) using a self-consistent 16-species SM spectator solver (tracking dynamical $N_{e_R}, D_{q1}$ in the `decoupled_1st_gen` regime, residuals `< 1e-15`) and exact channel-specific off-equilibrium $r_N$-weighted affinities into the DMPT Eq. (5.21) + $\Delta L=1$ + thermal-mass network. At `BM-GUT` (Phase 4 $\delta_M = 6.190\times 10^{-5}$), $W_R$ shifts $\eta_B$ by `+0.90%` in `decoupled_1st_gen` (refit $\delta_M = 1.241\times 10^{-4}$); at `BM-LOW`, thermal gauge scattering $\Gamma_{W_R}^{\rm scat}(z=5) = 9.53\times 10^{-5}\text{ GeV} > \Gamma_{\rm vac} = 1.35\times 10^{-5}\text{ GeV}$ exceeds the vacuum width, and $W_R$ suppresses $\eta_B$ by `54.1x` at fixed $\delta_M$ yet **still reproduces Planck $\eta_B = +6.12\times 10^{-10}$** at $\delta_M = 4.58\times 10^{-9}$ (`44.3x` peak vacuum reg / `23.7x` peak thermal-damped reg; separate full-run `all_yukawa` sensitivity `12.8x` / `8.90x`), with slice floor $v_R^{\min,\rm lepto} = 4.18\times 10^6\text{ GeV}$ (vac) / $4.66\times 10^6\text{ GeV}$ (thermal-damped) at $M_1/v_R = 0.02$. Full QKE gauge-damped coherence remains OPEN.
- **Target 4C — Minimal Gauge-Invariant `PS1-EW + DM` Extensions (`COS-01` = `1 / PARTIAL`):** Compares two minimal candidates against the official LZ 2024 HEPData Fig. 5 bound (arXiv:2410.17036, ending at `10 TeV`): (A) accidental fermionic triplet $\Sigma_L(1,3,1)$ has exact all-orders gauge matter-parity stability $P_{\rm DM} = (-1)^{2s} z_4^2$ (no ad-hoc $\mathbb{Z}_2$), $\Delta M = 166.9\text{ MeV}$, converged Born s-wave ODE $M_\Sigma = 2362\text{ GeV}$ anchored to Beneke et al. (arXiv:2009.00640) NLO Sommerfeld `2842 GeV`, and clears LZ 2024 (`3.55x`), but **breaks `BM-GUT` triple unification on the 6-pt benchmark threshold scan** ($M_{4=2L} \le 4.65\times 10^{13}\text{ GeV}$) and is **excluded as a 100% thermal relic across the 2026 H.E.S.S. Inner Galaxy Survey spectral-line analysis (arXiv:2608.07234) adopted halos including cored NFW**; (B) real scalar singlet $S(1,1,1)$ ($\mathbb{Z}_2$) at the Higgs-resonance funnel ($m_S = 62.0\text{ GeV}, \lambda_{HS} = 2.620\times 10^{-4}$, smooth double-off-shell $\Gamma_{h^*}$) hits $\Omega h^2 = 0.1200$ (with Binder et al. kinetic-decoupling caveat), clears official LZ 2024 (`16.4x`), Higgs invisible (`1.12e-5 << 0.107`), Fermi-LAT dSph, and **leaves 2-loop gauge $\beta$-functions unchanged at fixed charged inputs** (UV $S^4$/portal RGEs not audited; all 4 sampled high-mass points `{0.5, 1, 5, 10}` TeV excluded `45.6x`–`2.86x`).

## Reproduce

```bash
python -m pip install -r requirements.txt
make verify
```

This runs all Phase 2B, Phase 3, Phase 4, Phase 5, and Phase 6 verifiers and forty-three unit tests (12 Phase 2B + 10 Phase 3 + 6 Phase 4 + 6 Phase 5 + 9 Phase 6).

## Key files

- `phase1_algebraic_baseline.md`
- `phase2a_breaking_spectrum.md`
- `phase2b_scalar_invariants_and_vacuum.md`
- `phase3_electroweak_and_fermion_matching.md`
- `phase4_vacuum_smeft_and_cosmology.md`
- `phase5_uv_lfv_and_cosmology.md`
- `phase6_matching_wr_transport_and_dm.md`
- `invariant_basis_multidegrees.csv`
- `invariant_coupling_basis.csv`
- `results/invariant_coupling_basis.json`
- `branch_ledger.md`
- `acceptance_matrix.csv`
- `code/count_scalar_invariants.py`
- `code/generate_invariant_coupling_basis.py`
- `code/verify_phase2b_vacuum.py`
- `code/verify_phase3_ew_matching.py`
- `code/verify_phase4_ew_closure.py`
- `code/verify_phase5_uv_lfv_and_cosmo.py`
- `code/verify_phase6_matching_wr_and_dm.py`
- `code/tests/test_phase2b.py`
- `code/tests/test_phase3_ew.py`
- `code/tests/test_phase4_ew_closure.py`
- `code/tests/test_phase5_uv_lfv_and_cosmo.py`
- `code/tests/test_phase6_matching_wr_and_dm.py`
- `results/scalar_invariant_count.json`
- `results/phase2b_vacuum_spectrum.json`
- `results/phase3_ew_results.json`
- `results/phase3_ew_summary.md`
- `results/phase4_closure_results.json`
- `results/phase4_closure_summary.md`
- `results/phase5_results.json`
- `results/phase5_summary.md`
- `results/phase6_results.json`
- `results/phase6_summary.md`

## Next decisive calculation

Complete the remaining partial/open items: full coupled 138-parameter 1-loop scalar quartic RGEs, 2-loop UV Yukawa gauge traces above \(v_R\), 2-loop matching / multi-scale decoupling between \(\mu_S\) and \(\mu_V\), and multi-field RG-improved bounce analysis (`PERT-05` / `NP-02` / `PERT-01`); loop-level pole-mass, perturbative unitarity, and global EW/Higgs likelihood (`PERT-01`, `PERT-03`, `LAB-01`); full 1-loop SMEFT matching beyond leading dipole/box estimates and global flavour likelihood (`LAB-02`); subleading \(Z_R\) / high-\(T\) \(H\to N\ell\) / RIS \(\Delta L=2\) leptogenesis terms and CMB/recombination closure (`COS-01`); and parity-completed `PS1P`. Concrete broken-generator, vector, scalar, and mixing structures also feed into **TP-04** (`../tp-04-quark-lepton-rotations/`).

No aggregate TP-00 score is used. An applicable fatal zero terminates the claimed branch.
