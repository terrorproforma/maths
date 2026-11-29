# TP-03 — Complete Pati–Salam benchmark

**Author:** Angus Muffatti  
**Project status:** **ACTIVE — Phase 4 post-audit soundness revision complete (0 fatal/failed gates; `NP-02`, `PERT-01`, `LAB-01`, `LAB-02`, and `COS-01` honestly graded `1 / PARTIAL` with all tree/box/witness results verified and loop/UV/cosmology gaps explicitly documented)**  
**Current version:** 0.5.1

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

## Reproduce

```bash
python -m pip install -r requirements.txt
make verify
```

This runs all Phase 2B, Phase 3, and Phase 4 verifiers and twenty-eight unit tests (12 Phase 2B + 10 Phase 3 + 6 Phase 4).

## Key files

- `phase1_algebraic_baseline.md`
- `phase2a_breaking_spectrum.md`
- `phase2b_scalar_invariants_and_vacuum.md`
- `phase3_electroweak_and_fermion_matching.md`
- `phase4_vacuum_smeft_and_cosmology.md`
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
- `code/tests/test_phase2b.py`
- `code/tests/test_phase3_ew.py`
- `code/tests/test_phase4_ew_closure.py`
- `results/scalar_invariant_count.json`
- `results/phase2b_vacuum_spectrum.json`
- `results/phase3_ew_results.json`
- `results/phase3_ew_summary.md`
- `results/phase4_closure_results.json`
- `results/phase4_closure_summary.md`

## Next decisive calculation

Complete the remaining partial/open items: full coupled 138-parameter 1-loop scalar quartic RGEs, sub-Planckian Landau-pole resolution, 2-loop UV Yukawa gauge traces above \(v_R\), and 188D 1-loop effective-potential / multi-field bounce analysis (`PERT-05` / `NP-02`); loop-level pole-mass, perturbative unitarity, and global EW/Higgs likelihood (`PERT-01`, `PERT-03`, `LAB-01`); full 1-loop SMEFT / \(\mu\to e\gamma\) dipole matching and global flavour likelihood (`LAB-02`); quantum leptogenesis transport, BBN/CMB, and a dark-matter sector (`COS-01`); and parity-completed `PS1P`. Concrete broken-generator, vector, scalar, and mixing structures also feed into **TP-04** (`../tp-04-quark-lepton-rotations/`).

No aggregate TP-00 score is used. An applicable fatal zero terminates the claimed branch.
