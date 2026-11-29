# TP-03 — Complete Pati–Salam benchmark

**Author:** Angus Muffatti  
**Project status:** **ACTIVE — Phase 4 closure complete (0 fatal/failed gates; `PERT-01` & `LAB-02` closed at tree/box level; `NP-02` branch-conditional pass; `COS-01` resonant baryogenesis closed, DM open)**  
**Current version:** 0.5.0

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
\textbf{Phase 4 }PS1\textbf{-EW (0 failed gates): PERT-01 PASS (EW-broken }188\times 188\textbf{ Hessian: 12 Goldstones, }m_h=125.20\text{ GeV}\textbf{, 175 heavy);}\\
\textbf{LAB-02 PASS (tree SMEFT }\Delta F=2\textbf{ + }W_R\textbf{ box + EWPO + sextet }n\text{--}\bar{n}\textbf{); NP-02 PARTIAL/PASS (BM-LOW \& BM-GUT globally stable;}\\
\textbf{BM-LR metastable }S_E\simeq 3050\textbf{); COS-01 PARTIAL (resonant 3-flavor Boltzmann }\eta_B=6.12\times 10^{-10}\textbf{ with }T_{\rm rh}<v_R\textbf{; DM OPEN).}
\end{array}
}
\]

### Phase 1

For \(F_L\sim(4,2,1)\) and \(F_R^c\sim(\bar4,1,2)\), local anomalies and both \(SU(2)\) Witten parities cancel generation by generation. The hypercharge embedding \(Y=T_R^3+\frac{B-L}{2}\) reproduces one Standard Model family plus \(\nu^c\). The strict \(\Phi_1(1,2,2)\)-only branch forces \(M_d=M_e, M_u=M_D^\nu\) and is rejected; adding \(\Phi_{15}(15,2,2)\) provides the \(+1:-3\) quark–lepton Clebsch.

### Phase 2A & 2B

The neutral component of \(\Delta_R\sim(10,1,3)\) breaks \(SU(4)_C\times SU(2)_R\to SU(3)_C\times U(1)_Y\) with heavy vectors \(m_X^2=\frac12 g_4^2 v_R^2\), \(m_{W_R}^2=\frac12 g_R^2 v_R^2\), \(m_{Z_R}^2=(\frac32 g_4^2+g_R^2)v_R^2\). Exact multigraded Molien–Weyl integration yields \(7+0+131=138\) real scalar parameters. The declared `PS1-MM` moment-map potential certifies the SM-preserving coherent orbit as the global minimum of \(V_\Delta\) with 9 Goldstones and 179 positive physical modes.

### Phase 3 (`PS1-EW`, post-referee revision)

Extending `PS1-MM` with all 17 gauge-invariant quadratic and \(\Delta_R^\dagger\Delta_R\) bidoublet portal operators (25 real parameters) yields a rank-16 surjective linear map (9-dim kernel) onto the \(4\times 4\) colour-singlet doublet mass matrix \(\mathcal{M}_H^2\). Gauge-only 2-loop PS RGEs + 1-loop Weinberg–Hall thresholds stay perturbative to \(M_{\rm Pl}\) across \(v_R\in[10^{5.5}, 10^{16}]\text{ GeV}\), with an approximate \(SO(10)\) triple crossing at \(v_R = 7.32\times 10^9\text{ GeV}, M_{\rm GUT} = 8.15\times 10^{16}\text{ GeV}\), and rescaled \(\Delta_R\) quartics (\(\lambda_\Delta=0.03, \kappa_4=0.006, \kappa_R=0.0045, \lambda_{\rm eff}=0.0165\)) staying below the corrected \(136\lambda_\Delta^2\) pure-self-coupling Planck cap. Both `PS1-EW-min` (real & complex ratios at `BM-LR`, refitted at \(6\times 10^{11}\text{ GeV}\)) and `PS1-EW-gen` (all 3 benchmarks) have verified perturbative existence witnesses with direct \(2\times 2\) contraction and charged-lepton-basis PMNS round-trip recovery (`< 1e-12`).

### Phase 4 (`PS1-EW` vacuum, EW-broken Hessian, SMEFT & Boltzmann closure)

Phase 4 resolves the four open/failed Phase 3 gates while preserving all honest obstructions:

- **Vacuum stability & 1-loop effective potential (`NP-02` = `1 / PARTIAL — BRANCH-CONDITIONAL PASS`):** The exact 2-loop SM Higgs instability scale at PDG 2024/2026 central inputs (\(m_t=172.57\pm 0.29\), \(m_h=125.20\pm 0.11\text{ GeV}\), \(\alpha_s=0.1180\pm 0.0009\)) is \(v_R^{\max} = 3.17\times 10^{10}\text{ GeV}\) (\(\pm 1\sigma: [4.62\times 10^9, 4.93\times 10^{11}]\text{ GeV}\); \(\pm 2\sigma: [1.06\times 10^9, 6.30\times 10^{13}]\text{ GeV}\)). Using the two exact kernel directions of the 17-operator portal map (\(\alpha_{15,0}=0.05\), \(\lambda_{h\Delta}=+0.06\), all portal couplings \(<0.98\)), **`BM-LOW` and `BM-GUT` are strictly globally stable, UV-perturbative to \(M_{\rm Pl}\), and strictly positive across all rays at 1-loop Coleman–Weinberg + RG-improved effective potential** (all 188 scalars + 21 vectors + top + \(3\,N_R\)). At `BM-LR` (\(5.08\times 10^{13}\text{ GeV}\)), the exact boundary-minimum theorem proves the positive-portal vacuum is bounded below and cosmologically metastable (\(S_E\simeq 3050\gg 400\); globally stable within \(-2\sigma\)), while Phase 3's negative-portal `BM-LR` point fails both boundedness below and perturbativity (\(\lambda_H^{\rm UV}=41.15>4\pi\)).
- **True EW-broken \(188\times 188\) Hessian & \(21\times 21\) gauge spectrum (`PERT-01` = `2 / PASS AT TREE LEVEL`):** Completing the potential with \(V_{\rm bi}^{(4)} = \lambda_{\rm bi}(I_1+I_{15})^2\) (gauge-invariant to `9.40e-16`), the exact two-stage broken vacuum is solved to `< 3e-16`. Raw \(188\times 188\) diagonalization (`Probe-1e5` and `BM-LOW`) and exact Schur-complement reduction (all 3 benchmarks) certify **12 exact eaten Goldstones** (orbit residual `< 3.4e-16`), **1 physical SM Higgs** (\(m_h=125.20\text{ GeV}\)), **175 positive heavy scalar modes** (0 tachyons), and **8 gluons + 1 photon + \(M_W, M_Z\) + 9 heavy PS vectors**.
- **Explicit SMEFT Wilson-coefficient matching (`LAB-02` = `2 / PASS AT TREE-LEVEL SMEFT + 1-LOOP BOX LEVEL`):** Tree-level matching of all 3 heavy neutral Higgs doublets (\(C_4, C_2, \tilde{C}_2\) + BMU 1-loop QCD RG for \(K^0, B_d, B_s, D^0\)), exact \(Z_R\) GIM (`<= 1.1e-15`), \(W_L\)–\(W_R\) box (\(C_5^K\)), exact \(21\times 21\) gauge-matrix EWPO (\(|\xi_{LR}|, |\zeta_{LR}|, |\Delta\rho|\le 4\times 10^{-10}\)), and exact \(SU(4)_C\times SU(2)_R\) \(\mathcal{O}_{\Delta 4}\) sextet \(d=9\) \(n\text{--}\bar{n}\) lattice matching (Clebsch \(+16:-8\), \(\tau_{n\bar{n}}(\lambda_{\Delta 4}=1)\ge 4.70\times 10^{11}\text{ s}\) at `BM-LOW`, \(\infty\) in `PS1-MM`) all pass across all three benchmarks.
- **Boltzmann & resonant leptogenesis (`COS-01` = `1 / PARTIAL`):** Exact Bessel-\(K_1, K_2\) Boltzmann ODEs confirm the vanilla hierarchical shortfall at `BM-GUT` (`1639x`/`181x`) and `BM-LOW` (`1.19e6x`/`1.31e5x`). Explicit perturbative resonant `PS1-EW-gen` witnesses match Planck \(\eta_B = 6.12\times 10^{-10}\) in the active 3-flavor regime with \(T_{\rm rh} < v_R\) (diluting \(\pi_2=\mathbb{Z}\) monopoles and \(\pi_1=\mathbb{Z}_2\) strings) at explicit tuning \(\delta_M = 6.83\times 10^{-5}\) (`BM-GUT`) and \(1.38\times 10^{-7}\) (`BM-LOW`). **Dark matter remains honestly `OPEN`.**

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

Complete the remaining partial/open items: full coupled 138-parameter 1-loop scalar quartic RGEs and 2-loop UV Yukawa gauge traces above \(v_R\) (`PERT-05` / UV completion of `NP-02`), a dark-matter sector for `COS-01`, full 1-loop \(\mu\to e\gamma\) dipole matching and pole-residue/unitarity audits (`PERT-03`), and parity-completed `PS1P`. Concrete broken-generator, vector, scalar, and mixing structures also feed into **TP-04** (`../tp-04-quark-lepton-rotations/`).

No aggregate TP-00 score is used. An applicable fatal zero terminates the claimed branch.
