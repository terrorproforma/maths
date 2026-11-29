# TP-03 status

**Author:** Angus Muffatti  
**Version:** 0.5.1  
**Status date:** 29 November 2026  
**Project state:** **ACTIVE — Phase 4 post-audit soundness revision complete (0 fatal/failed gates; `NP-02`, `PERT-01`, `LAB-01`, `LAB-02`, and `COS-01` honestly graded `1 / PARTIAL` with all verified tree/box/witness milestones and open loop/UV/cosmology items explicitly recorded)**

## Phase ledger

### Phase 1 — algebra and Yukawa structure

- generation-by-generation local anomaly cancellation: **PASS**;
- both \(SU(2)\) Witten parities: **PASS**;
- Standard Model hypercharges: **PASS**;
- `PS0` one-bidoublet mass relations: **FATAL FAIL**;
- \((15,2,2)\) Clebsch repair: **PASS algebraically**.

### Phase 2A — breaking orbit

- unique full-SM-singlet high-scale direction: **IDENTIFIED**;
- unbroken group \(SU(3)_C\times SU(2)_L\times U(1)_Y\): **PASS**;
- broken generators/eaten Goldstones: **9**;
- heavy-vector spectrum: **PASS**.

### Phase 2B — scalar invariants and vacuum

- complete complex-field invariant count:
  \[
  N_2=7,\quad N_3=0,\quad N_4=131;
  \]
- complete 138-element irreducible coupling-channel basis: **PASS**;
- gauge-only `PS1` predictivity: **FAIL — 138 scalar parameters**;
- named `PS1-MM` branch: **DEFINED**;
- global boundedness and desired-orbit theorem (\(\Delta_R\)-only): **PASS**;
- full \(188\times188\) high-scale scalar Hessian: **PASS**;
- accidental exact Goldstones: **NONE**;
- physical tachyons: **NONE**;
- deeper colour/charge-breaking minimum: **EXCLUDED IN `PS1-MM`**;
- Phase 2B reproducibility suite: **12/12 tests pass**.

### Phase 3 — `PS1-EW` electroweak matching, RG running, fermion/neutrino fit and stability audit (post-referee revision)

- explicit gauge-invariant \(\Phi_1\)–\(\Phi_{15}\)–\(\Delta_R\) portal potential: **17 operators (25 real parameters)** mapping via a **rank-16 surjective linear map (9-dim kernel)** onto \(\mathcal{M}_H^2\); gauge invariance `< 1e-14`; all \(\Delta_R^2\) portals vanish identically on \(\langle\Delta_R\rangle\);
- electroweak hierarchy fine-tuning: **EXPLICIT** (\(\Delta_{\rm FT} = v_R^2/\mu_{\rm SM}^2 \sim 10^{10}\text{–}3.3\times 10^{23}\));
- gauge-only 2-loop PS RGEs + Weinberg–Hall 1-loop thresholds (`PERT-05`): **PARTIAL** — perturbative to \(M_{\rm Pl}\) across \(v_R\in[10^{5.5},10^{16}]\text{ GeV}\), approximate \(SO(10)\) triple crossing at \(v_R = 7.32\times 10^9\text{ GeV}\), \(M_{\rm GUT} = 8.15\times 10^{16}\text{ GeV}\) (2-loop UV Yukawa traces and \(M_{\rm GUT}\) parent thresholds omitted);
- corrected 60-real-component \(\Delta_R\) pure-self-coupling Landau pole (\(136\lambda_\Delta^2 - 36\lambda_\Delta\kappa_4 - 16\lambda_\Delta\kappa_R\)): rescaled to \(\lambda_\Delta = 0.03, \kappa_4 = 0.006, \kappa_R = 0.0045\) (\(\lambda_{\rm eff}=0.0165\)), staying below the pure-self-coupling Planck starting cap across all 3 benchmarks (full coupled 138-parameter scalar RGEs remain open);
- fermion/neutrino existence fits (`REC-03`): **PARTIAL (existence/interpolation)** — `PS1-EW-min` (30 real Yukawa parameters vs 18 observables) passes with real and complex ratios at `BM-LR` and refitted at \(v_R = 6.0\times 10^{11}\text{ GeV}\); `PS1-EW-gen` passes across all 3 benchmarks with direct \(2\times 2\) contraction and charged-lepton-basis PMNS round-trip `< 1e-12`;
- Phase 3 reproducibility suite: **10/10 tests pass** (preserved intact).

### Phase 4 — `PS1-EW` vacuum stability, EW-broken $188\times 188$ Hessian, SMEFT Wilson matching, and Boltzmann leptogenesis (post-audit soundness revision)

- **Gate `NP-02` (`1 / PARTIAL — BRANCH-CONDITIONAL TREE-LEVEL 188D BOUNDED`):**
  - Exact 2-loop SM Higgs instability scale (PDG 2024/2026: $m_t = 172.57 \pm 0.29\text{ GeV}$, $m_h = 125.20 \pm 0.11\text{ GeV}$, $\alpha_s(M_Z) = 0.1180 \pm 0.0009$): **$v_R^{\max} = 3.17\times 10^{10}\text{ GeV}$** ($\pm 1\sigma$: $[4.62\times 10^9, 4.93\times 10^{11}]\text{ GeV}$; $\pm 2\sigma$: $[1.06\times 10^9, 6.30\times 10^{13}]\text{ GeV}$).
  - Using a balanced 3-direction kernel shift of the 17-operator portal map ($\lambda_{h\Delta} = +0.06$, heavy scalar mass-squareds $(0.006, 0.009, 0.012)\,v_R^2$, $\max|\text{portal}| = 0.0767 < \sqrt{4\pi}$), an analytic Cauchy–Schwarz lower bound proves $V_{\rm portal}(\Phi_1, \Phi_{15}, \Delta_R) \ge +0.04335\,r(I_1 + I_{15}) > 0$ **everywhere on $\mathbb{R}^{188}\setminus\{0\}$**, proving **full 188-field quartic boundedness below** (eliminating both the $\Phi_{15}$–$\Delta_R$ and tilted $e_{27} + 0.1 e_0$ runaways).
  - At **`BM-LOW`** ($10^7\text{ GeV}$) and **`BM-GUT`** ($7.32\times 10^9\text{ GeV}$), there is **no deeper $r=0$ bare-mass minimum** ($V_{\min}(r=0)/v_R^4 = -0.003002, -0.004065 > -0.004125$) and **no deeper minimum across 1042 structured/random 188D rays**, while the 2-field 1-loop Coleman–Weinberg diagnostic is strictly positive at $10\,v_R$.
  - At **`BM-LR`** ($5.08\times 10^{13}\text{ GeV}$, central $m_t$), the 188-field potential is bounded below but metastable ($V_{\min}(r=0)/v_R^4 = -0.005080 < -0.004125$; globally stable within $-2\sigma$). The earlier scale-invariant $S_E \simeq 3050$ bounce claim is **RETRACTED** (no tree-level barrier exists at the critical point; a multi-field RG-improved bounce with the finite-$v_{\rm EW}$/radiative barrier remains **OPEN**). Phase 3's negative-portal `BM-LR` point remains `FAIL` (unbounded below & $\lambda_H^{\rm UV} = +41.15 > 4\pi$).
  - **Honest UV RGE scope:** With the exact $\Delta_R$ gauge trace $6\operatorname{Tr}[(M_V^2)^2] = 12.20 / 7.33 / 5.41$, the truncated $O(4)\times O(60)$ radial RGE hits sub-Planckian Landau poles at $6.50\times 10^{10} / 4.79\times 10^{14} / 9.28\times 10^{18}\text{ GeV}$, and the $O(128)$ bidoublet $272\lambda_{\rm bi}^2$ diagnostic hits poles at $1.76\times 10^{10} / 1.81\times 10^{14} / 1.57\times 10^{19}\text{ GeV}$. Full 138-parameter RGEs and 188D 1-loop stability remain **OPEN**.
- **Gate `PERT-01` (`1 / PARTIAL — TREE-LEVEL LOCAL SPECTRUM VERIFIED`):**
  - Shares the **exact same** balanced potential and $\lambda_{\rm bi} = \lambda_H^{\rm UV}(v_R)$ with `NP-02` (running tree-level Higgs mass $m_h(v_R) = 52.97 / 18.54 / 3.94\text{ GeV}$ at `BM-LOW` / `BM-GUT` / `BM-LR` $-2\sigma$, running via 2-loop SM RGEs to $m_h^{\rm pole} = 125.20\text{ GeV}$ at $M_t$).
  - Exact two-stage EW-broken vacuum solved to `<= 3.12e-15`; direct raw $188\times 188$ Hessian (`Probe-1e5`, `BM-LOW`) and exact Ward-identity $175\times 175$ + $13\times 13$ Haynsworth inertia across all benchmarks directly compute **$(n_{\rm neg}, n_{\rm zero}, n_{\rm pos}) = (0, 12, 176)$ with zero hardcoded literals** (`max|gold_S13| <= 5.53e-12 GeV^2`) and exact $21\times 21$ gauge spectrum (**8 gluons + 1 photon + $M_W, M_Z$ + 9 heavy PS vectors**). Loop-level pole-mass & unitarity closure remain **OPEN**.
- **Gate `LAB-01` (`1 / PARTIAL — DECOUPLING & CALIBRATED HIGGS`):**
  - Single light SM-like Higgs doublet with $v_{\rm EW}^2/v_R^2 \le 6\times 10^{-10}$ decoupling; global EW/Higgs likelihood and EW-scale pole running remain **OPEN**.
- **Gate `LAB-02` (`1 / PARTIAL — TREE-LEVEL SMEFT & BOX CHECKS`):**
  - Direct contraction of all **6 actual diagonalized mixed heavy neutral scalar eigenvectors** + 1-loop QCD RG for $(C_4, C_5)$ and $(C_2, C_3), (\tilde{C}_2, \tilde{C}_3)$ compared cleanly at the **1 TeV UTfit scale** (no scale mixing), exact $Z_R$ GIM (`<= 1.11e-15`), exact **Blanke et al. (arXiv:1111.5014 §3.3.1) / Beall–Bander–Soni $W_L$–$W_R$ box onto $Q_4 = Q_2^{LR}$ ($\mathrm{GeV}^{-2}$)** (3 TeV manifest-LRSM sanity check $3.92\times 10^{-15}\text{ GeV}^{-2}$), exact $21\times 21$ gauge EWPO ($|\xi_{LR}|, |\zeta_{LR}|, |\Delta\rho| \le 4.03\times 10^{-10}$), and exact **Rinaldi et al. (2019, Table V)** $Q_1/Q_4$ $d=9$ $n\text{--}\bar{n}$ matching ($-4:1$ isospin ratio, LO + 1-loop QCD RG $\gamma_{Q_1}^{(0)} = +4$, evaluated at the $\Delta_R$ stability cap $|\lambda_{\Delta 4}|_{\rm stab,global} = 0.132$ giving $\tau_{n\bar{n}} \ge 3.87\times 10^{12}\text{ s}$ at `BM-LOW`, $\infty$ in `PS1-MM`) all pass. Full 1-loop SMEFT, $\mu\to e\gamma$ dipole matching, and global flavour likelihood remain **OPEN**.
- **Gate `COS-01` (`1 / PARTIAL — RESONANT LEPTOGENESIS WITNESS; BBN/CMB/DM OPEN`):**
  - Fixed consistent baryon sign $\eta_B = +\frac{28}{79}\frac{3}{4}\frac{g_{*s,0}}{g_{*s,{\rm SM}}} N_{B-L}^{\rm final}$ (no second sign flip), exact Onsager-symmetric spectator + Higgs washout $A_{\rm eff} = A_{\rm lep} + \mathbf{1}(C_H/2)^T$, and Bessel-$K_1, K_2$ Boltzmann ODEs started at the actual declared reheating point $z_{\rm rh} = M_1/T_{\rm rh} = 0.2$.
  - Vanilla hierarchical shortfalls: `BM-GUT` (`1639x` unfl. / `387x` 3-fl.) and `BM-LOW` (`1.19e6x` unfl. / `2.80e5x` 3-fl.).
  - Explicit perturbative resonant `PS1-EW-gen` witnesses hit $+\eta_B = +6.120\times 10^{-10}$ from zero initial abundance at $z_{\rm rh} = 0.2$ ($T_{\rm rh} = 5 M_1 < v_R$, diluting $\pi_2=\mathbb{Z}$ monopoles and $\pi_1=\mathbb{Z}_2$ strings) at degeneracy tuning $\delta_M = 6.19\times 10^{-5}$ (`BM-GUT`) and $1.25\times 10^{-7}$ (`BM-LOW`). Kinetic approximations ($\Delta L=1$ scatterings, thermal masses, quantum density-matrix transport), BBN, recombination/CMB, and dark matter remain honestly **OPEN**.
- combined reproducibility suite: **28/28 tests pass** (12 Phase 2B + 10 Phase 3 + 6 Phase 4, including explicit hostile-audit regression tests).

## Current frontier

TP-03 (`PS1-EW`) has **zero failed (`0`) gates** under TP-00, with all five Phase 4 physics gates (`NP-02`, `PERT-01`, `LAB-01`, `LAB-02`, `COS-01`) honestly graded `1 / PARTIAL` and backed by deterministic code, machine-readable JSON/Markdown outputs, and unit tests. Concrete broken-generator, vector, scalar, and quark–lepton mixing structures remain ready for **TP-04** (`tp-04-quark-lepton-rotations/`).

## Remaining open items for future phases

- full coupled 138-parameter 1-loop scalar quartic RGE system, resolution of sub-Planckian scalar Landau poles, 2-loop UV Yukawa gauge traces above \(v_R\), and 188D 1-loop effective-potential / multi-field RG-improved bounce analysis (`PERT-05`, `NP-02`), plus explicit \(SO(10)\) parent thresholds if unified;
- loop-level pole-mass matching, perturbative unitarity, and global EW/Higgs likelihood (`PERT-01`, `PERT-03`, `LAB-01`);
- full 1-loop SMEFT / \(\mu \to e\gamma\) dipole matching and global flavour likelihood (`LAB-02`);
- quantum density-matrix / \(\Delta L=1\) leptogenesis transport, BBN/CMB audit, and dark-matter completion of `PS1-EW` (`COS-01`);
- parity-completed `PS1P` (\(\Delta_L\) + Type-II seesaw + domain-wall audit) and faithful global gauge quotient (`ALG-04`).
