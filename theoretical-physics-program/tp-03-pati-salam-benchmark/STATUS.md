# TP-03 status

**Author:** Angus Muffatti  
**Version:** 0.5.0  
**Status date:** 29 November 2026  
**Project state:** **ACTIVE — Phase 4 closure complete (0 fatal/failed gates; `PERT-01` and `LAB-02` closed at tree/box level; `NP-02` upgraded to branch-conditional pass; `COS-01` resonant baryogenesis closed, DM open)**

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

### Phase 4 — `PS1-EW` vacuum stability, EW-broken $188\times 188$ Hessian, SMEFT Wilson matching, and Boltzmann leptogenesis

- **Gate `NP-02` (upgraded from `0 / FAIL` to `1 / PARTIAL — BRANCH-CONDITIONAL PASS`):**
  - Exact 2-loop SM Higgs instability scale (PDG 2024/2026: $m_t = 172.57 \pm 0.29\text{ GeV}$, $m_h = 125.20 \pm 0.11\text{ GeV}$, $\alpha_s(M_Z) = 0.1180 \pm 0.0009$): **$v_R^{\max} = 3.17\times 10^{10}\text{ GeV}$** ($\pm 1\sigma$: $[4.62\times 10^9, 4.93\times 10^{11}]\text{ GeV}$; $\pm 2\sigma$: $[1.06\times 10^9, 6.30\times 10^{13}]\text{ GeV}$).
  - Using the two exact kernel directions of the 17-operator portal map ($\alpha_{15,0} = 0.05$ small for all 120 $\Phi_{15}$ modes; shifting $\alpha_{1,0}$ for $\lambda_{h\Delta} = +0.06$, $\max|\text{portal}| = 0.978 < \sqrt{4\pi}$): **`BM-LOW` ($10^7\text{ GeV}$) and `BM-GUT` ($7.32\times 10^9\text{ GeV}$) are strictly copositive, absolutely globally stable at tree level, UV-perturbative to $M_{\rm Pl}$, and strictly positive across all rays at 1-loop Coleman–Weinberg + 3-coupling RG-improved effective potential (all 188 scalars + 21 vectors + top + $3\,N_R$)**!
  - Exact boundary-minimum theorem $V(x_*, 0) - V(0, r_0) = \frac{\lambda_{\rm eff} r_0^2}{\lambda_H^{\rm UV}}\lambda_H^{\rm SM}(v_R)$ (verified to `2.1e-16`) proves that at **`BM-LR`** ($5.08\times 10^{13}\text{ GeV}$, central $m_t$) the positive-portal potential is **asymptotically bounded below and UV-perturbative to $M_{\rm Pl}$ but cosmologically metastable** ($S_E \simeq 3050 \gg 400$; becomes **absolutely globally stable** within $-2\sigma$), while Phase 3's negative-portal `BM-LR` point fails both boundedness below and perturbativity ($\lambda_H^{\rm UV} = +41.15 > 4\pi$).
- **Gate `PERT-01` (upgraded from `1 / PARTIAL` to `2 / PASS AT TREE LEVEL`):**
  - Exact two-stage EW-broken vacuum $(\langle\Delta_R\rangle = v_R^{\rm EW}, \langle\Phi_1\rangle, \langle\Phi_{15}\rangle)$ with $V_{\rm bi}^{(4)} = \lambda_{\rm bi}(I_1 + I_{15})^2$ (gauge-invariant to `9.40e-16`) solved to `< 3e-16` stationarity error across all benchmarks (including $\delta v_R$ backreaction and induced heavy-doublet VEVs).
  - Direct raw unrotated $188\times 188$ real scalar Hessian at `Probe-1e5` and `BM-LOW`, plus exact cancellation-free Schur-complement reduction across all 3 benchmarks, certifies **12 exact eaten Goldstones** (rank-12 broken gauge orbit residual `< 3.4e-16`), **1 physical SM Higgs** ($m_h = 125.20\text{ GeV}$), **175 strictly positive heavy physical modes (0 tachyons)**, and exact $21\times 21$ gauge spectrum (**8 gluons + 1 photon + $M_W, M_Z$ + 9 heavy PS vectors**).
- **Gate `LAB-02` (upgraded from `1 / PARTIAL` to `2 / PASS AT TREE-LEVEL SMEFT + 1-LOOP BOX LEVEL`):**
  - Explicit tree-level $\Delta F = 2$ matching of all 3 heavy neutral Higgs doublets ($H_{2,3,4}^0$) + Buras–Misiak–Urban 1-loop QCD RG running ($\eta_{44}, \eta_{45}, \eta_{55}$), exact $Z_R$ GIM cancellation (`<= 1.1e-15`), explicit $W_L$–$W_R$ box ($C_5^K$), exact $21\times 21$ gauge-matrix EWPO ($|\xi_{LR}|, |\zeta_{LR}|, |\Delta\rho| \le 4\times 10^{-10}$), and exact $SU(4)_C\times SU(2)_R$ $\mathcal{O}_{\Delta 4}$ sextet $d=9$ $n\text{--}\bar{n}$ lattice matching (Clebsch $+16:-8$, $\tau_{n\bar{n}}(\lambda_{\Delta 4}=1) \ge 4.70\times 10^{11}\text{ s}$ at `BM-LOW`, $\infty$ in `PS1-MM`) all pass across `BM-LOW`, `BM-GUT`, and `BM-LR`.
- **Gate `COS-01` (advanced within `1 / PARTIAL`):**
  - Exact Bessel-$K_1, K_2$ Boltzmann ODEs confirm the vanilla hierarchical shortfall at `BM-GUT` (`1639x` unflavored, `181x` 3-flavor) and `BM-LOW` (`1.19e6x` unflavored, `1.31e5x` 3-flavor).
  - Explicit perturbative resonant `PS1-EW-gen` witnesses match Planck $\eta_B = (6.12 \pm 0.04)\times 10^{-10}$ in the active 3-flavor regime while maintaining $T_{\rm rh} < v_R$ (diluting $\pi_2=\mathbb{Z}$ monopoles and $\pi_1=\mathbb{Z}_2$ strings) and reproducing all 18 SM+neutrino observables (`< 2.4e-12`), at explicit degeneracy tuning $\delta_M = 6.83\times 10^{-5}$ (`BM-GUT`) and $1.38\times 10^{-7}$ (`BM-LOW`). **Dark matter remains honestly `OPEN`**.
- combined reproducibility suite: **28/28 tests pass** (12 Phase 2B + 10 Phase 3 + 6 Phase 4).

## Current frontier

TP-03 (`PS1-EW`) now has **zero failed (`0`) gates** under TP-00. All four Phase 4 targets (`NP-02`, `PERT-01`, `LAB-02`, `COS-01`) are backed by deterministic code, machine-readable JSON/Markdown summaries, and unit tests. Concrete broken-generator, vector, scalar, and quark–lepton mixing structures remain ready for **TP-04** (`tp-04-quark-lepton-rotations/`).

## Remaining open items for future phases

- full coupled 138-parameter 1-loop scalar quartic RGE system and 2-loop UV Yukawa gauge traces above \(v_R\) (`PERT-05`, full UV completion of `NP-02`), plus explicit \(SO(10)\) parent thresholds if unified;
- dark-matter completion of `PS1-EW` (extra stabilizing symmetry or multiplet for `COS-01`);
- full 1-loop \(\mu \to e\gamma\) dipole matching and NLO pole-residue/unitarity audit (`PERT-03`);
- parity-completed `PS1P` (\(\Delta_L\) + Type-II seesaw + domain-wall audit) and faithful global gauge quotient (`ALG-04`).
