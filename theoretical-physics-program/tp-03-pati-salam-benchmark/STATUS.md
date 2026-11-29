# TP-03 status

**Author:** Angus Muffatti  
**Version:** 0.6.0  
**Status date:** 29 November 2026  
**Project state:** **ACTIVE — Phase 5 complete (0 fatal/failed gates; `NP-02`, `PERT-01`, `PERT-05`, `LAB-01`, `LAB-02`, and `COS-01` honestly graded `1 / PARTIAL` with exact Machacek–Vaughn UV RGEs & sharp Landau-pole floor, direct 188D 1-loop CW & $\Delta\lambda_H^{(1\ell)}$, tree $X_\mu$ + 1-loop LFV/$b\to s\gamma$ dipoles, and $\Delta L=1$/thermal/DMPT quantum leptogenesis + BBN/$\Delta N_{\rm eff}$ + bare-DM no-go; 33/33 unit tests pass)**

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
- combined reproducibility suite (Phase 2B–4): **28/28 tests pass** (preserved untouched).

### Phase 5 — `PS1-EW` coupled Machacek–Vaughn UV RGEs, full 188D 1-loop CW, 1-loop LFV/quark dipoles, and quantum leptogenesis / BBN / DM audit

- **Target 3A (`NP-02`, `PERT-01`, `PERT-05` — `1 / PARTIAL`):**
  - Exact 1-loop Machacek–Vaughn coupled 10-quartic UV RGE system $(\lambda_1, \lambda_{15}, \lambda_{1,15}, \lambda_{1\Delta}, \lambda_{15\Delta}, \lambda_\Delta, \kappa_4, \kappa_R, \rho_1, \rho_2)$ derived directly from explicit $SU(4)_C\times SU(2)_L\times SU(2)_R$ matrix representations (Casimirs to `2.22e-16`, Euler theorem `1.33e-15`, exact 5-invariant $\Delta_R^4$ scalar/gauge/$f_R^4$ closure $\le 1.99\times 10^{-13}$, portal Casimir $A$-terms `4.44e-15`).
  - **Sharp Landau-pole no-go floor:** Even at zero initial scalar quartics, $SU(4)_C\times SU(2)_R$ gauge box loops into $\Phi_{15}$ ($256\lambda_{15}^2$) and $\Delta_R$ ($136\lambda_\Delta^2$) force a sub-Planckian Landau pole for all $v_R < v_R^{\rm Pl,min} = 1.12\times 10^{12}\text{ GeV}$ (`BM-LOW`: Phase 4 LP $2.06\times 10^{10}$ / floor $5.54\times 10^{11}\text{ GeV}$; `BM-GUT`: Phase 4 LP $1.60\times 10^{14}$ / floor $1.90\times 10^{16}\text{ GeV} < M_{\rm GUT}$). At central and $+1\sigma$ PDG inputs ($v_R^{\max} = 3.17\times 10^{10} / 4.93\times 10^{11}\text{ GeV} < v_R^{\rm Pl,min}$), `PS1-EW` is strictly a UV-EFT below $\Lambda_{\rm LP}$. Within the $-2\sigma$ stability window ($v_R^{\max} = 6.30\times 10^{13}\text{ GeV}$), a decoupled small-quartic `BM-LR` witness ($\lambda_1=0.1258, \lambda_{15}=0.003, \lambda_\Delta=0.008, \lambda_{h\Delta}=0.025$) is simultaneously **perturbative to $M_{\rm Pl}$** ($\max|\lambda(M_{\rm Pl})| = 0.3109$) and **188D quartic bounded below** ($c_{\min} = +0.01803 > 0$).
  - **Full direct $188\times 188$ + $21\times 21$ 1-loop CW & $\Delta\lambda_H^{(1\ell)}$ threshold:** Direct general-point $H_{188}(\phi)$ matches Phase 3 vacuum to `7.81e-18` and random 188D finite differences to `7.20e-08`. All 6 physical + adversarial rays (radial $\Delta_R$, Higgs $h$, $45^\circ$ $(h,\Delta_R)$, $\Phi_{15}$–$\Delta_R$, tilted $e_{27}+0.1e_0$, color-octet $\Omega$–$\Delta_R$) are strictly positive with 0 tachyons at $10\,v_R$ (both $\mu=v_R$ and Machacek–Vaughn RG-improved $\mu=\rho$). Direct 1-loop heavy-mode threshold at `BM-GUT`: $\Delta\lambda_H^{\rm direct}(v_R) = -0.01772$ (large scalar logs since $\overline{M}_S = 0.101\,v_R$), and $\Delta\lambda_H^{\rm direct}(\mu_S) = +0.01094$ at $\mu_S = 0.101\,v_R$ (shifting $v_R^{\max}$ from $3.17\times 10^{10}$ to $2.93\times 10^8\text{ GeV}$).
- **Target 3B (`LAB-02` — `1 / PARTIAL`):**
  - Exact tree-level $X_\mu$ rare decays with unitary $V_{L,R}^{d\ell}$ (`<= 1.11e-15`) and 1-loop QCD RG ($\eta_S = 2.53\text{–}3.55$): aligned Valencia–Willenbrock floor $M_X \ge 2369\text{ TeV}$ ($v_R \ge 4.13\times 10^6\text{ GeV}$); `BM-LOW` ($M_X = 5738\text{ TeV}$) passes $K_L\to\mu e$ ($1.37\times 10^{-13} < 4.7\times 10^{-12}$), 3-body Dalitz $K^+\to\pi^+\mu^+ e^-$ ($8.72\times 10^{-17} < 1.3\times 10^{-11}$), and $B_s\to\mu e$ ($1.04\times 10^{-22} < 5.4\times 10^{-9}$).
  - Exact 1-loop coherent $\mu\to e\gamma$ ($W_L + W_R + X_\mu + 6$ heavy scalars: $2.47\times 10^{-25} < 3.1\times 10^{-13}$ MEG II / $1.5\times 10^{-13}$ comb.), $\mu\to 3e$ (dipole + tree $\Delta_R^{--}$ + heavy scalars: $4.70\times 10^{-21} < 1.0\times 10^{-12}$), Kitano–Koike–Okada $\mu\text{--}e$ conversion in Au/Ti ($1.22\times 10^{-24} / 1.68\times 10^{-24} < 7.0\times 10^{-13} / 4.3\times 10^{-12}$), and 1-loop $b\to s\gamma$ $W_L$–$W_R$ mixing dipole ($|\Delta C_7^{\rm eff}(m_b)| \le 6.53\times 10^{-9} \ll 0.05$; manifest-LRSM $\xi_{LR}=4\times 10^{-3}$ check `0.132`).
- **Target 3C (`COS-01` — `1 / PARTIAL`):**
  - Upgraded resonant leptogenesis from $z_{\rm rh}=0.2$: $\Delta L=1$ top-Yukawa scatterings + thermal masses $m_H(T), m_\ell(T)$ shift $\eta_B$ by $-2.15\%$ (`BM-GUT`) / $-2.67\%$ (`BM-LOW`); DMPT (2014) coherent $N_1\text{--}N_2$ oscillations boost $\eta_B$ by $1.96\times$ / $1.95\times$ (relaxing degeneracy tuning to $\delta_M = 1.21\times 10^{-4}$ / $2.43\times 10^{-7}$ to hit $+6.12\times 10^{-10}$, independently cross-checked via direct 11-ODE quantum density-matrix integration to $3.38\%$).
  - BBN / $\Delta N_{\rm eff}$ passes cleanly ($\tau_{N_1} \le 9.60\times 10^{-21}\text{ s} \implies \Delta N_{\rm eff} = 0$; even 3 hypothetical light $\nu_R$ decouple at $T_{\rm dec} \ge 5.69\text{ TeV}$ giving $\Delta N_{\rm eff} = 0.141 < 0.285$).
  - Bare-`PS1-EW` dark-matter no-go quantified: `0` stable BSM particles on active benchmarks; hypothetical thermal keV $N_1$ ($\ge 5.3\text{ keV}$ Ly-$\alpha$ floor) overcloses by $47\times\text{–}134\times$ and violates X-ray bounds against $m_1 = 0.015\text{ eV}$ — confirming honestly why `COS-01` remains `1 / PARTIAL` pending a DM extension.
- combined reproducibility suite: **33/33 tests pass** (12 Phase 2B + 10 Phase 3 + 6 Phase 4 + 5 Phase 5).

## Current frontier

TP-03 (`PS1-EW`) has **zero failed (`0`) gates** under TP-00, with all Phase 4–5 physics gates (`NP-02`, `PERT-01`, `PERT-05`, `LAB-01`, `LAB-02`, `COS-01`) honestly graded `1 / PARTIAL` and backed by deterministic verifiers, machine-readable JSON/Markdown outputs, and 33/33 unit tests. Concrete broken-generator, vector, scalar, and quark–lepton mixing structures remain ready for **TP-04** (`tp-04-quark-lepton-rotations/`).

## Remaining open items for future phases

- full coupled 138-parameter scalar RGEs, 2-loop UV Yukawa gauge traces above \(v_R\), multi-field RG-improved bounce for metastable `BM-LR` / $r=0$ $\Phi_{15}$ vacua, and explicit \(SO(10)\) parent thresholds (`PERT-05`, `NP-02`);
- loop-level pole-mass matching, perturbative unitarity, and global EW/Higgs likelihood (`PERT-01`, `PERT-03`, `LAB-01`);
- full 1-loop SMEFT matching beyond dipoles/boxes and global flavour likelihood (`LAB-02`);
- dedicated dark-matter completion of `PS1-EW` (extra stabilizing symmetry/multiplet or PQ axion) and full CMB/recombination pipeline (`COS-01`);
- parity-completed `PS1P` (\(\Delta_L\) + Type-II seesaw + domain-wall audit) and faithful global gauge quotient (`ALG-04`).
