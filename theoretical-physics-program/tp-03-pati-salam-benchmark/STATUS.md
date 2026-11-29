# TP-03 status

**Author:** Angus Muffatti  
**Version:** 0.6.0  
**Status date:** 29 November 2026  
**Project state:** **ACTIVE — Phase 5 post-audit revision complete (0 fatal/failed gates; `NP-02`, `PERT-01`, `PERT-05`, `LAB-01`, `LAB-02`, and `COS-01` honestly graded `1 / PARTIAL` with projected 10-quartic UV RGEs & $f_R=0$ benchmark / $f_R=1.3$ counterexample, `r=0`-safe `BM-LR` witness, 188D CW ray diagnostic & valley $\Delta\lambda_H^{(1\ell)}$, tree $X_\mu$ + 1-loop LFV/$b\to s\gamma$ estimates, and $\Delta L=1$/thermal/DMPT Eq. 5.21 + 7-ODE check + $W_R$ width + BBN/DM audit; 34/34 unit tests pass)**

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

### Phase 5 — `PS1-EW` projected 10-quartic UV RGEs, 188D 1-loop CW diagnostics, LFV/quark estimates, and quantum leptogenesis / BBN / DM audit (post-audit soundness revision)

- **Target 3A (`NP-02`, `PERT-01`, `PERT-05` — `1 / PARTIAL`):**
  - Projected 10-quartic 1-loop Machacek–Vaughn UV RGE truncation $(\lambda_1, \lambda_{15}, \lambda_{1,15}, \lambda_{1\Delta}, \lambda_{15\Delta}, \lambda_\Delta, \kappa_4, \kappa_R, \rho_1, \rho_2)$: the 5-invariant $\Delta_R^4$ subsector closes under 1-loop scalar/gauge/$f_R^4$ loops ($\le 1.99\times 10^{-13}$), while directional $g_{2L}^2 g_{2R}^2$ bidoublet traces (`0.75` rank-1 vs `2.25` rank-2 $\Phi_1$, `±1.5` mixed $\Phi_1$–$\Phi_{15}$) are explicitly recorded as exiting the 10-quartic basis (full 131-quartic RGEs remain OPEN).
  - **$f_R=0$ zero-initial-quartic gauge benchmark (universal floor retracted):** Hits the $4\pi$ perturbativity cutoff below $M_{\rm Pl}$ for $v_R < 1.12\times 10^{12}\text{ GeV}$ (`BM-LOW`: Phase 4 $2.06\times 10^{10}$ / $f_R=0$ $5.54\times 10^{11}\text{ GeV}$; `BM-GUT`: $1.60\times 10^{14}$ / $1.90\times 10^{16}\text{ GeV}$). Not universal: explicit counterexample at $v_R = 1.10\times 10^{12}\text{ GeV}$ with $f_R=1.3$ reaches $M_{\rm Pl}$ with $\max|\lambda(M_{\rm Pl})| = 2.0414 < 4\pi$ (`sol.success = True`).
  - **Repaired `r=0`-safe `BM-LR` ($-2\sigma$) witness:** Uniform $\lambda_{\rm bi} = 0.001643, \lambda_{h\Delta} = 0.010, \lambda_\Delta = 0.030, \kappa_4 = 0.006, \kappa_R = 0.0045$ ($0.20\times$ heavy scalar mass-squareds) satisfies $c_{\min} = +0.00667 > 0$, **$V_{\min}(r=0) = -0.003972 > V_{\rm vac} = -0.004125$ across all 128 bare bidoublet modes**, no deeper minimum across 742 rays, and projected 10-quartic flow below $4\pi$ to $M_{\rm Pl}$ ($\max|\lambda| = 0.3048$). Full 138-parameter perturbativity and RG-flow stability remain OPEN.
  - **Bosonic 188D+21D + simplified-fermion CW ray diagnostic & valley $\Delta\lambda_H^{(1\ell)}$:** Direct general-point $H_{188}(\phi)$ matches Phase 3 vacuum to `7.81e-18` and random 188D finite differences to `7.20e-08`; all 6 rays positive at $10\,v_R$ (real-part $\ln|m^2|$ diagnostic, simplified fermions valid on vacuum/Higgs/radial rays). Valley matching along $r_{\rm tree}(x) = r_0 - (\lambda_{h\Delta}/(2\lambda_{\rm eff})) x$ at `BM-GUT` ($\mu = v_R$) gives $\Delta\lambda_H^{\rm valley}(v_R) = +0.02693$ (UV-minus-EFT light-scalar residual $+1.42\times 10^{-9}$) vs invalid fixed-$r$ $-0.01772$ (opposite sign). Earlier fixed-$r$ `2.93e8 GeV` crossing is **RETRACTED** ($\mu_S = 0.101\,v_R$ vs $\mu_V = 0.482\,v_R$ separate scalar and vector logs; Higgs $\delta Z_H^{(1\ell)}$ matching remains OPEN).
- **Target 3B (`LAB-02` — `1 / PARTIAL`):**
  - Tree-level $X_\mu$ rare decays with unitary $V_{L,R}^{d\ell}$ (`<= 1.11e-15`) and 1-loop QCD RG ($\eta_S = 2.53\text{–}3.55$): running aligned floor $M_X \ge 2244\text{ TeV}$ (tree $g_4=g_3$) / $2403\text{ TeV}$ (1-loop matched $g_4$) vs $2369\text{ TeV}$ frozen and Valencia–Willenbrock (1994) $\sim 1400\text{ TeV}$; `BM-LOW` ($M_X = 5738\text{ TeV}$) passes chirality-paired $K_L\to\mu e$ ($1.37\times 10^{-13} < 4.7\times 10^{-12}$), leading scalar Dalitz $K^+\to\pi^+\mu^+ e^-$ ($8.72\times 10^{-17} < 1.3\times 10^{-11}$), and axial-corrected $B_s\to\mu e$ ($1.03\times 10^{-22} < 5.4\times 10^{-9}$).
  - 1-loop coherent $\mu\to e\gamma$ (smooth $G_\gamma(1)=1/8$, HKZ $1/(32\pi^2 M_a^2)$, leading chiral $X_\mu$: $7.99\times 10^{-25} < 1.5\times 10^{-13}$ MEG+MEG II), $\mu\to 3e$ (dipole + tree $\Delta_R^{--}$ + coherent complex-sum 6-scalar exchange: $4.70\times 10^{-21} < 1.0\times 10^{-12}$), rephasing-invariant KKO $\mu\text{--}e$ conversion in Au/Ti including strange scalar overlap $S^{(s)}$ ($1.43\times 10^{-24} / 1.91\times 10^{-24} < 7.0\times 10^{-13} / 4.3\times 10^{-12}$), and leading 1-loop $b\to s\gamma$ $W_L$–$W_R$ mixing + pure-$W_R$ estimate ($|\Delta C_7^{\rm eff}(m_b)| \le 6.53\times 10^{-9} \ll 0.05$; manifest-LRSM $\xi_{LR}=4\times 10^{-3}$ check `0.132`).
- **Target 3C (`COS-01` — `1 / PARTIAL`):**
  - Upgraded resonant leptogenesis from $z_{\rm rh}=0.2$ with corrected Giudice prefactor $3 y_t^2 / (32\pi^2)$ + thermal masses ($-0.68\%$ at `BM-GUT`, $-0.83\%$ Yukawa-only diagnostic at `BM-LOW`) and DMPT (arXiv:1404.1003, Eq. 5.21) coherent oscillations ($\sim 1.99\times$ boost, refit $\delta_M = 1.23\times 10^{-4}$ at `BM-GUT`), independently verified via direct 7-ODE Majorana density-matrix integration with nonzero $\operatorname{Im}(H_{12}^2)$ to $0.0028\%$ on the actual `BM-GUT` Yukawa/spectator structure (reproducing the `2.00x` boost).
  - Explicit 3-body $W_R$ decay width $\Gamma(N_1\to\ell_R q\bar{q}')$: subdominant at `BM-GUT` ($3.75\times 10^{-3}\Gamma_Y$, $0.094 H$), but dominates at `BM-LOW` ($1.21\times 10^{-5}\text{ GeV} = 9.0\times \Gamma_Y = 215\times H$), so `BM-LOW` is flagged as a Yukawa-only kinetic diagnostic until full $W_R$ gauge transport is included.
  - BBN / $\Delta N_{\rm eff}$ passes ($\tau_{N_1} \le 1.25\times 10^{-23}\text{ s} \implies \Delta N_{\rm eff} = 0$; charged-current $W_R$ decoupling estimate $T_{\rm dec} \ge 5.69\text{ TeV}$ gives $\Delta N_{\rm eff} = 0.141 < 0.285$ even for 3 light $\nu_R$). Bare `PS1-EW` has `0` stable BSM DM candidates on active benchmarks; conditional on thermal equilibration, thermal-relic Ly-$\alpha$ mapping ($\ge 5.3\text{ keV}$), and the $m_1 = 0.015\text{ eV}$ seesaw fit, a keV $N_1$ overcloses by $47\times\text{–}134\times$ and conflicts with X-ray bounds (Majorana width $1024\pi^4$).
- combined reproducibility suite: **34/34 tests pass** (12 Phase 2B + 10 Phase 3 + 6 Phase 4 + 6 Phase 5 including Codex audit regression tests).

## Current frontier

TP-03 (`PS1-EW`) has **zero failed (`0`) gates** under TP-00, with all Phase 4–5 physics gates (`NP-02`, `PERT-01`, `PERT-05`, `LAB-01`, `LAB-02`, `COS-01`) honestly graded `1 / PARTIAL` and backed by deterministic verifiers, machine-readable JSON/Markdown outputs, and 34/34 unit tests. Concrete broken-generator, vector, scalar, and quark–lepton mixing structures remain ready for **TP-04** (`tp-04-quark-lepton-rotations/`).

## Remaining open items for future phases

- full coupled 138-parameter scalar RGEs, 2-loop UV Yukawa gauge traces above \(v_R\), 1-loop Higgs wave-function matching (\(\delta Z_H\)), multi-field RG-improved bounce for metastable central-`BM-LR`, and explicit \(SO(10)\) parent thresholds (`PERT-05`, `NP-02`, `PERT-01`);
- loop-level pole-mass matching, perturbative unitarity, and global EW/Higgs likelihood (`PERT-01`, `PERT-03`, `LAB-01`);
- full 1-loop SMEFT matching beyond leading dipole/box estimates and global flavour likelihood (`LAB-02`);
- full \(W_R/Z_R\) gauge-transport leptogenesis at `BM-LOW`, high-\(T\) \(H\to N\ell\) / \(\Delta L=2\) RIS terms, a dedicated dark-matter completion of `PS1-EW`, and full CMB/recombination pipeline (`COS-01`);
- parity-completed `PS1P` (\(\Delta_L\) + Type-II seesaw + domain-wall audit) and faithful global gauge quotient (`ALG-04`).
