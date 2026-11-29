# ANANKE v5: Dynamical Self-Transition Obstructions, Sharp Linear-Witness & Continuum $S^2$ Bounds, and Exact Arbitrary-Precision Interval Certification

This document presents **ANANKE v5**, building on [ananke_v4_multisymbol_ontology_gap.md](ananke_v4_multisymbol_ontology_gap.md) to attack and resolve all three major open targets from v4 with **zero rank-upper-bound assumptions** and **zero float64 rounding trust** in our exact-interval verifiers.

Every claim carries an explicit epistemic label:
- **PROVED**: A mathematical theorem with a complete, assumption-explicit proof.
- **CERTIFIED**: A deterministic machine-verified bound produced by a sound verifier (`Decimal` outward-rounded interval replay, Chernoff–KL binomial confidence bounds, or exact Weyl–Polar–Frobenius SVD + Hankel Matrix Hoeffding) with **zero rank-upper-bound assumption**.
- **NUMERICAL**: An empirical search or diagnostic estimate that does not constitute a lower-bound proof.
- **OPEN**: A sharp mathematical boundary that remains unresolved by a proved theorem.

---

## 0. Executive Summary of ANANKE v5 Breakthroughs

All numerical certificates below are reproduced verbatim in `results/certify_dynamical_and_exact_v5.json` by `experiments/certify_dynamical_and_exact_v5.py` and verified independently in **32–36 digit outward-rounded `Decimal` interval arithmetic** (`src/ananke/exact_interval_certificates.py`, built on `src/ananke/interval.py`):

1. **Target 2A — Theorem 5 (Dynamical Self-Transition Locking, PROVED & CERTIFIED) & Single-Qubit Breaking of the Unary $L + 1$ Wall:**
   - **Proved Dynamical Obstruction (Theorem 5):** For *any* arbitrary-rank $N$-state classical HMM $(p, \{M_a\}_{a \in \Sigma}, e)$ matching $[L, U]$, every hidden state $s \in \{1, \dots, N\}$ and every nonempty word $w \in \Sigma^+$ has a diagonal self-transition probability $\lambda_w := M_w(s, s) \in [0, 1]$ satisfying exact forward-backward locking inequalities:
     $$a_u \lambda_w \le a_{uw} \le 1 - a_u(1 - \lambda_w), \qquad \lambda_w q_v \le q_{wv} \le 1 - \lambda_w(1 - q_v).$$
     Combined with **global best-first LP-dual-certified Secant Branch-and-Bound**, Theorem 5 strictly beats static Theorem 2 by a full integer on a 2-symbol pure single qubit at $L = 5$ (**Static `LB >= 4` (`3.8929`) $\to$ Dynamical `LB >= 5` (`4.0822`)**, verified in exact 32-digit `Decimal` intervals with `0` unverified prune fallbacks).
   - **Upgraded Two-Symbol Pure Qubit ($\Sigma = \{x, z\}$, $C_{\mathrm{quantum}} = 2$, Hankel rank $= 4$):** Certifies **$C_{\mathrm{classical}} \ge 8$** at $L = 7$ (`1/UB = 7.1587`, matching $L+1=8$; up from v4's `LB >= 7`) and **$C_{\mathrm{classical}} \ge 9$** at $L = 8$ (`1/UB = 8.0966`, matching $L+1=9$; up from v4's `LB >= 8`), both verified in exact 32-digit `Decimal` intervals.
   - **Single Qubit ($d = 2$, $C_{\mathrm{quantum}} = 2$) Strictly Breaking $L + 1$ at Short Depth $L \le 6$:** On a verified 3-symbol single qubit $\Sigma = \{x, y, z\}$ ($U_x, U_y, U_z \in \mathrm{SU}(2)$, agreeing with exact Hilbert-space Born probabilities to $\le 3.33 \times 10^{-16}$):
     - **$L = 5$** (unary ceiling $L+1 = 6$, only `364` words): **`C_classical >= 7 > 6`** (`1/UB = 6.0487`, exact 32-digit `Decimal` verified in `125` leaves).
     - **$L = 6$** (unary ceiling $L+1 = 7$, `1,093` words): **`C_classical >= 9 > 7`** noiselessly (`1/UB = 8.0967`, exact 32-digit `Decimal` verified), **`C_classical >= 8 > 7`** up to $\varepsilon = 0.002$ (`1/UB = 7.8671`), and **`C_classical >= 8 > 7`** at **99% finite-shot Chernoff–KL confidence** (`30,000` shots/word, `1/UB = 7.5210`, exact 32-digit `Decimal` verified!).
   - **Proved Structural Barrier (Kochen–Specker Infinite-State Dynamical Realizability):** We prove why *no* $N$-independent dynamical inequality (such as $\ell_1$/TV/Dobrushin contraction alone) can ever exclude a single qubit: the Kochen–Specker model on $\Lambda = S^2$ with deterministic rotation transitions $M_a(\lambda) = R_a \lambda$ is an exact $N = \infty$ dynamical classical HMM for every single-qubit process across all words of all lengths.

2. **Target 2B — Sharp Single-Qubit Linear-Witness Constant (Theorem 1', PROVED) & Exact Continuum $S^2 / S^1$ Support-Envelope Ceilings (Theorem 2', PROVED & CERTIFIED):**
   - **Theorem 1' (Linear Witnesses):** An explicit $6 \times 6$ regular-hexagon equatorial single-qubit witness $W_{\mathrm{hex}}$ (realized by $R_z(\pi/3)$) achieves **exact ratio $\langle W_{\mathrm{hex}}, H_{\mathrm{hex}} \rangle / \gamma_+(W_{\mathrm{hex}}) = 6 / 2 = 3$** (proved by exact rational arithmetic + exhaustive binary enumeration, strictly beating v4's `2.292` and Fable 5.2's continuum `8/3 = 2.6667`). On equatorial rebits ($S^1$), the exact 2D Kochen–Specker integral proves $\mathcal{L}_{\mathrm{rebit}}(S^1) \le \pi \approx 3.14159$, narrowing the rebit constant to **$[3, \pi]$** and the full qubit constant to **$[3, 4]$** (with exact symmetry-reduced column-generation LP confirming `3.0000` on the $12\times 12$ cuboctahedron and $18$-gon, and `2.9814` on the $20 \times 20$ dodecahedron and $20 \times 32$ dodecahedron$\times$(ico+dodec)).
   - **Theorem 2' (Exact Continuum $S^2$ and $S^1$ Support-Envelope Theorem):** Using the **Schmidt–Lévy spherical isoperimetric inequality**, we prove that symmetric decreasing cap rearrangement $a \mapsto a^*$ preserves the exact continuous support envelope $\mathcal{A}(S^2)$ over *all* measurable functions $a : S^2 \to [0, 1]$ (eliminating the axisymmetry assumption left open in v4!). Combining an exact outward-rounded 36-digit `Decimal` feasible cap lower bound with exact convex Lagrangian dual upper bounds over a rigorous partition of support cutoffs in $[0, \pi/2]$ proves:
     - **$S^2$:** $\sup_{a \in \mathcal{A}(S^2)} \int_{S^2} a\, d\mu \in [0.08594537,\, 0.08984080]$, i.e. $1/\sup \in [11.130800,\, 11.635298] \implies$ **EXACT uniform-$S^2$ integer ceiling $= 12$** (both $\ge 12$ achievable in the continuum and $\le 12$ ceiling proved!).
     - **$S^1$:** $\sup_{a \in \mathcal{A}(S^1)} \int_{S^1} a\, d\mu \in [0.14723810,\, 0.15362641]$, i.e. $1/\sup \in [6.509298,\, 6.791720] \implies$ **EXACT uniform-$S^1$ integer ceiling $= 7$**!

3. **Target 2C — Exact Arbitrary-Precision `Decimal` Interval Verification Upgrade (PROVED & CERTIFIED):**
   - **Zero-Float64-Trust Proof-Tree Replay (`certify_support_envelope_lower_bound_exact_interval`):** Independently verifies partition completeness, exact `Decimal` hyperbola + dynamical propagation, and exact `Decimal` LP weak duality at every leaf without trusting any float64 bound or prune decision from the search phase.
   - **Exact Weyl–Polar–Frobenius Certified SVD Bound (`certify_singular_values_exact_interval`):** Replaces v4's heuristic `_svd_numerical_guard` in Theorem 4 with a 100% proved `Decimal` matrix-residual bound on $\|H - \hat{U}\hat{\Sigma}\hat{V}^T\|_F$, $\|\hat{U}^T\hat{U} - I\|_F$, and $\|\hat{V}^T\hat{V} - I\|_F$, upgrading Theorem 4's short-depth $d = 3, 4, 5$ qudit rank bounds ($N \ge 9, 16, 25$, noiseless and 99% finite-shot) to exact 32-digit `Decimal` interval certification with $\eta_{\mathrm{SVD}}^{\mathrm{cert}} \in [2.7 \times 10^{-14},\, 3.5 \times 10^{-13}]$.

---

## 1. Target 2A — Dynamical Self-Transition Locking (Theorem 5), Structural Barriers, & Breaking $L + 1$ on a Single Qubit

### 1.1 Structural Barrier: Kochen–Specker Infinite-State Dynamical Realizability (PROVED)

Before designing any dynamical classical obstruction on a single qubit, we establish a sharp necessary condition that rules out every $N$-independent dynamical relaxation:

**Proposition 5.0 (Kochen–Specker Infinite-State Dynamical Realizability, PROVED).**
Let $(r_0, \{R_a\}_{a \in \Sigma}, m_0)$ be *any* pure single-qubit prepare-transform-measure process ($r_0, m_0 \in S^2$, $R_a \in \mathrm{SO}(3)$ for every $a \in \Sigma$). Then $f(w) = \frac{1 + (R_w r_0) \cdot m_0}{2}$ admits an **exact** continuous-state ($N = \infty$) dynamical classical Markov realization on $\Lambda = S^2$:
- Initial probability density on $S^2$: $p_0(\lambda)\, d\Omega(\lambda) := \frac{1}{\pi}(r_0 \cdot \lambda)_+\, d\Omega(\lambda) \ge 0$, with $\int_{S^2} p_0(\lambda)\, d\Omega(\lambda) = 1$.
- Deterministic Markov transition kernels: $M_a(\lambda \to \lambda') := \delta(\lambda' - R_a \lambda)$ for every $a \in \Sigma$.
- Binary measurement effect: $e(\lambda) := \mathbf{1}[m_0 \cdot \lambda \ge 0] \in \{0, 1\}$.

*Proof.* Pushforward by the rotation $R_a \in \mathrm{SO}(3)$ preserves surface measure $d\Omega$ and inner products, so after any word $w = a_1 \cdots a_k \in \Sigma^*$ the state density is $p_w(\lambda) = \frac{1}{\pi}(r_0 \cdot R_w^{-1}\lambda)_+ = \frac{1}{\pi}((R_w r_0) \cdot \lambda)_+$. Integrating against $e(\lambda) = \mathbf{1}[m_0 \cdot \lambda \ge 0]$ yields $\frac{1 + (R_w r_0) \cdot m_0}{2} = f(w)$ identically for every word $w \in \Sigma^*$ of every length $L \le \infty$. $\square$

**Consequence (PROVED):** *No* $N$-independent dynamical inequality — in particular, no $\ell_1$/total-variation/Dobrushin contraction inequality $\|P_{ua} - P_{u'a}\|_1 \le \|P_u - P_{u'}\|_1$ or $f$-divergence Data Processing Inequality on its own — can ever exclude a single qubit! Any valid rank-unrestricted dynamical obstruction on a single qubit **must** explicitly couple the transition operators $M_a$ to the **finiteness / atomicity** of $N$ (forcing finite mass $a_u = P_{u, s} = \Omega(1/N)$ on individual hidden states).

### 1.2 Theorem 5 — Dynamical Self-Transition Locking & Transition-Coupled Support Envelope (PROVED)

Let $(p, \{M_a\}_{a \in \Sigma}, e)$ be **any** $N$-state classical HMM of arbitrary rank $\le N$ satisfying $L_{u, v} \le g(uv) \le U_{u, v}$ on an observed pattern $\mathcal{E} \subseteq \mathcal{P} \times \mathcal{S}$ (with $V_{u, v} := 1 - L_{u, v}$). Fix any hidden state $s \in \{1, \dots, N\}$, let $a_u := P_{u, s} \in [0, 1]$, $q_v := Q_{s, v} \in [0, 1]$, and for every nonempty transition word $w \in \Sigma^+$, let $\lambda_w := M_w(s, s) \in [0, 1]$ denote state $s$'s diagonal self-transition probability under the row-stochastic product matrix $M_w := \prod_{c \in w} M_c$.

**Theorem 5 (Dynamical Self-Transition Locking, PROVED).**
For every hidden state $s \in \{1, \dots, N\}$ and every nonempty word $w \in \Sigma^+$:
1. **Prefix self-transition locking:** For every prefix $u \in \mathcal{P}$ with $uw \in \mathcal{P}$,
   $$a_u \lambda_w \;\le\; a_{uw} \;\le\; a_u \lambda_w + (1 - a_u) \;=\; 1 - a_u(1 - \lambda_w).$$
2. **Suffix self-transition locking:** For every suffix $v \in \mathcal{S}$ with $wv \in \mathcal{S}$,
   $$\lambda_w q_v \;\le\; q_{wv} \;\le\; \lambda_w q_v + (1 - \lambda_w) \;=\; 1 - \lambda_w(1 - q_v).$$
3. **Eliminated self-transition envelope $\mathcal{A}_{\mathrm{dyn}}(U, V)$:** Defining $\mathcal{A}_{\mathrm{dyn}}(U, V) \subseteq \mathcal{A}(U, V)$ as the set of vectors $a \in [0, 1]^m$ for which there exist $q \in [0, 1]^n$ and $\{\lambda_w \in [0, 1]\}_{w \in \mathcal{T}}$ satisfying $a_u q_v \le U_{u,v}$, $a_u(1-q_v) \le V_{u,v}$, and (1)–(2) simultaneously, every $N$-state classical realization satisfies $P_{\cdot, s} \in \mathcal{A}_{\mathrm{dyn}}(U, V)$ for every $s \in \{1, \dots, N\}$. Hence for every probability weight vector $\mu \in \Delta_m$,
   $$C_{\mathrm{classical}}(f; \varepsilon, \mathcal{W}) \;\ge\; \left\lceil \frac{1}{\sup_{a \in \mathcal{A}_{\mathrm{dyn}}(U, V)} \langle \mu, a \rangle} \right\rceil.$$

*Proof.*
For (1), expand $a_{uw} = P_{uw, s} = \sum_{r=1}^N P_{u, r} M_w(r, s) = a_u \lambda_w + \sum_{r \ne s} P_{u, r} M_w(r, s)$. Since $P_{u, r} \ge 0$, $0 \le M_w(r, s) \le 1$, and $\sum_{r \ne s} P_{u, r} = 1 - a_u$, the remainder sum lies in $[0, 1 - a_u]$.
For (2), expand $q_{wv} = Q_{s, wv} = \sum_{r=1}^N M_w(s, r) Q_{r, v} = \lambda_w q_v + \sum_{r \ne s} M_w(s, r) Q_{r, v}$. Since $M_w(s, r) \ge 0$, $0 \le Q_{r, v} \le 1$, and $\sum_{r \ne s} M_w(s, r) = 1 - \lambda_w$, the remainder sum lies in $[0, 1 - \lambda_w]$.
Finally, since $\sum_{s=1}^N P_{u, s} = 1$ for every $u \in \mathcal{P}$, $1 = \sum_{s=1}^N \langle \mu, P_{\cdot, s} \rangle \le N \sup_{a \in \mathcal{A}_{\mathrm{dyn}}(U, V)} \langle \mu, a \rangle$. $\square$

**How Theorem 5 strengthens Branch-and-Bound (`src/ananke/dynamical_obstructions.py`):**
Inside any spatial box $[\ell, B]$ with induced suffix intervals $[\underline{q}_v, \overline{q}_v]$:
- Whenever $\ell_u + \ell_{uw} > 1$, (1) locks a strictly positive self-transition lower bound $\underline{\lambda}_w \ge 1 - (1 - \ell_{uw})/\ell_u > 0$, which propagates forward ($\ell_{u'w} \ge \underline{\lambda}_w \ell_{u'}$, $B_{u'} \le B_{u'w}/\underline{\lambda}_w$) and into the effect cube ($\underline{q}_{wv} \ge \underline{\lambda}_w \underline{q}_v$, $\overline{q}_{wv} \le 1 - \underline{\lambda}_w(1 - \overline{q}_v)$, etc.).
- Conversely, whenever $\overline{q}_{wv} < \underline{q}_v$ or $\overline{q}_v < \underline{q}_{wv}$ or $B_{uw} < \ell_u$, (1)–(2) certify an upper bound $\overline{\lambda}_w < 1$, which injects the valid linear dynamical cut $(1 - \overline{\lambda}_w) a_u + a_{uw} \le 1$ into the node LP!
- Whenever $\underline{\lambda}_w > \overline{\lambda}_w$, the box is proved **dynamically infeasible** and pruned.
- At every leaf box $[\ell, B]$, we solve the full pairwise box-scaled secant + dynamical LP and certify the leaf upper bound via **LP weak duality**: for *any* $y \ge 0$ and $r = \mu - C^T y$,
  $$\langle \mu, a \rangle \;\le\; y^T d + \sum_{i : r_i \ge 0} r_i B_i + \sum_{i : r_i < 0} r_i \ell_i,$$
  with **global best-first scheduling** across all $m$ symmetry sectors simultaneously.

*Note on structural scope:* When $a_u + a_{uw} \le 1$ for all $u$ (as in the continuous Kochen–Specker limit $a_u \to 0$), $\underline{\lambda}_w = 0$ is unforced; Theorem 5 bites precisely when finite-state atomicity forces $a_u + a_{uw} > 1$ (e.g., near rotation axes or at short depths $L = 5\text{--}8$).

### 1.3 Certified Results (`results/certify_dynamical_and_exact_v5.json`)

Every number in the three tables below is independently verified by our **32-digit exact `Decimal` interval verifier** (`verify_support_envelope_proof_tree_exact_interval`) with `unverified_prune_fallbacks = 0`!

#### A. Strict Dynamical-vs-Static Integer Jump on a Two-Symbol Pure Qubit ($L = 5$, Exact 32-Digit `Decimal` CERTIFIED)
Parameters: $\theta_x = 1.164526$, $\theta_z = 1.781875$, $r_0 = (0.836432, -0.506859, 0.208509)$, $m_0 = (-0.126605, -0.312931, 0.941300)$ (normalized), uniform weights over all 15 prefixes of length $\le 3$ ($|\mathcal{W}_5| = 63$ words):

| Verifier | Shift words | Certified $\overline{S}$ (32-digit `Decimal`) | Continuous LB $1/\overline{S}$ | **Exact-Decimal Certified LB** | Verified leaves / pruned |
|---|---|---:|---:|---:|---:|
| Static Theorem 2 (`use_dynamical=False`) | None | `0.25687959` | `3.8929` | $\ge 4$ (ties Hankel rank 4) | `188 / 0` |
| **Dynamical Theorem 5 (`use_dynamical=True`)** | `{x, z, xx, xz, zx, zz}` | **`0.24496345`** | **`4.0822`** | **$\ge 5$ (beats rank 4 & Static Thm 2!)** | `619 / 1` |

#### B. Upgraded Two-Symbol Pure Qubit ($\Sigma = \{x, z\}$, $C_{\mathrm{quantum}} = 2$, Exact 32-Digit `Decimal` CERTIFIED)
Parameters: $\theta_x = 1.0496059$, $\theta_z = 2.4866735$, $r_0 = (0.487165, -0.013737, -0.873202)$, $m_0 = (-0.856828, -0.364934, -0.364238)$:

| Depth $L$ | Unary wall $L+1$ | Unique words | Active prefixes | v4 Certified LB | **v5 Exact-Decimal Certified $1/\overline{S}$** | **v5 Certified LB** | Verified leaves / fallbacks |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 8 | 255 | 22 | $\ge 7$ (`6.9023`) | **`7.1587`** | **$\ge 8$** (ties $L+1$) | `1,156 / 0` |
| **8** | **9** | **511** | **22** | $\ge 8$ (`7.6803`) | **`8.0966`** | **$\ge 9$** (ties $L+1$) | `2,709 / 0` |

#### C. Breaking the Unary $L + 1$ Wall on a Single Qubit ($d = 2$, $C_{\mathrm{quantum}} = 2$): Three-Symbol Pure Qubit $\Sigma = \{x, y, z\}$ (Exact 32-Digit `Decimal` CERTIFIED)
Verified $d = 2$ Hilbert-space realization (`qubit_three_symbol_quantum_realization`, agreeing with exact 4D Bloch `LinearProcess` to $3.33 \times 10^{-16}$ across all 121 words of length $\le 4$):
Parameters: $\theta_x = 1.75914457$, $\theta_y = 2.29487795$, $\theta_z = 1.29453942$, $r_0 = (-0.040758, 0.524548, 0.850405)$, $m_0 = (-0.916216, -0.096813, 0.388812)$.

| Depth $L$ | Unary wall $L+1$ | Unique words | Prefix depth $k_p$ (active) | Mode / $\varepsilon$ | Certified $\overline{S}$ (32-digit) | $1/\overline{S}$ | **Exact-Decimal Certified LB** | Breaks $L+1$? |
|---:|---:|---:|---:|---|---:|---:|---:|:---:|
| **5** | **6** | **364** | 2 (13) | Noiseless ($\varepsilon = 0$) | `0.16532366` | **`6.0487`** | **$\ge 7$** | **YES ($7 > 6$)** |
| 5 | 6 | 364 | 2 (13) | Noiseless ($\varepsilon = 0.002$) | `0.16840304` | `5.9381` | $\ge 6$ | Ties $L+1$ |
| **6** | **7** | **1,093** | 2 (13) | Noiseless ($\varepsilon = 0$) | `0.14017411` | **`7.1340`** | **$\ge 8$** | **YES ($8 > 7$)** |
| **6** | **7** | **1,093** | **3 (22)** | **Noiseless ($\varepsilon = 0$)** | **`0.12350663`** | **`8.0967`** | **$\ge 9$** | **YES ($9 > 7$)** |
| **6** | **7** | **1,093** | **3 (22)** | **Noiseless ($\varepsilon = 0.002$)** | **`0.12711134`** | **`7.8671`** | **$\ge 8$** | **YES ($8 > 7$)** |
| **6** | **7** | **1,093** | **3 (22)** | **99% Finite-Shot (`30k`/w, 32.79M total)** | **`0.13296191`** | **`7.5210`** | **$\ge 8$** | **YES ($8 > 7$)** |
| **6** | **7** | **1,093** | **3 (22)** | **99% Finite-Shot (`100k`/w, 109.3M total)** | **`0.12875299`** | **`7.7668`** | **$\ge 8$** | **YES ($8 > 7$)** |

*(Disclosure: In the finite-shot runs, prefix weights $\mu \in \Delta_m$ are fixed a priori from the noiseless design model, never from shot data, so zero post-selection bias enters the simultaneous Chernoff–KL bounds; all 7 rows above have `unverified_prune_fallbacks = 0`.)*

**Hostile Soundness Verification (CERTIFIED):**
- Exact `Decimal` Theorem 5 verified on random $K$-state 2-symbol HMMs ($K = 2, 3, 4, 5$), random 3-symbol 3-state HMMs, deterministic $K$-state permutation automata ($K = 2, 3, 4, 5$), and a 4-state deterministic shift register with sink: **0 false exclusions** (`tests/test_dynamical_and_exact_v5.py`).
- 15-trial finite-shot Monte Carlo calibration ($\alpha = 0.01$, 5,000 shots/word) on a sharp 4-state deterministic permutation automaton (`results/certify_dynamical_and_exact_v5.json`): returned `LB = 3 <= 4` on **15/15 trials** (**0/15 false exclusions**).

*Honest Open Boundary:* On a strictly **2-symbol** ($\{x, z\}$) single qubit at depth $L \le 8$, v5 reaches `LB >= 9 = L + 1` at $L = 8$ (up from v4's `8`), while strictly exceeding $L + 1$ at $L \le 8$ on a **2-symbol** single qubit (as opposed to our 3-symbol single qubit which breaks $L + 1$ already at $L = 5$ and $L = 6$!) remains **OPEN**.

---

## 2. Target 2B — Sharp Single-Qubit Linear-Witness Bounds & Exact Continuum $S^2 / S^1$ Support-Envelope Ceilings

### 2.1 Theorem 1' — Exact 6×6 Hexagon Witness ($= 3$) & Sharp Rebit Ceiling ($\le \pi$) (PROVED)

Define the universal single-qubit and equatorial-rebit linear-witness constants:
$$\mathcal{L}_{\mathrm{qubit}} := \sup_{m, n,\, H_f \text{ (qubit)},\, W : \gamma_+(W) > 0} \frac{\langle W, H_f \rangle}{\gamma_+(W)}, \qquad \mathcal{L}_{\mathrm{rebit}} := \sup_{m, n,\, H_f \text{ (rebit } S^1\text{)},\, W : \gamma_+(W) > 0} \frac{\langle W, H_f \rangle}{\gamma_+(W)}.$$
ANANKE v4 bracketed $\mathcal{L}_{\mathrm{qubit}} \in [2.292, 4]$ (and $[8/3, 4]$ using continuum $W(r, e) = r \cdot e$). ANANKE v5 proves:

**Theorem 1' (Sharp Linear-Witness Brackets, PROVED).**
$$3 \;\le\; \mathcal{L}_{\mathrm{rebit}} \;\le\; \pi \approx 3.14159265, \qquad 3 \;\le\; \mathcal{L}_{\mathrm{qubit}} \;\le\; 4.$$

*Proof.*
1. **Lower bound $\ge 3$ (Exact $6 \times 6$ Regular Hexagon, PROVED):**
   Consider the 6 equatorial pure single-qubit states $r_k = (\cos(k\pi/3), \sin(k\pi/3), 0)$ ($k = 0, \dots, 5$), realized by $R_z(\pi/3)$ on $S^1 \subset S^2$, with exact rational Born-rule table $H_{\mathrm{hex}}(i, j) = \cos^2((i-j)\pi/6) \in \{1, \tfrac{3}{4}, \tfrac{1}{4}, 0\}$. Define the integer witness matrix $W_{\mathrm{hex}}$ (`hexagon_single_qubit_linear_witness`) by:
   $$W_{\mathrm{hex}}(i, j) := \begin{cases} 0 & d(i, j) = 0, \\ +1 & d(i, j) = 1, \\ -1 & d(i, j) = 2, \\ -M & d(i, j) = 3 \text{ (antipodal)}, \end{cases} \qquad (M \ge 3),$$
   where $d(i, j) = \min((i-j) \bmod 6, (j-i) \bmod 6)$.
   - Inner product: each of the 6 rows contributes $2 \cdot (1 \cdot \frac{3}{4}) + 2 \cdot (-1 \cdot \frac{1}{4}) + (-M) \cdot 0 = 1$, so $\langle W_{\mathrm{hex}}, H_{\mathrm{hex}} \rangle = 6$.
   - Exact binary maximum $\gamma_+(W_{\mathrm{hex}})$: for $a \in \{0, 1\}^6$, checking all non-empty cardinalities up to cyclic symmetry (and exhaustively verified over all $2^6 - 1 = 63$ binary vectors in exact integer arithmetic):
     - $|a| = 1$ ($\{0\}$): row sum $(0, 1, -1, -M, -1, 1) \implies$ sum of positives $= 2$.
     - $|a| = 2$: adjacent $\{0, 1\}$ gives $(1, 1, 0, -1-M, -1-M, 0) \to 2$; distance-2 $\{0, 2\}$ gives $(-1, 2, -1, 1-M, -1, 1-M) \to 2$; antipodal $\{0, 3\}$ gives $(-M, 0, 0, -M, 0, 0) \to 0$.
     - $|a| = 3$: consecutive $\{0, 1, 2\}$ gives $(0, 2, 0, -M, -2-M, -M) \to 2$; alternating $\{0, 2, 4\}$ gives $(-2, 2-M, -2, 2-M, -2, 2-M) \to 0$.
     - $|a| \ge 4$: every set contains an antipodal pair $\{i, i+3\}$, whose row sum is $\le 0$ everywhere, so adding remaining rows yields $\le 2$.
     Hence $\gamma_+(W_{\mathrm{hex}}) = 2$ exactly, giving $\langle W_{\mathrm{hex}}, H_{\mathrm{hex}} \rangle / \gamma_+(W_{\mathrm{hex}}) = 6/2 = 3$.
2. **Upper bound $\mathcal{L}_{\mathrm{rebit}} \le \pi$ (2D Kochen–Specker Integral, PROVED):**
   For any equatorial unit vectors $r, e \in S^1$ at relative angle $\theta \in [0, \pi]$, writing $u_\psi = (\cos\psi, \sin\psi)$,
   $$\int_0^{2\pi} \frac{d\psi}{2}\, (r \cdot u_\psi)_+\, \mathbf{1}[e \cdot u_\psi \ge 0] = \frac{1}{2} \int_{\theta - \pi/2}^{\pi/2} \cos(\psi - \theta)\, d\psi = \frac{1 + \cos\theta}{2} = \frac{1 + r \cdot e}{2}.$$
   By linearity over convex hulls (mixed equatorial states and binary POVM effects), every rebit table admits $H_f = \int_0^{2\pi} \frac{d\psi}{2} a_\psi b_\psi^T$ with $a_\psi \in [0, 1]^m, b_\psi \in [0, 1]^n$, so $\langle W, H_f \rangle \le \left(\int_0^{2\pi} \frac{d\psi}{2}\right) \gamma_+(W) = \pi\,\gamma_+(W)$.
3. **Upper bound $\mathcal{L}_{\mathrm{qubit}} \le 4$:** Proved in v4 Theorem 1 via 3D Kochen–Specker on $S^2$. $\square$

#### Exact Symmetry-Reduced Linear-Witness Audit (`results/certify_dynamical_and_exact_v5.json`)
By convexity of $\gamma_+$, for any $G$-invariant single-qubit block $H$, $\sup_W \langle W, H \rangle / \gamma_+(W)$ is attained on $G$-invariant witnesses (`exact_symmetry_reduced_linear_witness_supremum`, exact $2^m$ binary oracle):

| Single-qubit block | Shape | Exact $\sup_W \langle W, H \rangle / \gamma_+(W)$ | Converged? | Dual binary mass |
|---|---|---:|:---:|---:|
| $S^1$ 3-gon (trine) | $3 \times 3$ | `2.25000000` ($9/4$) | Yes | `2.2500` |
| $S^1$ 4-gon (square) | $4 \times 4$ | `2.00000000` | Yes | `2.0000` |
| $S^1$ 5-gon (pentagon) | $5 \times 5$ | `2.79508497` | Yes | `2.7951` |
| **$S^1$ 6-gon (hexagon)** | **$6 \times 6$** | **`3.00000000`** ($3$) | **Yes** | **`3.0000`** |
| $S^1$ 8-gon (octagon) | $8 \times 8$ | `2.82842712` ($2\sqrt{2}$) | Yes | `2.8284` |
| $S^1$ 10-gon | $10 \times 10$ | `2.85410197` | Yes | `2.8541` |
| $S^1$ 12-gon & 18-gon | $12 \times 12,\; 18 \times 18$ | **`3.00000000`** | Yes | `3.0000` |
| $S^2$ Icosahedron | $12 \times 12$ | `2.85410197` | Yes | `2.8541` |
| **$S^2$ Cuboctahedron** | **$12 \times 12$** | **`3.00000000`** | **Yes** | **`3.0000`** |
| $S^2$ Dodecahedron | $20 \times 20$ | `2.98142397` | Yes | `2.9814` |
| $S^2$ Dodecahedron $\times$ (Ico+Dodec) | $20 \times 32$ | `2.98142397` | Yes | `2.9814` |

*Open question (`OPEN`):* Every tested $S^1$ and $S^2$ block up to $20 \times 32$ attains exact mass $\le 3$ (attaining $3$ whenever containing an equatorial hexagon); whether $\mathcal{L}_{\mathrm{qubit}} = 3$ identically or lies in $(3, 4]$ remains **OPEN**.

---

### 2.2 Theorem 2' — Exact Continuum $S^2$ and $S^1$ Support-Envelope Ceilings (PROVED & EXACT-INTERVAL-CERTIFIED)

On the Bloch sphere $S^2$ (and rebit circle $S^1$), a measurable function $a : M \to [0, 1]$ belongs to the continuous support envelope $\mathcal{A}(M)$ iff for all $r_1, r_2 \in M$ with $a(r_1), a(r_2) > 0$ and all $e \in M$, $\frac{1 + r_1 \cdot e}{2 a(r_1)} + \frac{1 - r_2 \cdot e}{2 a(r_2)} \ge 1$.

**Lemma 2'.1 (Exact Geodesic Reduction, PROVED).**
For any $r_1, r_2 \in M$ ($M \in \{S^2, S^1\}$) and $a_1, a_2 \in (0, 1]$,
$$\inf_{e \in M} \left(\frac{1 + r_1 \cdot e}{2 a_1} + \frac{1 - r_2 \cdot e}{2 a_2}\right) \ge 1 \quad \Longleftrightarrow \quad (1 - a_1)(1 - a_2) \ge \sin^2\!\left(\frac{\gamma(r_1, r_2)}{2}\right),$$
where $\gamma(r_1, r_2) = \arccos(r_1 \cdot r_2) \in [0, \pi]$ is geodesic separation.

*Proof.* The infimum over $e \in M$ is $\frac{1}{2a_1} + \frac{1}{2a_2} - \frac{1}{2}\left\|\frac{r_1}{a_1} - \frac{r_2}{a_2}\right\|_2$, so the condition is $\frac{1}{a_1} + \frac{1}{a_2} - 2 \ge \left\|\frac{r_1}{a_1} - \frac{r_2}{a_2}\right\|_2$. Since $a_1, a_2 \in (0, 1]$, both sides are non-negative; squaring, cancelling $a_1^{-2} + a_2^{-2}$, and multiplying by $\frac{a_1 a_2}{4} > 0$ yields $1 - a_1 - a_2 + a_1 a_2 \ge \frac{1 - r_1 \cdot r_2}{2} = \sin^2(\gamma(r_1, r_2)/2)$. $\square$

**Lemma 2'.2 (Spherical Cap Symmetrization Preserves $\mathcal{A}(M)$, PROVED).**
For every measurable $a \in \mathcal{A}(M)$ ($M \in \{S^2, S^1\}$), its symmetric decreasing cap rearrangement $a^* : M \to [0, 1]$ (determined by $\mu(\{a^* > t\}) = \mu(\{a > t\})$ for all $t \in [0, 1]$) satisfies $a^* \in \mathcal{A}(M)$, $\int_M a^*\, d\mu = \int_M a\, d\mu$, and $a^*(\phi) = 0$ for all colatitudes $\phi \ge \pi/2$.

*Proof.* Take any thresholds $t_1, t_2 \in (0, 1)$ with positive-measure superlevel sets $E_{t_1} := \{a > t_1\}$, $E_{t_2} := \{a > t_2\}$. For every $r_1 \in E_{t_1}, r_2 \in E_{t_2}$, Lemma 2'.1 gives $\sin^2(\gamma(r_1, r_2)/2) < (1 - t_1)(1 - t_2)$, hence $\gamma(r_1, r_2) < \delta := 2\arcsin\sqrt{(1-t_1)(1-t_2)} \in (0, \pi)$. Equivalently, $\gamma(r_1, -r_2) = \pi - \gamma(r_1, r_2) > \pi - \delta$, so the open $(\pi - \delta)$-neighborhood $(E_{t_1})_{\pi - \delta}$ is disjoint from $-E_{t_2}$. Let $\phi(t) \in (0, \pi)$ be the cap half-angle of $E_t^* = B(\hat{n}, \phi(t))$. By the **Schmidt–Lévy Spherical Isoperimetric Inequality** (Lévy 1922; Schmidt 1943, valid on every sphere $S^k$, $k \ge 1$),
$$\mu\bigl(B(\hat{n}, \min(\pi, \phi(t_1) + \pi - \delta))\bigr) \le \mu\bigl((E_{t_1})_{\pi - \delta}\bigr) \le 1 - \mu(-E_{t_2}) = \mu\bigl(B(\hat{n}, \pi - \phi(t_2))\bigr).$$
Because $\mu(B(\hat{n}, u))$ is strictly increasing on $[0, \pi]$ and $\phi(t_2) > 0$, we obtain $\phi(t_1) + \phi(t_2) \le \delta$, i.e. $(1 - t_1)(1 - t_2) \ge \sin^2((\phi(t_1) + \phi(t_2))/2)$. For any $\phi_1, \phi_2$ with $a^*(\phi_1), a^*(\phi_2) > 0$, letting $t_1 \uparrow a^*(\phi_1)$ and $t_2 \uparrow a^*(\phi_2)$ yields $(1 - a^*(\phi_1))(1 - a^*(\phi_2)) \ge \sin^2((\phi_1 + \phi_2)/2)$. Finally, if $a^*(\pi/2) > 0$, setting $\phi_1 = \phi_2 = \pi/2$ forces $(1 - a^*(\pi/2))^2 \ge \sin^2(\pi/2) = 1$, a contradiction; by monotonicity, $a^*(\phi) = 0$ for all $\phi \ge \pi/2$. $\square$

**Theorem 2' (Exact Continuum $S^2$ and $S^1$ Support-Envelope Ceilings, PROVED & 36-Digit `Decimal` CERTIFIED).**
By Lemma 2'.2, $\sup_{a \in \mathcal{A}(M)} \int_M a\, d\mu$ equals the supremum over non-increasing radial caps $a(\phi)$ supported on $[0, \phi_{\max}] \subseteq [0, \pi/2]$. Using `certify_continuum_sphere_support_envelope` (`src/ananke/dynamical_obstructions.py`):
- **Lower bound:** Explicit 64-cell piecewise-constant cap verified at all $\binom{65}{2}$ cell upper-right corners in 36-digit outward-rounded `Decimal` interval arithmetic.
- **Global upper bound:** Partitioning $\phi_{\max} \in [0, \pi/2]$ into 53 exact rational cutoff bins $[\alpha_{r-1}, \alpha_r]$, discretizing $[0, \alpha_{r-1}]$ with $z_k = -\ln(1 - a(\phi_k))$ (plus monotonic strip $[\alpha_{r-1}, \alpha_r]$ bounded by $a(\alpha_{r-1})$), and evaluating the exact closed-form convex Lagrangian dual $\max_{z_k \ge 0}(w_k(1 - e^{-z_k}) - c_k z_k) = (w_k - c_k - c_k\ln(w_k/c_k))_+$ in 36-digit outward-rounded `Decimal` interval arithmetic (ZERO solver trust!).

| Manifold $M$ | Proved $\sup_{a \in \mathcal{A}(M)} \int_M a\, d\mu$ (36-digit `Decimal`) | Proved $1 / \sup$ enclosure | **Proved Exact Continuum Integer Ceiling** |
|---|---|---|---|
| **Bloch sphere $S^2$** | **`[0.08594537, 0.08984080]`** ($> \frac{1}{12}$, $< \frac{1}{11}$) | **`[11.130800, 11.635298]`** | **EXACT `12`** |
| **Rebit circle $S^1$** | **`[0.14723810, 0.15362641]`** ($> \frac{1}{7}$, $< \frac{1}{6}$) | **`[6.509298, 6.791720]`** | **EXACT `7`** |

This completely resolves the v4 open question: over **all** measurable functions $a : S^2 \to [0, 1]$ (with no axisymmetry assumption), uniform-weight single-state support envelopes achieve $N \ge 12$ in the continuum and can never certify $N \ge 13$.

---

## 3. Target 2C — Exact Arbitrary-Precision `Decimal` Interval Verification Upgrade (PROVED & CERTIFIED)

### 3.1 Zero-Float64-Trust Proof-Tree Verifier (`src/ananke/exact_interval_certificates.py`)

In v4, `certify_support_envelope_lower_bound` relied on IEEE-754 float64 directed rounding (`nextafter`). ANANKE v5 introduces a completely independent two-phase architecture:
1. **Untrusted Search Phase:** Global best-first LP-Secant + Theorem 5 B&B records a `SupportEnvelopeProofTree` (root symmetry sectors, split midpoints, and leaf LP dual multipliers $y \ge 0$).
2. **Trusted Exact `Decimal` Interval Verifier (`verify_support_envelope_proof_tree_exact_interval`):** Using *only* explicit `ROUND_FLOOR` / `ROUND_CEILING` `Decimal` contexts and `ananke.interval`:
   - Losslessly converts $(U, V, w)$ to `Decimal` (eliminating float64 weight overflow on $10^{308}$ and tiny-weight dropping).
   - Verifies exact partition completeness across all $m$ sectors and contiguous $\alpha$-bins from exact $0$ to exact $1$.
   - Re-derives all static hyperbola and Theorem 5 dynamical bounds from scratch in exact `Decimal`; if a node marked `"pruned"` is not strictly empty in exact `Decimal`, it is **never pruned** (falls back conservatively to its raw box upper bound).
   - Evaluates every leaf LP weak-duality bound in `ROUND_CEILING`, safely dropping any cut whose exact `Decimal` coefficients fail positivity.

### 3.2 Exact Weyl–Polar–Frobenius SVD Perturbation Theorem (Replacing `_svd_numerical_guard`, PROVED)

**Theorem 6 (Exact Weyl–Polar–Frobenius SVD Perturbation Bound, PROVED).**
Let $H \in \mathbb{R}^{m \times n}$ ($k = \min(m, n)$), and let $(\hat{U}, \hat{\Sigma}, \hat{V}^T)$ be *any* approximate thin SVD with $\hat{\sigma}_1 \ge \dots \ge \hat{\sigma}_k \ge 0$. Define the exact residuals $R := H - \hat{U}\hat{\Sigma}\hat{V}^T$, $E_U := \hat{U}^T\hat{U} - I_k$, $E_V := \hat{V}^T\hat{V} - I_k$, with $\delta_U := \|E_U\|_F < 1$ and $\delta_V := \|E_V\|_F < 1$. Then:
$$\max_{1 \le j \le k} \bigl|\sigma_j(H) - \hat{\sigma}_j\bigr| \;\le\; \|R\|_F + \hat{\sigma}_1 \!\left(\frac{\delta_U}{1 + \sqrt{1 - \delta_U}}\sqrt{1 + \delta_V} + \frac{\delta_V}{1 + \sqrt{1 - \delta_V}}\right) \;=:\; \eta_{\mathrm{SVD}}^{\mathrm{cert}}.$$

*Proof.* Since $\delta_U, \delta_V < 1$, $\hat{U}^T\hat{U}$ and $\hat{V}^T\hat{V}$ are strictly positive definite, so the polar factors $\tilde{U} := \hat{U}(\hat{U}^T\hat{U})^{-1/2}$ and $\tilde{V} := \hat{V}(\hat{V}^T\hat{V})^{-1/2}$ satisfy $\tilde{U}^T\tilde{U} = \tilde{V}^T\tilde{V} = I_k$. Hence $\tilde{H} := \tilde{U}\hat{\Sigma}\tilde{V}^T$ has exact singular values $\hat{\sigma}_1, \dots, \hat{\sigma}_k$. For any singular value $s$ of $\hat{U}$, $s^2 \in [1 - \delta_U, 1 + \delta_U]$, giving $|s - 1| = |s^2 - 1|/(s + 1) \le \delta_U / (1 + \sqrt{1 - \delta_U})$; thus $\|\hat{U} - \tilde{U}\|_2 \le \delta_U / (1 + \sqrt{1 - \delta_U})$, and identically for $\hat{V}$, while $\|\hat{V}\|_2 \le \sqrt{1 + \delta_V}$. By the telescoping identity $H - \tilde{H} = R + (\hat{U} - \tilde{U})\hat{\Sigma}\hat{V}^T + \tilde{U}\hat{\Sigma}(\hat{V} - \tilde{V})^T$, submultiplicativity, $\|R\|_2 \le \|R\|_F$, and Weyl's singular-value inequality, the bound follows. $\square$

Implemented in `certify_singular_values_exact_interval`, `certify_unconditional_hankel_rank_exact_interval_noiseless`, and `certify_unconditional_hankel_rank_exact_interval_finite_shot` — computing $\|R\|_F$, $\delta_U$, $\delta_V$, exact empirical-rate rounding error $\| \hat{H} - S/M \|_F$, and the exact `Decimal` Hankel Matrix Hoeffding radius purely in outward-rounded `Decimal` arithmetic:

| Quantum system ($C_{\mathrm{quantum}} = d$) | Depth $L$ ($L+1$) | Hankel shape | Noiseless Exact-Decimal LB ($\varepsilon$, $\eta_{\mathrm{SVD}}^{\mathrm{cert}}$) | 99% Finite-Shot Exact-Decimal LB (shots, $\eta_{\mathrm{SVD}}^{\mathrm{cert}}$) | Breaks $L+1$? |
|---|---:|---|---|---|:---:|
| **Qutrit ($d=3$, seed 5)** | 6 (7) | $15 \times 15$ | **$\ge 9$** ($\varepsilon = 0.01$, `3.88e-14`) | **$\ge 9$** (`63,500` shots, `2.69e-14`) | **YES ($9 > 7$)** |
| **Two-Qubit ($d=4$, seed 9)** | 8 (9) | $31 \times 31$ | **$\ge 16$** ($\varepsilon = 0.01$, `8.69e-14`) | **$\ge 16$** (`306,600` shots, `1.05e-13`) | **YES ($16 > 9$)** |
| **Ququint ($d=5$, seed 11)** | 10 (11) | $63 \times 63$ | **$\ge 25$** ($\varepsilon = 0.005$, `2.29e-13`) | **$\ge 25$** (`1,228,200` shots, `3.54e-13`) | **YES ($25 > 11$)** |

---

## 4. Honest Epistemic Scope Comparison (v2 vs. v3 vs. v4 vs. v5)

| Release | System & Word Set $\mathcal{W}$ | Structural assumption | Floating-point trust | Best Certified $C_{\mathrm{classical}}$ | Breaks unary $L+1$ on a single qubit ($d=2$)? |
|---|---|---|---|---|---|
| **v2** | 2-sym qubit $\{x,z\}^{\le 7}$ | Fixed rank $r = 4$ | Float64 SVD + `Decimal` Karpelevič | $N \ge 17\text{--}21$ (99%) | Conditional on $\operatorname{rank}(H) = 4$ |
| **v3** | Unary $\{a^k\}_{k \le L}$ | **None** | Float64 + `Decimal` B-spline | $N \ge 8\text{--}9$ ($L=320\text{--}4000$) | Impossible on unary ($N \le L+1$ proved) |
| **v4** | 2-sym qubit $\{x,z\}^{\le 8}$ / qudits | **None** | Float64 `nextafter` / heuristic SVD guard | Qubit: $N \ge 8$ ($L=8$); Qudits: $N \ge d^2$ | Qudits ($d \ge 3$): YES; Qubit ($d=2$): OPEN |
| **v5** | **3-sym qubit $\{x,y,z\}^{\le 6}$**, 2-sym qubit $\{x,z\}^{\le 8}$, qudits | **None (rank-unrestricted)** | **ZERO float64 trust (32–36 digit `Decimal` replay + exact Weyl–Polar SVD)** | **Single qubit ($d=2$): $N \ge 7$ at $L=5$ ($>6$), $N \ge 9$ at $L=6$ ($>7$, noiseless), $N \ge 8$ at $L=6$ ($>7$, 99% finite-shot!); 2-sym $N \ge 9$ at $L=8$** | **YES — on 3-symbol single qubit at $L=5, 6$!** (2-symbol $L \le 8$: reaches $9 = L+1$; $> L+1$ remains OPEN) |

---

## 5. Reproducibility & Verification

All ANANKE v5 code uses pure Python stdlib + NumPy/SciPy only:
- New v5 core modules (exported in `src/ananke/__init__.py`):
  - `src/ananke/dynamical_obstructions.py` (Theorem 5 dynamical self-transition locking, global best-first LP-Secant B&B, 3-symbol single qubit, Theorem 1' exact hexagon witness & symmetry-reduced LP, Theorem 2' exact continuum $S^2/S^1$ interval enclosures)
  - `src/ananke/exact_interval_certificates.py` (Target 2C exact `Decimal` proof-tree verifier and exact Weyl–Polar–Frobenius SVD + Theorem 4 exact-interval upgrade)
- New v5 unit & hostile soundness tests (**79 tests total**: 70 existing v0–v4 tests + 9 new v5 tests):
  - `tests/test_dynamical_and_exact_v5.py`
- Reproducible experiment script & JSON output:
  - `experiments/certify_dynamical_and_exact_v5.py` $\to$ `results/certify_dynamical_and_exact_v5.json`

To re-run the entire test suite and v5 experiment from `ananke-necessity-transformations/`:
```powershell
$env:PYTHONPATH = "src"
pytest -q
python experiments/certify_dynamical_and_exact_v5.py
```
