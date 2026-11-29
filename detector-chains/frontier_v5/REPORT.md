# Frontier v5: $\kappa_4 \ge 1.292151$ & Unified Cleaned-Helper Binary-Tree Ladder, Subclass Proofs Beating $\kappa_3 < 2$, Certified $0 \notin \mathrm{conv}(R_n)$ up to $1 + \ln 2$, and the Two-Sided Potential $\Psi_*$

**Date:** 29 November 2026  
**Scope:** Builds strictly inside the isolated subdirectory `detector-chains/frontier_v5/` on top of the audited `frontier_v4/` baseline (`c9dca39`), without modifying any existing committed files. Every theorem, obstruction, and certificate carries strict epistemic labels (`PROVED`, `EXACT-RATIONAL`, `MILP-VERIFIED`, `OBSTRUCTION`, `NUMERICAL`, `OPEN`) and standalone runnable exact `fractions.Fraction` / HiGHS MILP verifiers (with ALL off-support assignments allowed and strict `status == 2` / `status == 0` checks) in [`code/`](code/).

---

## 1. Executive Summary

Recall that for a fractional assignment $x \in [0, 1]^{m \times n}$ ($\sum_{i=1}^m x_{ij} = 1$) and machine-dependent weights $d \in (0, D]^{m \times n}$ (normalized to $D = 1$, non-negative for upper bounds),
$$
\Delta_i(t) = \sum_{j=1}^t d_{ij}(x_{ij} - y_{ij}), \qquad
\kappa_m = \sup_{m\text{-row instances}} \min_y \max_{i, t} \frac{|\Delta_i(t)|}{D}, \qquad
\kappa = \sup_{m \ge 1} \kappa_m,
$$
where $y \in \{0, 1\}^{m \times n}$ ($\sum_{i=1}^m y_{ij} = 1$) allows arbitrary **off-support** assignments.

| Frontier Target | Prior Best (`frontier_v4`) | This Work (`frontier_v5`, Post-Audit) | Epistemic Status & Verifier |
|---|---|---|---|
| **Target 1B:** Even-$m$ / Small-$m$ Ladder | $\kappa_3 \ge 1.221604$, $\kappa_4 \ge 1.266249$, $\kappa_5 \ge 1.323562$, $\kappa_7 \ge 1.379893$, $\kappa_8 \ge 1.412195$ | **Generalized Modulo-1 Cleanup** lifted from $c < 3/2$ to ALL $c \in (1, 2)$ (Lemma 1; $c \ge 3/2$ branch is a general tool for larger-$m$ rungs). **Reusable Cleaned-Helper Binary-Tree Ladder** lifts **BOTH even-$m$ AND odd-$m$** simultaneously with explicit equations & exact-`Fraction` certificates: **$\kappa_4 \ge \mathbf{1.29215072}$** ($+0.02590$!), **$\kappa_5 \ge \mathbf{1.32906467}$**, **$\kappa_7 \ge \mathbf{1.38368100}$**, **$\kappa_8 \ge \mathbf{1.41339319}$**! Plus scoped **Remark 3** checking single-column modulo-$d_A$ cleanup $\le 1 - c$ and unit-weight 3-way split $x_2 = 0$ (general $m = 3$ ceiling remains `OPEN`). | **PROVED** (Lemma 1, Theorems 1–2) + **EXACT-RATIONAL** (`kappa_4 > 1.270..1.288`, `kappa_5 > 1.325, 1.326`, `kappa_7 > 1.381`, `kappa_8 > 1.4125`, [`verify_target_1b_even_m_and_small_m_ladder.py`](code/verify_target_1b_even_m_and_small_m_ladder.py)) + per-block MILP check (`m = 4` constituent kill blocks at $1.270$, [`verify_milp_v5.py`](code/verify_milp_v5.py)) |
| **Target 1A:** Beating $\kappa_3 < 2$ & Certified $0 \notin \mathrm{conv}(R_n)$ above $1 + W(1)$ | General $\kappa_3 < 2$ `OPEN`; $0 \notin \mathrm{conv}(R_n)$ certified with $R_n \neq \emptyset$ only up to $1 + W(1) \approx 1.567143$ ($m = 3$) | General $\kappa_3 < 2$ remains **`OPEN`**, BUT **two natural subclasses are PROVED strictly $< 2$**: (i) **Rank-1 weights** ($d_{ij} = d_i w_j$): **$\kappa_3^{\mathrm{rank\text{-}1}} \le 1$ ONLINE** (zero lookahead!); (ii) **1-Varying-Row / Constant-Weight-Pair** ($d_{0j} \in [0, 1]$ arbitrary, $d_{1j} \equiv d_1, d_{2j} \equiv d_2$): **$\kappa_3^{\mathrm{1\text{-}var}} \le \frac{3}{2} < 2$** via $\kappa_2 = 1$ + Totally-Unimodular Difference-Constraint Rounding — strictly separating single-BFS failure (which ALREADY fails at $c < 2$ on this subclass!) from $\kappa_3 \le 3/2$. AND **closes the $R_n \neq \emptyset$ certification gap of `frontier_v4` Theorem 4(2) all the way up to $1 + \ln 2 \approx 1.693147$** via the **$-1$-Shifted Inductive Survival Construction** (strictly above $1 + W(1)$ starting at $m = 5$ up to $1.6043$ and $m = 9$ up to $1.6378$, with full end-to-end 9-row surviving schedule simulated!). | **PROVED** (Theorems 4–6) + **EXACT-RATIONAL** (`m = 5` at $1.580, 1.595$; `m = 9` at $1.615$, [`verify_target_1a_subclasses_and_hull.py`](code/verify_target_1a_subclasses_and_hull.py)) + **MILP-VERIFIED** (`m = 5` at $1.580$, [`verify_milp_v5.py`](code/verify_milp_v5.py)) |
| **Target 1C:** Two-Sided Potential $\Psi_*$, $L = \emptyset$ Closure & Boundary Counterexamples at $1 + \ln 2$ | One-sided $\Phi_*$ closed single-path & disjoint splits with $|L| \ge 1$; $L = \emptyset$ / $-c$ AND non-disjoint $\ge 3$-row splits `OPEN` | **Closes $L = \emptyset$ and disjoint-subtree $-c$ splits** via the **Two-Sided Symmetric Potential $\Psi_*(a) := \Phi_*(|a|)$** (Theorem 7: proves $|L| \ge q - 1 \ge 1$ ALWAYS, closes all two-sided `PP2`, all $+c$-side $q \ge 2$ & $-c$-side $q = 2$ non-fresh forced chains, and ALL disjoint $q$-way splits INCLUDING negative-row reuse $r \in I_r$ and Case B2 $-c$-blocked rows!). **Exact Boundary Scope (Post-Audit):** Documents explicit counterexamples showing $\Psi_*$ is **broken** by (a) $-c$-side forced columns with $q \ge 3$ (`(-1.11, 0, 0, 0)` $\to \min S = 1.1986 > 1$) and (b) assigned rows of symmetric splits (`q = 4, a = -0.40` $\to S = 1.1996 > 1$ with $-c$-explosive pair; `q = 5, a = 0` $\to S = 1.0497 > 1$), while Theorem 8 proves nonnegative $a \ge 0$ non-assigned rows stay $< c - 1$ for all $q \ge 4$ via $(4/3)^4 > e$ and establishes the 3-row safe cube $[-(c-3/2), c-3/2]^3$ for `1-var` continuations. Whether these $\Psi_*$-breaking configurations yield a real kill above $1 + \ln 2$ remains **`OPEN`**. | **PROVED OBSTRUCTIONS** (Theorems 7–8, scoped) + **EXACT-RATIONAL & COUNTEREXAMPLES** ([`verify_target_1c_two_sided_psi_and_q_splits.py`](code/verify_target_1c_two_sided_psi_and_q_splits.py)) + **MILP-VERIFIED** (escapes for $a \in \{0.45, 0.49, 0.51\}$ vs kill for $(0.65, 0.65, 0.65, 0)$, [`verify_milp_v5.py`](code/verify_milp_v5.py)) |

---

## 2. Target 1B — $\kappa_4 \ge 1.292151$, Unified Cleaned-Helper Binary-Tree Ladder, and the $m = 3$ Structural Ceiling

### 2.1 Lemma 1 (`PROVED`): Generalized Modulo-1 Helper Cleanup for ALL $c \in (1, 2)$

In `frontier_v4` Lemma 2, modulo-$1$ cleanup was restricted to $c \in (1, 3/2)$ because it required the residue $\delta \in (c - 1, 2 - c)$ so that $[-c, c]$ contained only $2$ residues $\{\delta - 1, \delta\}$. We lift this restriction to the **entire** interval $c \in (1, 2)$:

**Lemma 1.** *Fix **any** $c \in (1, 2)$ and suppose row $A$ satisfies $\Delta_A \equiv C_A \pmod 1$ (up to $\pm \varepsilon_\eta$ with $\varepsilon_\eta = O(n\eta)$) on every legal schedule in $[-c, c]^m$. Appending at most one shift column $Z_{\mathrm{shift}}$ on $\{H, A\}$ with weights $(\eta, 1)$ (and weight $\eta$ on every row outside $\{H, A\}$) followed by one cleanup column $Z_1$ on $\{H, A\}$ with weights $(\eta, 1)$ (and weight $\eta$ outside $\{H, A\}$) guarantees on **every** surviving schedule (including off-support assignments):*
$$
\Delta_A^{\mathrm{after}} \;\ge\; 1 - c - \varepsilon_{\mathrm{clean}} - O(n\eta),
$$
*while preserving $\Delta_A^{\mathrm{after}} \equiv C_A' \pmod 1$ for unlimited subsequent reuse!* *(Note: the $c \in [3/2, 2)$ branch is proved as a general cleanup lemma for future larger-$m$ rungs; all concrete $m = 4..8$ rungs in Theorems 1–2 lie below $1.42 < 3/2$ and use the $c < 3/2$ branch.)*

*Proof.* For $c \in (1, 3/2)$, apply `frontier_v4` Lemma 2 ($\delta \in (c - 1 + \gamma, 2 - c - \gamma)$). For **$c \in [3/2, 2)$**, shift $C_A$ to $\delta = 0 \pmod 1$. Because $c < 2$, the **only** integers in $[-c, c]$ are $\{-1, 0, +1\}$ (3 residues). Set $x_H = x_c := c - 1 + \varepsilon_{\mathrm{clean}} \in [1/2, 1)$ and $x_A = 1 - x_c$ on $Z_1$:
- From $A = -1$: $Z_1 \to A$ lands at $-1 - x_c = -c - \varepsilon_{\mathrm{clean}} < -c$ (**illegal!**); $Z_1 \not\to A$ (including off-support) lands at $-1 + (1 - x_c) = 1 - c - \varepsilon_{\mathrm{clean}}$.
- From $A = 0$: $Z_1 \to A$ lands at $-x_c = 1 - c - \varepsilon_{\mathrm{clean}}$; $Z_1 \not\to A$ lands at $2 - c - \varepsilon_{\mathrm{clean}} > 1 - c - \varepsilon_{\mathrm{clean}}$.
- From $A = +1$: $Z_1 \to A$ lands at $2 - c - \varepsilon_{\mathrm{clean}} > 1 - c - \varepsilon_{\mathrm{clean}}$; $Z_1 \not\to A$ lands at $3 - c - \varepsilon_{\mathrm{clean}}$ (which is $\le c$ for $c \ge 3/2$, hence legal, and strictly above $1 - c - \varepsilon_{\mathrm{clean}}$).

Since $d_A = 1$ on $Z_{\mathrm{shift}}$ and $Z_1$, the congruence $\Delta_A \equiv \text{const} \pmod 1$ is preserved verbatim on all surviving schedules! $\square$

### 2.2 Theorem 1 (`PROVED` + `EXACT-RATIONAL`): $\kappa_4 \ge 1.2921507169$

Why did `frontier_v2` stall at $\kappa_4 \ge 1.26624861$ ($e^{-(c-1)} - (c-1) = 1/2$)? Because Block 1 consumed two rows $\{A_1, H_1\}$ permanently and left only a single final `PP2` on $\{B, R_0\}$. Using **Weight-1-Preserving `w1_pp1` + Reusable Modulo-1 Cleanup $Z_1, Z_2$** on a **single shared helper $A$**, we achieve TWO strictly stronger constructions on $m = 4$:
1. **Linear Reusable-Helper Transfer ($c_4^{\mathrm{reuse}} \approx 1.2896761070$):** Root of $3c - 2 = e^{-(c-1)} + 2 e^{2-2c}$, running two transfer blocks into $B$ sharing helper $A$ ($p_1 < 1 - c + e^{-(c-1)}$, $p_2 < 1 - c + e^{2-2c}$) plus final `PP2` on $\{B, A\}$.
2. **Cleaned-Helper 1-Level Split (`Split1L + cleanA`, $c_4^{\mathrm{v5}} \approx \mathbf{1.2921507169}$):** Strictly beats linear reuse by inserting a 1-level forced chain + binary split on $\{R_2, R_3\}$ while reusing $A$ across **three** sequential kills!

**Theorem 1.** *Let $c_4^{\mathrm{v5}} \approx \mathbf{1.2921507169}$ be the unique real root of*
$$
2c - 1 - e^{-(c - 1)} \;=\; \exp\!\bigl(2 e^{2 - 2c} - c\bigr).
$$
*Then $\kappa_4 \ge c_4^{\mathrm{v5}}$ (improving on `frontier_v2`'s $1.2662486082$ by **$+0.02590211$**).*

*Proof.* Work on four rows $\{R_1, R_2, R_3, A\}$ at any budget $c \in (1, c_4^{\mathrm{v5}})$:
1. **Initial Split $K_0$ on $\{R_1, R_2\}$:** weights $(1, 1, \eta, \eta)$, splits $(t_1, 1 - t_1)$. On $K_0 \not\to R_1$ (including off-support $K_0 \to R_3, A$), $R_1 = t_1$ and $A \ge -\eta$. On $K_0 \to R_1$, $R_2 = 1 - t_1$, $R_3 = 0$, $A = 0$.
2. **Block 1 (`w1_pp1` on $\{R_1, A\}$ + cleanup $Z_1$ on $A$):** Whenever $t_1 > c - e^{-(c-1)}$, `w1_pp1` kills ALL three branches $K_0 \not\to R_1$! On the unique surviving branch ($K_0 \to R_1$), Lemma 1 guarantees **$A \ge 1 - c - \varepsilon_{\mathrm{clean}} - O(n\eta)$** and preserves $A \equiv \text{const} \pmod 1$, while $R_2 = 1 - t_1 - O(n\eta)$ and $R_3 = -O(n\eta)$ remain untouched.
3. **1-Level Forced Chain $R_2 \to R_3$:** Since $1 - t_1 > c - 1$ (at $c = c_4^{\mathrm{v5}}$, $1 - t_1 \approx 0.4545 > 0.2922 = c - 1$), a geometric chain of depth $k$ forces all assignments to $R_2$, draining $R_2$ to $c - 1$ and lifting $R_3$ to $-\ln(c - (1 - t_1)) = -\ln(c + t_1 - 1)$, touching $A$ only with weight $\eta$.
4. **Split $K_1$ on $\{R_2, R_3\}$:** weights $(\eta, 1, 1, \eta)$, splits $(s, 1 - s)$. On $K_1 \not\to R_2$ (including off-support $K_1 \to R_1, A$), $R_2 = (c - 1) + s$ and $A \ge 1 - c - \varepsilon_{\mathrm{clean}} - O(n\eta)$. On $K_1 \to R_2$, $R_3 = -\ln(c + t_1 - 1) + (1 - s)$ and $A$ is still $\equiv \text{const} \pmod 1$.
5. **Block 2 (Reused `w1_pp1` on $\{R_2, A\}$ + cleanup $Z_2$ on $A$):** Whenever $(c - 1) + s > c - e^{2-2c} \iff s > 1 - e^{2-2c}$, `w1_pp1` kills ALL three branches $K_1 \not\to R_2$, and Lemma 1 **re-cleans $A \ge 1 - c - \varepsilon_{\mathrm{clean}} - O(n\eta)$** on the sole surviving branch ($K_0 \to R_1, K_1 \to R_2$)!
6. **Block 3 (Final `PP2` on $\{R_3, A\}$):** Kills ($K_0 \to R_1, K_1 \to R_2$) whenever $-\ln(c + t_1 - 1) + (1 - s) > c - e^{2-2c}$.

Letting $t_1 \downarrow c - e^{-(c-1)}$ and $s \downarrow 1 - e^{2-2c}$, an admissible pair $(t_1, s)$ exists iff $-\ln(2c - 1 - e^{-(c-1)}) + e^{2-2c} > c - e^{2-2c} \iff 2c - 1 - e^{-(c-1)} < \exp(2 e^{2-2c} - c)$, i.e., $c < c_4^{\mathrm{v5}} \approx 1.2921507169$. $\square$

### 2.3 Theorem 2 (`PROVED` + `EXACT-RATIONAL`): Unified Cleaned-Helper Binary-Tree Ladder ($m = 4, 5, 7, 8$)

Combining `Split1L` binary-tree branching with reusable cleaned helpers $A$ lifts BOTH even-$m$ (`frontier_v2`) and odd-$m$ (`frontier_v4`) bounds simultaneously with explicit analytic equations and exact-`Fraction` certificates:

| $m$ | Prior Best (`v2`/`v4`) | New `frontier_v5` Bound | Gain | Exact Analytic Equation & Verified Architecture |
|---:|---:|---:|---:|---|
| $3$ | $1.22160357$ | $1.22160357$ | $0$ | $2c - 1 = e^{-(c-1)} + e^{2-2c}$ (`frontier_v4`) |
| **$4$** | $1.26624861$ | **$1.29215072$** | **$+0.025902$** | $2c - 1 - e^{-(c-1)} = \exp(2 e^{2-2c} - c)$ (`K_0 + w1_pp1 + Z_1 + Split1L(w1_pp1+Z_2, PP2)`) |
| **$5$** | $1.32356155$ | **$1.32906467$** | **$+0.005503$** | $2c - 1 = \exp(e^{-(c-1)} + e^{2-2c} - c) + \exp(2 e^{2-2c} - c)$ (`K_0` into two `Split1L` subtrees sharing $A$ across 4 kills!) |
| **$7$** | $1.37989275$ | **$1.38368100$** | **$+0.003788$** | $2c - 1 = \exp(e^{-(c-1)} + e^{2-2c} - c) + \exp(2 e^{-(c-1)} - c)$ (`K_0` into cleaned `Split1L` + fresh `Split1L`) |
| **$8$** | $1.41219508$ | **$1.41339319$** | **$+0.001198$** | $2c - 1 = 2 \exp(2 e^{-(c-1)} - c)$ (pure depth-2 binary tree — zero cleanup needed!) |

**Exact Rational (`fractions.Fraction`) Certificates** ([`verify_target_1b_even_m_and_small_m_ladder.py`](code/verify_target_1b_even_m_and_small_m_ladder.py), ALL off-support assignments explicitly verified):
- **$m = 4$:** certified $\kappa_4 > \mathbf{1.270}$ ($n = 2{,}249$), $\mathbf{1.280}$ ($n = 6{,}588$), $\mathbf{1.285}$ ($n = 17{,}256$), and **$\kappa_4 > 1.288$** ($n = 47{,}020$).
- **$m = 5$:** certified $\kappa_5 > \mathbf{1.325}$ ($n = 54{,}183$) and **$\kappa_5 > 1.326$** ($n = 106{,}539$) — beating `frontier_v4`'s asymptotic $1.323562$!
- **$m = 7$:** certified **$\kappa_7 > 1.381$** ($n = 213{,}384$) — beating `frontier_v4`'s asymptotic $1.379893$!
- **$m = 8$:** certified **$\kappa_8 > 1.4125$** ($n = 55{,}149$) — beating `frontier_v2`'s asymptotic $1.412195$!

**Per-Block HiGHS MILP Sanity Check** ([`verify_milp_v5.py`](code/verify_milp_v5.py), ALL off-support assignments allowed, strict `status == 2`):
- **$m = 4$ constituent kill blocks at budget $1.270 > 1.266249$:** Each of the three constituent kill blocks is independently checked MILP INFEASIBLE (`status == 2`): Block 1 ($K_0 \to \{1, 2, 3\}$, $n = 292$, `0.10s`), Block 2 ($1\text{L} + K_1 \to \{0, 2, 3\}$ from cleaned $A$, $n = 258$, `0.08s`), and Block 3 (final `PP2` from re-cleaned $A$, $n = 177$, `0.01s`). *(Scope note: this checks only the isolated float-parameterized kill blocks, NOT an undecomposed end-to-end $m = 4$ instance with cleanup columns; Theorem 1 stands rigorously on the exact `fractions.Fraction` decomposition proof above.)*

### 2.4 Remark 3 (`SCOPED OBSERVATION` / `NUMERICAL`): Restricted $m = 3$ 2-Phase Barrier Check

*(Refereed Scope Note: This is a restricted heuristic barrier check, NOT a proved universal ceiling for $m = 3$ — optimality of the standard $e^{-(c-1)}/e^{2-2c}$ 2-row chain thresholds among arbitrary 2-row gadgets and multi-column cleanups remain `OPEN`.)*
1. *(Single-Column Modulo-$d_A$ Cleanup Sharpness)* Because $2c > 1 \ge d_2$, every $d_2$-spaced lattice in $[-c, c]$ contains two consecutive legal residues $a_{\mathrm{low}}, a_{\mathrm{high}} = a_{\mathrm{low}} + d_2 \in [-c, c]$. Any single cleanup column $Z$ with weight $d_Z \le 1$ killing $a_{\mathrm{low}} - d_Z(1 - x) < -c$ leaves $a_{\mathrm{high}} - d_Z(1 - x) < d_2 - c \le 1 - c$ (multi-column cleanups are not covered).
2. *(Restricted Unit-Weight 3-Way Split Check)* Assuming unit weights $d_i = 1$, $x_1 > c - 1$, and the standard 2-row chain thresholds ($x_1 + e^{x_2 - (c-1)} > c$ in Phase 1 and $x_3 > c - e^{2-2c}$ in Phase 2), $g(x_2) = (S - x_2) + e^{x_2 - (c-1)}$ satisfies $g'(x_2) < 0$ on $[0, S - (c - 1)]$ at $c_3^{\mathrm{v4}} = 1.2216035722$, attaining its maximum at $x_2 = 0$. Whether general $m = 3$ instances (non-sequential, support-3 interleaved, or multi-column cleanup) can exceed $1.2216035722$ remains **`OPEN`**.

---

## 3. Target 1A — Subclass Theorems Beating $\kappa_3 < 2$ and Certified $0 \notin \mathrm{conv}(R_n)$ up to $1 + \ln 2$

Proving $\kappa_3 < 2$ for arbitrary machine-dependent weights remains **`OPEN`** (now $1.221604 \le \kappa_3 \le 2$). We make **three** concrete breakthroughs: two clean upper bounds strictly below $2$ for natural subclasses of $m = 3$ instances, and a complete closure of the $R_n \neq \emptyset$ certification gap for $0 \notin \mathrm{conv}(R_n)$ all the way to $1 + \ln 2$.

### 3.1 Theorem 4 (`PROVED` + `EXACT-RATIONAL`): Online Rank-1 Subclass Bound $\kappa_3^{\mathrm{rank\text{-}1}} \le 1$

**Theorem 4.** *For every $m = 3$ instance with rank-$1$ weights $d_{ij} = d_i w_j \in (0, D]$ ($d_i > 0, w_j > 0$), the **online** (zero-lookahead) greedy rule $i^*(t) := \arg\max_{i \in \{0, 1, 2\}} (\tilde{\Delta}_i(t-1) + w_t x_{it})$, where $\tilde{\Delta}_i(t) := \Delta_i(t) / d_i = \sum_{j=1}^t w_j(x_{ij} - y_{ij})$, maintains $|\tilde{\Delta}_i(t)| \le \max_j w_j$ and hence*
$$
\max_{i \in \{0, 1, 2\},\; t \ge 0} |\Delta_i(t)| \;\le\; \max_{i, j} d_i w_j \;\le\; D \qquad \bigl(\kappa_3^{\mathrm{rank\text{-}1}} \le 1\bigr).
$$

*Proof.* By induction on $t$, assume $|\tilde{\Delta}_i(t-1)| \le W := \max_j w_j$ and note $\sum_{i=0}^2 \tilde{\Delta}_i(t-1) = 0$. Let $v_i := \tilde{\Delta}_i(t-1) + w_t x_{it}$, so $\sum_{i=0}^2 v_i = w_t$. Choosing $i^* = \arg\max_i v_i$:
- For $i^*$: $v_{i^*} \ge \frac{w_t}{3} \ge 0 \implies \tilde{\Delta}_{i^*}(t) = v_{i^*} - w_t \ge -w_t \ge -W$, and $\tilde{\Delta}_{i^*}(t) = \tilde{\Delta}_{i^*}(t-1) - w_t(1 - x_{i^* t}) \le W$.
- For $i \ne i^*$: $\tilde{\Delta}_i(t) = v_i \ge \tilde{\Delta}_i(t-1) \ge -W$. Let $k$ be the third row; since $v_{i^*} \ge v_i$,
  $$
  2 v_i \;\le\; v_{i^*} + v_i \;=\; w_t - v_k \;=\; w_t - \bigl(\tilde{\Delta}_k(t-1) + w_t x_{kt}\bigr) \;\le\; w_t + W \;\le\; 2W \;\Longrightarrow\; v_i \le W. \quad \square
  $$

### 3.2 Theorem 5 (`PROVED` + `EXACT-RATIONAL`): 1-Varying-Row / Constant-Weight-Pair Bound $\kappa_3^{\mathrm{1\text{-}var}} \le \frac{3}{2} < 2$

**Theorem 5.** *For every $m = 3$ instance in which Row $0$ has **arbitrary** machine-dependent weights $d_{0j} \in [0, D]$ and Rows $1, 2$ have **constant** (possibly distinct!) weights $d_{1j} \equiv d_1 \in (0, D]$, $d_{2j} \equiv d_2 \in (0, D]$, there exists an exact polynomial-time schedule with*
$$
|\Delta_0(t)| \le D, \qquad |\Delta_1(t)| \le \frac{3}{2} d_1 \le \frac{3}{2} D, \qquad |\Delta_2(t)| \le \frac{3}{2} d_2 \le \frac{3}{2} D \qquad \forall t = 1, \dots, n.
$$
*Hence $\kappa_3^{\mathrm{1\text{-}var}} \le \frac{3}{2} < 2$.*

*Proof.* Normalize $D = 1$.
1. **Stage 1 (2-Row Collapse via $\kappa_2 = 1$):** Merge Rows $\{1, 2\}$ into a combined row $S$ with fractional shares $x_{Sj} = x_{1j} + x_{2j} = 1 - x_{0j}$ and weight $d_{Sj} \equiv 1$. By $\kappa_2 = 1$ (`chairman-small-rows` / `frontier_v3` Theorem 1), there is an integral schedule $y_{0j} \in \{0, 1\}$ ($y_{Sj} = 1 - y_{0j}$) with $|\Delta_0(t)| \le 1$ and $|\Delta_S(t)| \le 1$ for all $t$, where $\Delta_S(t) = A(t) + B(t) - N(t)$, $A(t) = \sum_{j=1}^t x_{1j}$, $B(t) = \sum_{j=1}^t x_{2j}$, $N(t) = \sum_{j=1}^t y_{Sj} \in \mathbb{Z}_{\ge 0}$.
2. **Stage 2 (Totally-Unimodular Difference-Constraint Rounding at $c = 3/2$):** We seek an integer sequence $M(t) = \sum_{j=1}^t y_{1j}$ with $M(0) = 0$, $0 \le M(t) - M(t-1) \le N(t) - N(t-1)$, and both $|A(t) - M(t)| \le c$ and $|B(t) - (N(t) - M(t))| = |\Delta_S(t) - (A(t) - M(t))| \le c$. Equivalently,
   $$
   \lceil L(t) \rceil \le M(t) \le \lfloor U(t) \rfloor, \qquad
   L(t) := A(t) - c - \min(0, \Delta_S(t)), \qquad
   U(t) := A(t) + c - \max(0, \Delta_S(t)).
   $$
   By total unimodularity of path difference constraints, an integer solution $M$ exists iff for all $0 \le s \le t \le n$:
   - **(i) $\lceil L(s) \rceil \le \lfloor U(t) \rfloor$:** Since $A(t) \ge A(s)$ and $|\Delta_S| \le 1$, we have
     $$
     U(t) - L(s) \;=\; (A(t) - A(s)) + 2c - \max(0, \Delta_S(t)) + \min(0, \Delta_S(s)) \;\ge\; 2c - 2 \;=\; 1 \quad (c = 3/2),
     $$
     and $b - a \ge 1 \implies \lfloor b \rfloor > b - 1 \ge a \implies \lfloor b \rfloor \ge \lceil a \rceil$ for all $a, b \in \mathbb{R}$.
   - **(ii) $\lceil L(t) \rceil - \lfloor U(s) \rfloor \le N(t) - N(s)$:** Using $N(t) - N(s) = (A(t) - A(s)) + (B(t) - B(s)) - (\Delta_S(t) - \Delta_S(s))$ and $\min(0, z) - z = -\max(0, z)$, $z - \max(0, z) = \min(0, z)$,
     $$
     (N(t) - N(s)) - (L(t) - U(s)) \;=\; (B(t) - B(s)) + 2c - \max(0, \Delta_S(t)) + \min(0, \Delta_S(s)) \;\ge\; 2c - 2 \;=\; 1,
     $$
     which similarly guarantees $\lceil L(t) - (N(t) - N(s)) \rceil \le \lfloor U(s) \rfloor$.
   - **(iii) Anchor $M(0) = 0$:** $U(t) \ge \frac{3}{2} - 1 = \frac{1}{2} \implies \lfloor U(t) \rfloor \ge 0$, and $N(t) - L(t) = B(t) + \frac{3}{2} - \max(0, \Delta_S(t)) \ge \frac{1}{2} \implies \lceil L(t) \rceil \le N(t)$.

   Therefore $M(t)$ exists (constructed in $O(n)$ by a backward tightening pass + forward greedy pick!), yielding $|\Delta_1(t)| = d_1 |A(t) - M(t)| \le \frac{3}{2} d_1$ and $|\Delta_2(t)| = d_2 |B(t) - (N(t) - M(t))| \le \frac{3}{2} d_2$. $\square$

**Sharp Separation Corollary (`PROVED` + `EXACT-RATIONAL`):** *In `frontier_v4` Theorem 3 ($m = 3, r = 2$), the universal convex-body single-BFS wall at $c < 2$ uses constant weights $d_{0j} \equiv 1$ on Row $0$ and $d_{2j} \equiv \eta$ on Row $2$; **only Row $1$ has varying weights**! Thus Theorem 5 proves that single-BFS trapping already breaks at $c < 2$ on a subclass whose true Chairman constant is $\le \frac{3}{2}$ (verified constructively at $|\Delta| = 0.9900$ on Theorem 3's exact instance in [`verify_target_1a_subclasses_and_hull.py`](code/verify_target_1a_subclasses_and_hull.py)).*

### 3.3 Theorem 6 (`PROVED` + `EXACT-RATIONAL` + `MILP-VERIFIED`): Certified $0 \notin \mathrm{conv}(R_n)$ with PROVED $R_n \neq \emptyset$ All the Way to $1 + \ln 2$

In `frontier_v4` Theorem 4(2), $0 \notin \mathrm{conv}(R_n)$ above $1 + W(1)$ lacked a proof that $R_n \neq \emptyset$ for the recursive binary-tree killer `BT`. We close this gap completely with a 1-paragraph exact inductive survival proof:

**Theorem 6.** *For every budget $c \in [\frac{3}{2},\; 1 + \ln 2)$ (and hence all $c < 1 + \ln 2$ combined with `frontier_v4` Theorem 4(1) on $m = 3$), let `BT` be the depth-$D$ recursive binary-tree killer of `frontier_next` Theorem 3 on $2^{D+1}$ rows $\{H, A_1, \dots, A_{2^{D+1}-1}\}$ with design entry height $1 - p_1 < 1$, and prepend $J_1$ on $\{B, H\}$ ($x_B = p_1, x_H = 1 - p_1$, $d_B = d_H = 1, d_{\text{other}} = \eta$) on $m = 2^{D+1} + 1$ machines. Then:*
1. *(Origin Exclusion)* *Every schedule with $J_1 \not\to H$ (including off-support) exits $[-c, c]^m$ inside `BT`, so **every** $\Delta \in R_n$ has $\Delta_B(n) \ge p_1 - (n - 1)\eta > 0$, whence **$0 \notin \mathrm{conv}(R_n)$** (and `1`-defect Relaxed-BFS fails on this concrete game history!).*
2. *(Constructive $-1$-Shifted Survival $\implies R_n \neq \emptyset$)* *On branch $J_1 \to H$, row $H$ starts at $-p_1 = (1 - p_1) - 1$ (exactly $-1$ below `BT`'s design entry height!). At every internal node $(X, Y)$ with design entry $h_{\mathrm{des}} \in (c - 1, c)$ and actual entry $(h_{\mathrm{des}} - 1, 0)$:*
   - *Assign **every** column of the 1-level forced chain $X \to Y$ to $X$: $X$ tracks the design trajectory shifted by $-1$, staying in $[c - 2, c - 1] \subset [-c, c]$, while $Y$ rises to $g = -\ln(c - h_{\mathrm{des}}) \in (0, c)$.*
   - *Assign the internal split $K$ on $\{X, Y\}$ ($x_X = s, x_Y = 1 - s$) to $Y$: $X$ lands at $(c - 2) + s = ((c - 1) + s) - 1 = h_{\mathrm{des}}^{\mathrm{left}} - 1$, and $Y$ lands at $g - s = (g + (1 - s)) - 1 = h_{\mathrm{des}}^{\mathrm{right}} - 1$!*
   *By induction, every leaf `PP1` on $\{X_\ell, Y_\ell\}$ is entered at $(h_{\mathrm{des}}^\ell - 1,\; 0) \in [c - 2,\; c - 1] \times \{0\} \subseteq [-(c - 1),\; c - 1]^2$ (since $c \ge 3/2 \implies c - 2 \ge -(c - 1)$). By $\kappa_2 = 1$, every leaf has a surviving schedule in $[-c, c]^2$, and since all subtrees are disjoint and the constructed schedule only assigns jobs inside each column's support, rows outside the active pair never move and the combined schedule stays inside $[-c, c]^m$, proving $R_n \neq \emptyset$.* $\square$

**Concrete Certified Rungs Strictly Above $1 + W(1) \approx 1.567143$:**
- **`EXACT-RATIONAL`** ([`verify_target_1a_subclasses_and_hull.py`](code/verify_target_1a_subclasses_and_hull.py)):
  - **$m = 5$ (depth-1 `BT`, asymptotic ceiling $1.604347$):** certified at **$c = 1.580$** ($n = 2{,}627$, explicit surviving schedule $\max |\Delta| = 1.01010 \le 1.580$) and **$c = 1.595$** ($n = 24{,}194$, explicit surviving schedule $\max |\Delta| = 1.02768 \le 1.595$).
  - **$m = 9$ (depth-2 `BT`, asymptotic ceiling $1.6378$):** certified at **$c = 1.615$** ($n = 33{,}398$, full 9-row end-to-end surviving schedule simulated column-by-column in exact `Fraction`).
- **`MILP-VERIFIED`** ([`verify_milp_v5.py`](code/verify_milp_v5.py)): **$m = 5, n = 1{,}603$ at $c = 1.580 > 1 + W(1)$:** `Delta_B <= 0` certified MILP INFEASIBLE (`status == 2`, `1.39s`), and both $-1$-shifted leaves certified MILP FEASIBLE (`status == 0`, `0.64s`).
- *(Scope note: pushing $0 \notin \mathrm{conv}(R_n)$ strictly above $1 + W(1)$ specifically on $m = 3$ machines remains **`OPEN`**.)*

---

## 4. Target 1C — Two-Sided Potential $\Psi_*$, Disjoint $L = \emptyset$ Closure & Exact Boundary Counterexamples at $1 + \ln 2$

### 4.1 Theorem 7 (`PROVED OBSTRUCTION`, Refereed Scope): Two-Sided Symmetric Potential $\Psi_*(a) = \Phi_*(|a|)$ at $1 + \ln 2$

`frontier_v4` Theorem 6 left two open loopholes for the $1 + \ln 2$ barrier: (i) $L = \emptyset$ / $-c$ lower-side interactions, and (ii) non-disjoint $\ge 3$-row splits. The two-sided potential $\Psi_*(a) := \Phi_*(|a|)$ **completely closes $L = \emptyset$ and all disjoint-subtree $-c$ splits** (parts 1, 2, 4 below), while hostile refereeing pinpoints exact $-c$ $q \ge 3$ and symmetric-split assigned-row boundaries where $\Psi_*$ breaks!

**Theorem 7.** *Define the even, convex, nondecreasing-in-$|a|$, $1$-Lipschitz potential $\Psi_* : \mathbb{R} \to [0, \infty)$ by $\Psi_*(a) := \Phi_*(|a|)$, i.e.,*
$$
\Psi_*(a) \;:=\;
\begin{cases}
\dfrac{e^{|a|} - 1}{2} & \text{if } |a| \le \ln 2, \\[6pt]
|a| + \dfrac{1}{2} - \ln 2 & \text{if } |a| \ge \ln 2.
\end{cases}
$$
*Fix any budget $c \ge 1 + \ln 2$ and any state $a \in [-c, c]^m$ with $S := \sum_{i=1}^m \Psi_*(a_i) < 1$. Then:*
1. *(Initial State & Uniqueness of Extreme Row)* *$\Psi_*(\pm 1) = \frac{3}{2} - \ln 2 \approx 0.806853 < 1$. Whenever $S < 1$, **at most one** row in the entire system can satisfy $|a_i| > c - 1$ (since $|a_i| > c - 1 \ge \ln 2 \implies \Psi_*(a_i) > \frac{1}{2}$).*
2. *(Complete Two-Sided `PP2` Closure)* *Every $+c$-side, $-c$-side, or mixed-sign ($a_i > c - 1,\; a_j < -(c - 1)$) explosive pair satisfies $\Psi_*(a_i) + \Psi_*(a_j) > 1$.*
3. *(Non-Fresh Forced-Chain Monotonicity — $+c$ Side for ALL $q \ge 2$, and $-c$ Side for $q = 2$)* *For every $q \ge 2$ on the $+c$ boundary (forcing assignment onto row $X$ so every partner rises) AND for $q = 2$ on the $-c$ boundary (forbidding assignment onto row $X$ forces the unique partner $Y$ down), with arbitrary non-fresh partners $\beta_r \in (-c, c)$, $\Delta \Psi_* \le 0$.*
4. *(Complete Elimination of $L = \emptyset$ & Universal Disjoint $q$-Way Split Preservation)* *Under **every** $q$-way split column $K$ ($q \ge 2$, $x_r \ge 0, \sum x_r = 1$, $d_r \in (0, 1]$) partitioned into arbitrary pairwise disjoint child subtrees $I_1, \dots, I_q$ (INCLUDING negative-row reuse $r \in I_r$ and Case B2 $-c$-blocked rows!), the set $L$ of completely legal (neither $> +c$ nor $< -c$) branches is **NEVER empty** ($|L| \ge q - 1 \ge 1$ whenever no $+c$-forced row exists, and $|L| = 1$ with global $\Delta\Psi_* \le 0$ when one does), and **at least one legal branch $r \in L$ satisfies $\sum_{i \in I_r} \Psi_*(a_i^{(r)}) < 1$**!*

*Proof.*
- *(1)–(2):* Immediate from $\Psi_*(a) = \Phi_*(|a|) \ge \Phi_*(\pm a)$ and $\Psi_*(c - 1) \ge \frac{1}{2}$.
- *(3):* On the $+c$ side ($X \to \{Y_1, \dots, Y_{q-1}\}$), forbidding all $Y_r$ forces the job onto $X$, so every partner receives a nonnegative gain $g_r \ge 0$: if $\beta_r < 0$ and $\beta_r + g_r \le 0$ then $\Psi_*(\beta_r + g_r) - \Psi_*(\beta_r) \le 0 \le \frac{1}{2}(e^{g_r} - 1)$; if $\beta_r + g_r > 0$ then $\Psi_*(\beta_r + g_r) - \Psi_*(\beta_r) \le \Phi_*(\beta_r + g_r) \le \Phi_*(g_r) \le \frac{1}{2}(e^{g_r} - 1) = \frac{1}{2} e^{\beta_r^+}(e^{g_r} - 1)$, and the simplex-vertex bound of `frontier_v4` Theorem 6(3) applies verbatim. On the $-c$ side with $q = 2$, forbidding $X$ leaves the unique legal branch $Y$, so $X$ rises by $d_X x_X$ and $Y$ drops by $d_Y(1 - x_Y)$ — the exact mirror image $a \mapsto -a$ of a $+c$-side $q = 2$ forced column.
- *(4):* Uses (3) ONLY for $+c$ (Case A) and for $-c$ with $q = 2$ (Case B1):
  - **Case A (some row $i_+$ hits $> +c$ on $r \ne i_+$):** Then $a_{i_+} > c - x_{i_+} > c - 1 \implies \Psi_*(a_{i_+}) > \frac{1}{2}$, so every $j \ne i_+$ has $|a_j| < \ln 2 \le c - 1$ (no other row can hit $\pm c$). Branch $r = i_+$ is legal and constitutes a 1-column $+c$-side forced chain, so by (3) the **entire** vector satisfies $\sum_i \Psi_*(a_i^{(i_+)}) \le S < 1$.
  - **Case C (no row hits $\pm c$, so $|L| = q$):** Let $o(i) = r$ if $i \in I_r$. If $o : \{1, \dots, q\} \to \{1, \dots, q\}$ is not surjective, some $r^*$ has $I_{r^*} \cap \{1, \dots, q\} = \emptyset$, so $\sum_{i \in I_{r^*}} \Psi_*(a_i^{(r^*)}) \le S < 1$. Otherwise $o$ is a **bijection** on $\{1, \dots, q\}$ with $k$ fixed points. A bijection on $q$ elements **cannot** have $k = q - 1$ fixed points! By $1$-Lipschitzness, each fixed point $i$ ($o(i) = i$) gains at most $1 - x_i$ and each non-fixed point gains at most $x_i$, so the total increase across all $q$ branches is
    $$
    \sum_{o(i) = i} (1 - x_i) + \sum_{o(i) \ne i} x_i \;=\; k + 1 - 2\sum_{o(i) = i} x_i \;\le\; q - 1
    $$
    (equals $q - 1$ if $k = q$; at most $(q - 2) + 1 = q - 1$ if $k \le q - 2$). Hence $\sum_{r=1}^q \sum_{i \in I_r} \Psi_*(a_i^{(r)}) \le S + q - 1 < q$, so $\min_r < 1$.
  - **Case B (no row hits $+c$, and some row $i_-$ hits $< -c$ on branch $i_-$):** Then $-a_{i_-} > c - d_{i_-}(1 - x_{i_-}) \ge c - 1 \ge \ln 2$, so $\Psi_*(a_{i_-}) > \frac{3}{2} - d_{i_-}(1 - x_{i_-}) \ge \frac{1}{2}$, implying every $r \ne i_-$ has $|a_r| < \ln 2 \le c - 1$ and is legal: $|L| = q - 1 \ge 1$ (so **$L \ne \emptyset$ ALWAYS!**).
    - *Subcase B1 ($q = 2$, $|L| = 1$):* The unique legal branch is a 1-column $-c$-side $q = 2$ forced chain, so $\sum_i \Psi_*(a_i^{(r_0)}) \le S < 1$ by (3).
    - *Subcase B2 ($q \ge 3$, $|L| = q - 1 \ge 2$):* Note $\Psi_*(a_{i_-}^{(r)}) = \Psi_*(a_{i_-}) - d_{i_-} x_{i_-} \le \Psi_*(a_{i_-})$ for every $r \in L$. If $o|_L : L \to L$ is not surjective, the omitted $r^* \in L$ immediately has $\le S < 1$. Otherwise $o|_L$ is a bijection with $k \in \{0, \dots, q - 3\} \cup \{q - 1\}$ fixed points. If $k \le q - 3$, the total gain over $L$ is $\le k + (1 - x_{i_-}) \le q - 2$, giving sum $\le S + q - 2 < q - 1 = |L|$. Finally, if $k = q - 1$ (every $i \in L$ has $o(i) = i$): if $i_- \notin \bigcup_{r \in L} I_r$, dropping $\Psi_*(a_{i_-}) > \frac{1}{2} + x_{i_-}$ gives sum $< (1 - \frac{1}{2} - x_{i_-}) + (q - 2 + x_{i_-}) = q - \frac{3}{2} < q - 1$. If $i_- \in I_{r^*}$ for some $r^* \in L$, write $\delta := 1 - d_{i_-} \in [0, \frac{1}{2})$ and $\varepsilon := \delta + (1 - \delta) x_{i_-} \in (0, \frac{1}{2})$. Then $\Psi_*(a_{i_-}) > \frac{1}{2} + \varepsilon \implies \sum_{i \in L} p_i < \frac{1}{2} - \varepsilon$ (where $p_i := \Psi_*(a_i)$), and by maximizing $\delta x_{i_-} = \frac{\delta(\varepsilon - \delta)}{1 - \delta}$ over $\delta \in [0, \varepsilon]$:
      $$
      \delta x_{i_-} \;\le\; \bigl(1 - \sqrt{1 - \varepsilon}\bigr)^2 \;=\; \frac{\varepsilon^2}{(1 + \sqrt{1 - \varepsilon})^2} \;\le\; \frac{\varepsilon^2}{(1 + 1/\sqrt{2})^2} \;<\; \frac{\varepsilon^2}{2}.
      $$
      Meanwhile, since $|L| \ge 2$ and $\sum_{i \in L} x_i = 1 - x_{i_-} \le 1$, at least one $j \in L$ has $t_j := 1 - x_j \ge \frac{1}{2}$ and $p_j < \frac{1}{2} - \varepsilon$ ($u_j = \ln(1 + 2p_j) < \ln(2 - 2\varepsilon)$). Its exact deviation below the $1$-Lipschitz bound, $\mathrm{slack}(p_j, t_j) := t_j - (\Psi_*(u_j + t_j) - p_j)$, satisfies:
      - if $u_j + t_j \ge \ln 2$: $\mathrm{slack} = \ln 2 - \frac{1}{2} + p_j - \ln(1 + 2p_j) > -\varepsilon - \ln(1 - \varepsilon) \ge \frac{\varepsilon^2}{2} > \delta x_{i_-}$;
      - if $u_j + t_j < \ln 2$: $e^{u_j} \le 2 e^{-t_j} \implies \mathrm{slack} \ge t_j - (1 - e^{-t_j}) \ge e^{-1/2} - \frac{1}{2} \approx 0.10653 > 0.08579 \ge (1 - \sqrt{1/2})^2 \ge \delta x_{i_-}$.
      Hence $\sum_{r \in L} \sum_{i \in I_r} \Psi_*(a_i^{(r)}) \le (q - 1) - (1 - S) + \delta x_{i_-} - \mathrm{slack}(p_j, t_j) < q - 1 = |L|$, so $\min_{r \in L} < 1$! $\square$

**Explicit Boundary Counterexample (`F1` — $-c$-Side $q \ge 3$ Forced Columns Break $\Psi_*$):** On the $-c$ boundary with $q \ge 3$ rows, forbidding row $X$ does NOT mirror $+c$ (one chosen partner goes down while all other partners go up). At $c = 1 + \ln 2$, from $a = (-1.11, 0, 0, 0)$ ($S = 0.9169 < 1$) with column $x = (0.4, 0.3, 0.3, 0)$, $d = (1, 1, 1, 1)$, sending to $X$ hits $-1.71$ (illegal), while EVERY legal branch exceeds $1$: $Y_1$ or $Y_2$ lands at $(-0.71, -0.70, 0.30, 0)$ with **$S = 1.1986 > 1$**, and the off-support row lands at $(-0.71, 0.30, 0.30, -1.0)$ with **$S = 1.6736 > 1$** (verified in [`verify_target_1c_two_sided_psi_and_q_splits.py`](code/verify_target_1c_two_sided_psi_and_q_splits.py)). Thus $-c$-side $q \ge 3$ non-disjoint columns remain an **`OPEN`** avenue for attacking $1 + \ln 2$.

### 4.2 Theorem 8 (`PROVED OBSTRUCTION` + `MILP-VERIFIED`, Refereed Scope): Non-Assigned-Row Bound for $q \ge 4$ & 3-Row Safe-Cube Escape

**Theorem 8.** *Fix $c \ge 1 + \ln 2$.*
1. *(Non-Assigned-Row Bound for Nonnegative Symmetric $q \ge 4$ Splits)* *From any **nonnegative** symmetric $q$-row state $(a, \dots, a)$ with $a \in [0, \ln(1 + 2/q))$ ($q \Psi_*(a) < 1$) and $q \ge 4$, after a symmetric $q$-way split $K$ ($x_r = 1/q$, $d_r \le 1$), every **non-assigned** row satisfies*
   $$
   a + \frac{1}{q} \;<\; \ln\!\Bigl(1 + \frac{2}{q}\Bigr) + \frac{1}{q} \;\le\; \ln\!\Bigl(\frac{3}{2}\Bigr) + \frac{1}{4} \;\approx\; 0.655465 \;<\; \ln 2 \;\le\; c - 1
   $$
   *(proved rationally via $(4/3)^4 = 256/81 > 68/25 > e \implies e^{1/4} < 4/3$). Thus NO non-assigned row can cross $c - 1$ for $a \ge 0, q \ge 4$.*
2. *(Documented Counterexamples on the Assigned Row — `F2`)* *The **assigned** row lands at $a - d(1 - 1/q)$, which CAN violate $\sum \Psi_* < 1$ on symmetric $q \ge 4$ splits:*
   - *At $q = 4, a = -0.40$ ($4\Psi_*(-0.40) = 0.9836 < 1$), every branch lands at $(-1.15, -0.15, -0.15, -0.15)$ with **$\sum \Psi_* = 1.1996 > 1$** and a $-c$-explosive pair ($1.15 > c - e^{0.15 - (c-1)} = 1.1124$)!*
   - *At $q = 5, a = 0$ ($\sum \Psi_* = 0$), every branch lands at $(-0.8, 0.2, 0.2, 0.2, 0.2)$ with **$\sum \Psi_* = 1.0497 > 1$**!*
   *Whether these $\Psi_*$-breaking symmetric $q \ge 4$ states admit an actual kill above $1 + \ln 2$ remains **`OPEN`**.*
3. *(Non-Disjoint $q = 3$ MILP Escapes & Safe-Cube Escape Corollary)* *On $q = 3$ ($a \in [0, \ln(5/3))$): (i) HiGHS MILP ([`verify_milp_v5.py`](code/verify_milp_v5.py)) confirms escapes on BOTH sequential `K + PP2(1,2) + PP2(0,2) + PP2(0,1)` AND column-interleaved `K + 3xPP2` up to $a = 0.51$ ($3\Psi_* = 0.9979 < 1$), whereas $(0.65, 0.65, 0.65, 0)$ ($3\Psi_* = 1.373 > 1$) is certified FULL UNDECOMPOSED MILP INFEASIBLE (`status == 2`, `0.02s`); and (ii) by Theorem 5 ($\kappa_3^{\mathrm{1\text{-}var}} \le 3/2$), every 3-row state inside $[-(c - 3/2),\; c - 3/2]^3 \supseteq [-0.193,\; 0.193]^3$ unconditionally escapes ALL 1-varying-row 3-row continuations.*

---

## 5. Updated Programme Bounds & Remaining Open Frontier

| Quantity | Prior (`frontier_v4`) | Updated (`frontier_v5`, Audited) | Status |
|---|---|---|---|
| $\kappa_2$ | $= 1$ | $= 1$ | **PROVED** |
| $\kappa_3$ | $[1.221604,\; 2]$ | $[1.221604,\; 2]$ ($\kappa_3^{\mathrm{rank\text{-}1}} \le 1$ online; $\kappa_3^{\mathrm{1\text{-}var}} \le 3/2$) | **OPEN** (subclasses PROVED $< 2$!) |
| **$\kappa_4$** | $[1.266249,\; 3]$ | **$[1.292151,\; 3]$** | **TIGHTENED** ($+0.02590$!) |
| **$\kappa_5$** | $[1.323562,\; 4]$ | **$[1.329065,\; 4]$** | **TIGHTENED** ($+0.00550$!) |
| $\kappa_6$ | $[1.362560,\; 5]$ | $[1.362560,\; 5]$ | **OPEN** |
| **$\kappa_7$** | $[1.379893,\; 6]$ | **$[1.383681,\; 6]$** | **TIGHTENED** ($+0.00379$!) |
| **$\kappa_8$** | $[1.412195,\; 7]$ | **$[1.413393,\; 7]$** | **TIGHTENED** ($+0.00120$!) |
| $\kappa$ | $[1 + \ln 2,\; \infty]$ | $[1 + \ln 2,\; \infty]$ (disjoint $L = \emptyset$/$-c$ splits CLOSED by $\Psi_*$; non-disjoint $\ge 3$-row splits, $-c$-side $q \ge 3$ columns, and $a < 0$ symmetric $q \ge 4$ splits OPEN) | **OPEN** |

---

## 6. Verification Commands

All results in this report are reproduced cleanly (exit code 0) by:

```powershell
python detector-chains\frontier_v5\code\verify_target_1b_even_m_and_small_m_ladder.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python detector-chains\frontier_v5\code\verify_target_1a_subclasses_and_hull.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python detector-chains\frontier_v5\code\verify_target_1c_two_sided_psi_and_q_splits.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python detector-chains\frontier_v5\code\verify_milp_v5.py; if ($LASTEXITCODE -ne 0) { exit 1 }
```
