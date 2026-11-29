# Frontier v6: Asymmetric Reservoir $(S_+, S_-)$ & Multi-Row $-c$ Chains at $1 + \ln 2$, Strictly Broader $\kappa_3 \le \frac{3}{2}$ Subclasses (Offline & Online $Q_{3/2}$), and Certified Cleaned-Helper / Binary-Tree Ladder for $m = 6, 9, 10, 11, 12$

**Date:** 29 November 2026  
**Scope:** Builds strictly inside the isolated subdirectory `detector-chains/frontier_v6/` on top of audited `frontier_v5/` (`19df68a`), modifying **zero** files outside `detector-chains/frontier_v6/`. Every theorem, obstruction, and certificate carries strict epistemic labels (`PROVED`, `EXACT-RATIONAL`, `MILP-VERIFIED`, `OBSTRUCTION`, `NUMERICAL`, `OPEN`) and standalone runnable exact `fractions.Fraction` / HiGHS MILP verifiers (with ALL off-support assignments allowed and strict `status == 2` / `status == 0` checks) in [`code/`](code/).

---

## 1. Executive Summary

Recall that for a fractional assignment $x \in [0, 1]^{m \times n}$ ($\sum_{i=1}^m x_{ij} = 1$) and machine-dependent weights $d \in (0, D]^{m \times n}$ (normalized to $D = 1$, non-negative for upper bounds),
$$
\Delta_i(t) = \sum_{j=1}^t d_{ij}(x_{ij} - y_{ij}), \qquad
\kappa_m = \sup_{m\text{-row instances}} \min_y \max_{i, t} \frac{|\Delta_i(t)|}{D}, \qquad
\kappa = \sup_{m \ge 1} \kappa_m,
$$
where $y \in \{0, 1\}^{m \times n}$ ($\sum_{i=1}^m y_{ij} = 1$) allows arbitrary **off-support** assignments.

| Frontier Target | Prior Best (`frontier_v5`) | This Work (`frontier_v6`) | Epistemic Status & Verifier |
|---|---|---|---|
| **Target 1C:** Attack $1 + \ln 2$ via v5's $\Psi_*$-Breaking Loopholes (a) & (b) | Loopholes (a) $-c$-side $q \ge 3$ (`(-1.11, 0, 0, 0)`) and (b) assigned rows of symmetric $q \ge 4$ (`(-0.40)^4`, `(0)^5`) broke $\Psi_*$; whether they kill above $1 + \ln 2$ was `OPEN` | **HONEST VERDICT: Both (a) and (b1) escape all tested `3xnegPP` follow-ups (`status == 0`), pinpointing the $+c/-c$ off-support asymmetry (general safety remains `OPEN`)!** (i) **Off-Support Collapse of $-c$-Side `PP2` on $m \ge 3$:** unlike $+c$-side `PP2`, $-c$-side `PP2` collapses as soon as a 3rd row exists (even with $d_Z = 1$!); BOTH Loophole (a) `(-1.18, 0, 0)+col+3xnegPP` and Loophole (b1) `(-1.15, -0.15^3)+3xnegPP` escape back into $[-0.69, 0.69]^m$ (`status == 0`). (ii) **Sign-Separated Asymmetric Reservoir $(S_+, S_-)$** (Theorem 1): proves $L \ne \emptyset$ whenever $S_+ < 1, S_- < \frac{m}{2}$, and proves the exact $(m-1)$-to-$1$ $-c$-side forced-chain threshold $S_- > \frac{m}{2}$ & monotonicity $\Delta S_- \le 0$ (while noting $(S_+ < 1, S_- < m/2)$ is NOT a universal invariant). (iii) **Sharp Boundary of $S_- < \frac{m}{2}$** (Theorem 2): proves the $1$-to-$(m-1)$ $-c$-side partner-ignition threshold $h > c - e^{-(m-1)(c-1)}$ ($c - 2^{-(m-1)}$ at $c = 1 + \ln 2$: $1.4431$ for $m = 3$, $1.5681$ for $m = 4$) and certifies `(-1.40, -1.40, 0)` and `(-1.662, 0, 0)` [$S_- = 1.4689 < 1.5$, killing via parity at odd $t \ge 479$] INFEASIBLE (`status == 2`). | **PROVED OBSTRUCTIONS** (Theorems 1–2, scoped) + **EXACT & ADVERSARIAL** ([`verify_target_1c_asymmetric_reservoir.py`](code/verify_target_1c_asymmetric_reservoir.py)) + **MILP-VERIFIED** (`status == 0` escapes & `status == 2` sharp-boundary kills, [`verify_milp_v6.py`](code/verify_milp_v6.py)) |
| **Target 1A:** Push $\kappa_3 < 2$ Strictly Beyond `1-var` | $\kappa_3^{\text{rank-1}} \le 1$ (online), $\kappa_3^{\text{1-var}} \le \frac{3}{2}$ (2 constant rows) | General $\kappa_3 < 2$, general Support-2, and general bounded-ratio $d_{ij} \in [\rho, 1]$ remain **`OPEN`**, BUT **TWO strictly broader all-3-rows-varying subclasses are PROVED $\le \frac{3}{2} < 2$**: (i) **Proportional-Pair** ($d_{0j} \in [0, 1]$ arbitrary, $d_{1j} = \alpha_1 w_j,\; d_{2j} = \alpha_2 w_j$ with arbitrary $w_j \in (0, 1]$): **$\kappa_3^{\text{prop-pair}} \le \frac{3}{2}$** (unifies & strictly generalizes BOTH Rank-1 and `1-var`!); (ii) **Rank-1-Masked Binary Weights** ($d_{ij} = a_i w_j b_{ij}$ with arbitrary per-entry binary mask $b_{ij} \in \{0, 1\}$, full support-3!): **$\kappa_3^{\text{masked-bin}} \le \frac{3}{2}$ ONLINE** via the exact 24-vertex polytope $Q_{3/2} = \{|\tilde{\Delta}_i| \le \frac{3}{2}, |\tilde{\Delta}_i + \tilde{\Delta}_j| \le 2, |\sum \tilde{\Delta}_i| \le \frac{3}{2}\}$ (proved sharp at $c = \frac{3}{2}, p = 2$ for arbitrary $a$!). Plus **Prop. 5** proves single-BFS box trapping STILL fails for all $c < 2$ even at $d_{ij} \in [1 - \delta, 1]$ and Star Support-2 already contains `kappa_3 >= 1.221604` & `frontier_v4` Theorem 3! | **PROVED** (Theorems 3–4, Prop. 5) + **EXACT-RATIONAL** (350+ Prop-Pair trials, ALL 24 exact vertices + 400+ Masked-Binary trials, bounded-ratio BFS witness, [`verify_target_1a_subclasses_v6.py`](code/verify_target_1a_subclasses_v6.py)) |
| **Target 1B:** Complete Cleaned-Helper Ladder ($m = 6, 9, 10, 11, 12$) & Multi-Col / Supp-3 $m = 3$ Probe | $m = 6$: $1.362560$; $m = 9$: $1.415283$; $m = 10$: $1.442456$; $m = 12$: $1.462832$; multi-col cleanup `OPEN` | (i) **Exact Crossover $c_{\text{cross}} = 2 e^{-(c-1)} \approx 1.37482253$** (Theorem 6): proves why `DirSplit` dominates below $c_{\text{cross}}$ while `Split1L` strictly dominates above $c_{\text{cross}}$; exhaustive DP over the grammar confirms **$m = 6$ cannot beat $1.36255954$** in this family. (ii) **New Exact Rungs & General $m = 4q \ge 8$ Ladder** (Theorem 7): **$\kappa_9 \ge \mathbf{1.42211386}$** (`> 1.419` certified), **$\kappa_{10} \ge \mathbf{1.44558693}$** (`> 1.444` certified, ZERO cleanup!), **$\kappa_{11} \ge \mathbf{1.44950184}$** (`> 1.4465` certified), **$\kappa_{12} \ge \mathbf{1.46971106}$** (`> 1.467` certified, ZERO cleanup!) via $\exp(2 e^{-(c-1)} - c) - (c - 1) = \frac{4}{m} \to 1.602247 > 1 + W(1)$! (iii) **Universal Multi-Column Decoupled Cleanup Barrier** (Theorem 8): closes `frontier_v5` Remark 3's open multi-column cleanup loophole in 5 lines ($[-c, 1 - c]$ is an exact 1D online trap of width $1 \ge d_j$!), plus MILP-verified escape of coupled `{B, A}` cleanup on $m = 3$ at $c = 1.225$. | **PROVED** (Theorems 6–8) + **EXACT-RATIONAL** (structured per-block `m=9, 10, 11, 12` certificates, 5,000 multi-col trials, [`verify_target_1b_ladder_m6_to_m12.py`](code/verify_target_1b_ladder_m6_to_m12.py)) + **MILP-VERIFIED** (coupled $m = 3$ escape at $1.225$, [`verify_milp_v6.py`](code/verify_milp_v6.py)) |

---

## 2. Target 1C — Attacking $1 + \ln 2$ via $\Psi_*$-Breaking Loopholes, Off-Support Asymmetry & the Asymmetric Reservoir $(S_+, S_-)$

### 2.1 Honest Attack Verdict: Why Both v5 Loopholes Escape Above $1 + \ln 2$ (`MILP-VERIFIED`)

In `frontier_v5`, hostile refereeing identified two concrete configurations where the symmetric two-sided potential $\Psi_*(a) = \Phi_*(|a|)$ exceeds $1$ on every legal branch:
- **Loophole (a) (`-c`-side $q \ge 3$ forced column):** At $c = 1 + \ln 2$, from $a = (-1.11, 0, 0, 0)$ ($\sum \Psi_* = 0.9169 < 1$) with $x = (0.4, 0.3, 0.3, 0), d = (1, 1, 1, 1)$, branch $0$ is illegal ($-1.71 < -c$), while legal branches land at $(-0.71, -0.70, 0.30, 0)$ ($\sum \Psi_* = 1.1986 > 1$, containing a $-c$-side `PP2`-explosive pair $(-0.71, -0.70)$) or off-support $(-0.71, 0.30, 0.30, -1.0)$ ($\sum \Psi_* = 1.6736 > 1$).
- **Loophole (b) (Assigned rows of symmetric $q \ge 4$ splits):** (b1) $q = 4, a = -0.40$ ($4\Psi_* = 0.9836 < 1$) $\to (-1.15, -0.15, -0.15, -0.15)$ ($\sum \Psi_* = 1.1996 > 1$ with $-c$-explosive pair $(-1.15, -0.15)$); (b2) $q = 5, a = 0 \to (-0.8, 0.2, 0.2, 0.2, 0.2)$ ($\sum \Psi_* = 1.0497 > 1$).

Aggressive HiGHS MILP testing at $c = 1.6935 > 1 + \ln 2$ ([`verify_milp_v6.py`](code/verify_milp_v6.py), ALL off-support assignments allowed, strict `status == 0` / `status == 2`) establishes a **fundamental structural asymmetry** between the $+c$ and $-c$ boundaries on $m \ge 3$ machines:
1. **Off-Support Collapse of $-c$-Side `PP2` on $m \ge 3$:** On $m = 2$, `-c-PP2(-0.71, -0.70)` is MILP INFEASIBLE (`status == 2`). The instant a **third row** is added (`(-0.71, -0.70, +0.30)`), **even with full weight $d_2 = 1.0$ on the off-support row**, `-c-PP2(0, 1)` becomes **MILP FEASIBLE (`status == 0`)**! Why? On the $+c$ boundary, forbidding row $A$ ($a_A + d_A x_A > c$) forces the job **onto** $A$ regardless of how many off-support rows exist. On the **$-c$ boundary**, forbidding row $A$ ($a_A - d_A(1 - x_A) < -c$) only forbids choosing $A$; any third row $Z$ with $a_Z \ge -(c - 1)$ offers a legal off-support escape that lets **both** $A$ and $H$ rise while dropping $Z$ by at most $-1$.
2. **Loophole (a) Escapes Into the Safe Cube:** Starting from the even stronger $m = 3$ state $a = (-1.18, 0, 0)$ ($\Psi_*(-1.18) = 0.9869 < 1$), appending $x = (0.45, 0.275, 0.275), d = (1, 1, 1)$ followed by **all three** pairwise `-c-PP2` blocks `(0, 1) + (0, 2) + (1, 2)` ($n = 673$, $d_{\text{off}} = 1$) is **MILP FEASIBLE (`status == 0`)** AND escapes **all the way back into the safe cube $[-0.69, 0.69]^3$** (zero extreme rows on either side!).
3. **Loophole (b1) Reachability & Escape Into the Safe Cube:** The state $(-1.15, -0.15, -0.15, -0.15)$ is **existentially reachable** from $(0, 0, 0, 0)$ in 5 columns (4 columns with $x_i = 0.6, d_i = 1, d_{\text{other}} = \eta$ voluntarily assigned to $i$ reach $(-0.40)^4$, followed by the symmetric split; verified `status == 0`). Yet appending all three pairwise `-c-PP2` blocks `(0, 1) + (0, 2) + (0, 3)` ($d_{\text{off}} = 1$) from $(-1.15, -0.15, -0.15, -0.15)$ is **MILP FEASIBLE (`status == 0`)** AND escapes back into $[-0.69, 0.69]^4$!

### 2.2 Theorem 1 (`PROVED OBSTRUCTION`): Sign-Separated Asymmetric Reservoir $(S_+, S_-)$ & Mixed-Sign Immunity

**Theorem 1.** *For $c \ge 1 + \ln 2$ and $a \in [-c, c]^m$ ($m \ge 2$), define the sign-separated reservoirs*
$$
S_+(a) \;:=\; \sum_{i=1}^m \Phi_*(a_i^+), \qquad S_-(a) \;:=\; \sum_{i=1}^m \Phi_*(a_i^-),
$$
*where $\Phi_*(u) = 0$ for $u \le 0$, $\frac{1}{2}(e^u - 1)$ for $u \in [0, \ln 2]$, and $u + \frac{1}{2} - \ln 2$ for $u \ge \ln 2$. Then:*
1. *(Diagnostic Clearance of v5 Loopholes — Not a Universal Safety Proof)* *Every state in Loopholes (a), (b1), and (b2) satisfies $S_+(a) < 1$ and $S_-(a) < \frac{m}{2}$: (a) $S_+ = 0.1749 < 1, S_- = 1.0237 < 1.5$ ($m = 3$) and $1.3237 < 2$ ($m = 4$); (b1) $S_+ = 0 < 1, S_- = 1.1996 < 2$; (b2) $S_+ = 0.4428 < 1, S_- = 0.6069 < 1 < 2.5$. (Note: $(S_+ < 1, S_- < \frac{m}{2})$ is NOT a universal invariant or safety guarantee — see Theorem 2 below.)*
2. *(Mixed-Sign Forced-Chain Algebra on $m = 2$, & Non-Forced Boundary of $\max(S_+, S_-) < 1$)* *From any mixed-sign state $(+a, -b)$ on $m = 2$ with $\max(\Phi_*(a), \Phi_*(b)) < 1$, NO $+c$-side or $-c$-side 2-row forced chain (`PP2`) can ignite (already implied by $\kappa_2 = 1 < 1 + \ln 2$, here verified directly from the $\Phi_*$ algebra). Honest Boundary: unlike forced chains, a non-forced 1-column split CAN break $\max(S_+, S_-) < 1$: from $(+0.27, -1.19)$ [$\max = 0.997 < 1$, $\Psi_* = 1.152 > 1$] with $x = (0.02, 0.98), d = (1, 0.5)$, both branches hit $S_- > 1$; and from $(+1.185, 0)$ [$\Psi_* = 0.992 < 1$] with $x = (0.196, 0.804), d = (0.529, 0.815)$, non-disjoint `col + interleaved 2xPP2` escapes with `status == 0`.*
3. *(Universal Non-Emptiness of $L$)* *Whenever $S_+(a) < 1$ and $S_-(a) < \frac{m}{2}$, every column $(x, d)$ has at least one legal branch ($L \ne \emptyset$).*
4. *(Exact $(m - 1)$-to-$1$ $-c$-Side Forced-Chain Threshold & Monotonicity)* *On $m \ge 2$ machines (with off-support allowed), a $-c$-side column forces a unique move onto partner $Y$ (at $\beta \in [-c, c]$) ONLY when all $m - 1$ other rows $X_1, \dots, X_{m-1}$ simultaneously satisfy $-a_i = h_i > c - 1$ (with supremum partner drop $G = \sum_{i=1}^{m-1} (-\ln(c - h_i))$).*
   - *Every $(m - 1)$-to-$1$ $-c$-side forced chain that can push $\beta$ past $-(c - 1)$ (or trigger a 1-column $-c$ kill) satisfies **$S_-(a) > \frac{m}{2}$**.*
   - *Whenever $S_-(a) < \frac{m}{2}$, every $(m - 1)$-to-$1$ $-c$-side forced chain satisfies **$\Delta S_- \le 0$**.*
5. *(Nonnegative-Sum Step & Max-Row Nonnegativity Lemmas)* *On every column, choosing $r^* = \arg\min_i d_i$ gives $\Delta(\sum_i a_i) = \sum_{i \ne r^*}(d_i - d_{r^*}) x_i \ge 0$ whenever $r^*$ is legal. Starting from $0$, $\max_i a_i \ge 0$ is preserved on every step unless all $m - 1$ other rows are simultaneously $< -(c - 1)$ (requiring $S_- > \frac{m - 1}{2}$).*

*Proof.*
- *(2):* $\Phi_*(a) < 1 \implies a < \frac{1}{2} + \ln 2 \le c - \frac{1}{2} \implies c - a > \frac{1}{2}$, so a $+c$-side chain from $+a$ lifts partner $-b \le 0$ to $-b - \ln(c - a) < \ln 2 \le c - 1$. Symmetrically, $c - b > \frac{1}{2}$ gives $a + \ln(c - b) > -\ln 2 \ge -(c - 1)$.
- *(3):* If some row $i_+$ violates $+c$, then $a_{i_+} > c - 1 \ge \ln 2 \implies \Phi_*(a_{i_+}) > \frac{1}{2}$, so no other row exceeds $c - 1$ and $i_+$ itself is positive (cannot violate $-c$), whence $i_+ \in L$. Otherwise, $L = \emptyset$ requires all $m$ rows to violate $-c$, i.e., $a_i < -(c - 1)$ for all $i$, giving $S_-(a) > m \cdot \frac{1}{2} = \frac{m}{2}$, contradiction.
- *(4):* Let $u_i := c - h_i \in (0, 1]$ ($i = 1, \dots, m - 1$) and $b := (-\beta)^+ \in [0, c - 1)$. First note: if $b > \ln 2$ (possible when $c > 1 + \ln 2$), then ALL $m$ rows ($X_1, \dots, X_{m-1}$ with $h_i > c - 1 > \ln 2$ AND $Y$ with $b > \ln 2$) have $\Phi_* > \frac{1}{2}$, immediately giving $S_-(a) > m \cdot \frac{1}{2} = \frac{m}{2}$! Thus assume $b \le \ln 2$, where $\Phi_*(b) = \frac{1}{2}(e^b - 1)$ and $\frac{1}{2} e^b \le 1$. Pushing $b + \sum_{i=1}^{m-1}(-\ln u_i) > c - 1 \iff \prod_{i=1}^{m-1} u_i < e^{b - (c - 1)} \le \frac{1}{2} e^b \le 1$. Since $\Phi_*(h_i) = c + \frac{1}{2} - \ln 2 - u_i$, minimizing $\sum \Phi_*(h_i)$ maximizes $\sum u_i$ over $u \in (0, 1]^{m-1}$ with $\prod u_i = \frac{1}{2} e^b$, attained at the boundary vertex $u_1 = \frac{1}{2} e^b,\; u_2 = \dots = u_{m-1} = 1$, where
  $$
  S_-(a) \;\ge\; \Bigl(c - \frac{1}{2} e^b + \frac{1}{2} - \ln 2\Bigr) + (m - 2)\frac{1}{2} + \frac{e^b - 1}{2} \;=\; c - \ln 2 + \frac{m - 2}{2} \;\ge\; \frac{m}{2}
  $$
  (with exact cancellation of $\frac{1}{2} e^b$!). Similarly, a 1-column $-c$ kill needs $\sum(-a_i) > mc - (m - 1) \implies S_- > \frac{m}{2} + 1 > \frac{m}{2}$. For monotonicity when $S_-(a) < \frac{m}{2}$ (which forces $b \le \ln 2$ as above): $S_-(a) < \frac{m}{2} \implies \sum_{i=1}^{m-1}(1 - u_i) < 1 - \frac{1}{2} e^b \implies \prod_{i=1}^{m-1} u_i \ge 1 - \sum_{i=1}^{m-1}(1 - u_i) > \frac{1}{2} e^b$. Draining $u_i \to w_i \in [u_i, 1]$ yields $\Delta S_- \le f(w) - f(u)$ where $f(w) := \frac{1}{2} e^b \prod \frac{w_i}{u_i} - \sum w_i$ (using $1$-Lipschitzness of $\Phi_*$ above $\ln 2$), and for every $k$,
  $$
  \frac{\partial f}{\partial w_k} \;=\; \frac{1}{2} e^b \frac{\prod_{i \ne k} w_i}{\prod_{i=1}^{m-1} u_i} - 1 \;\le\; \frac{\frac{1}{2} e^b}{\prod_{i=1}^{m-1} u_i} - 1 \;<\; 0 \;\Longrightarrow\; \Delta S_- \le 0.
  $$
- *(5):* Direct algebra: $\sum_{i \ne r^*} d_i x_i - d_{r^*}(1 - x_{r^*}) = \sum_{i \ne r^*}(d_i - d_{r^*}) x_i \ge 0$; and if $a_k \ge 0$, any $+c$-forced branch $i_+$ satisfies $a_{i_+}' = (a_{i_+} + d_{i_+} x_{i_+}) - d_{i_+} > c - 1 > 0$, while if no $+c$-block exists and some $r \ne k$ has $a_r \ge -(c - 1)$, branch $r$ is legal and gives $a_k' = a_k + d_k x_k \ge 0$. $\square$

### 2.3 Theorem 2 (`PROVED` + `MILP-VERIFIED`): Exact Sharp Boundary of $S_- < \frac{m}{2}$ via Multi-Row $-c$-Side Chains

To keep our epistemic scope completely airtight, we explicitly prove and MILP-certify why $S_- < \frac{m}{2}$ is **not** universally closed under arbitrary non-disjoint single columns on its own:

**Theorem 2.** *On $m \ge 3$ machines at $c \ge 1 + \ln 2$, forbidding a single extreme negative row $X$ at $-h$ ($h > c - 1$) across a **1-to-$(m - 1)$ $-c$-side forced chain** ($d_X = r^{k-j}, x_X = 1 - r, x_i = \frac{r}{m-1}, d_i = 1$ for $i \ne X$) decreases the partner sum $\sum_{i \ne X} a_i$ by supremum drop $-\ln(c - h)$ (approached arbitrarily closely as $k \to \infty$, regardless of which partners the scheduler picks).*
- *Its exact single-row **partner-ignition** threshold to push all $m - 1$ partners below $-(c - 1)$ is*
  $$
  -\ln(c - h) > (m - 1)(c - 1) \;\Longleftrightarrow\; h > c - e^{-(m - 1)(c - 1)}
  \quad\Bigl(= c - 2^{-(m - 1)} \text{ at } c = 1 + \ln 2:\; 1.443147 \text{ for } m = 3;\; 1.568147 \text{ for } m = 4\Bigr),
  $$
  *which lies **far above** Loophole (a)'s $1.11$–$1.18$ and Loophole (b1)'s $1.15$, while sitting **strictly below** $S_- = \frac{m}{2}$ for every $m \ge 3$! (Note: pushing all partners below $-(c - 1)$ is a partner-ignition threshold, NOT a 1-column kill threshold, since $X$ ends near $-(c - 1)$ with slack $\approx 1$.)*
- *Explicit Full Undecomposed HiGHS MILP Kills at $c = 1.6935 > 1 + \ln 2$ ([`verify_milp_v6.py`](code/verify_milp_v6.py), off-support allowed, `status == 2`):*
  - **`m = 3 (-1.40, -1.40, 0)`** ($S_- = 2.41 > 1.5$) under a 2-to-1 $-c$-side forced chain ($n = 120$): **FULL MILP INFEASIBLE (`status == 2`)**!
  - **`m = 3 (-1.662, 0, 0)`** (**$S_- = 1.4689 < \frac{3}{2}$!!**) under a 1-to-2 $-c$-side forced chain ($n = 674$, asymptotic supremum drop $-\ln(1.6935 - 1.662) = 3.458 > 2c = 3.387$; the concrete $n = 674$ chain drops the partner sum by $3.370 < 2c$ and kills via parity since the two partners' difference shifts by $\pm 1$ per column, forcing one partner below $-c$ by odd $t \ge 479$): **FULL MILP INFEASIBLE (`status == 2`)**!

**Target 1C Verdict (`OPEN`):** Breaking $1 + \ln 2$ remains **`OPEN`**. Both v5 loopholes (a) and (b1) escape the tested `3xnegPP` continuations (`status == 0`) due to the $+c/-c$ off-support collapse on $m \ge 3$, and pure $(m-1)$-to-$1$ or $1$-to-$(m-1)$ $-c$-side chains require thresholds ($S_- > \frac{m}{2}$ or $h > c - e^{-(m-1)(c-1)}$) far above Loopholes (a)/(b1); general safety against mixed $k$-to-$(m-k)$ chains or arbitrary non-forced continuations remains **`OPEN`**.

---

## 3. Target 1A — Two Strictly Broader All-3-Rows-Varying Subclasses Proved $\kappa_3 \le \frac{3}{2} < 2$

General $\kappa_3 < 2$, general Support-2 $\kappa_3^{\text{supp-2}} < 2$, and general bounded-ratio $\kappa_3(\rho) < 2$ remain **`OPEN`**. We strictly push past `frontier_v5`'s `1-var` subclass (which froze two rows to constants $d_{1j} \equiv d_1, d_{2j} \equiv d_2$) with **two strictly broader subclasses where ALL THREE rows vary with $j$** — one offline and one **ONLINE (zero lookahead!)** — plus sharp scope obstructions.

### 3.1 Theorem 3 (`PROVED` + `EXACT-RATIONAL`): Proportional-Pair Subclass $\kappa_3^{\text{prop-pair}} \le \frac{3}{2} < 2$

**Theorem 3.** *For every $m = 3$ instance in which Row $0$ has **arbitrary** machine-dependent weights $d_{0j} \in [0, D]$ and Rows $1, 2$ have **column-varying proportional** weights $d_{1j} = \alpha_1 w_j,\; d_{2j} = \alpha_2 w_j$ ($\alpha_1, \alpha_2 \in (0, 1]$, arbitrary $w_j \in (0, D]$), there is a polynomial-time schedule with*
$$
|\Delta_0(t)| \le D, \qquad |\Delta_1(t)| \le \frac{3}{2}\alpha_1 D \le \frac{3}{2} D, \qquad |\Delta_2(t)| \le \frac{3}{2}\alpha_2 D \le \frac{3}{2} D \qquad \forall t = 1, \dots, n.
$$
*Hence $\kappa_3^{\text{prop-pair}} \le \frac{3}{2} < 2$, strictly unifying and generalizing BOTH `frontier_v5` Theorem 4 (Rank-1: $d_{0j} = \alpha_0 w_j$) AND Theorem 5 (1-Varying-Row: $w_j \equiv 1$).*

*Proof.* Normalize $D = 1$.
1. **Stage 1 ($\kappa_2 = 1$ Collapse with Column Weight $w_j$):** Merge $\{1, 2\}$ into $S$ with $x_{Sj} = x_{1j} + x_{2j}$ and weight $d_{Sj} := w_j \in (0, 1]$. By $\kappa_2 = 1$, there exists $y_{0j} \in \{0, 1\}$ ($y_{Sj} = 1 - y_{0j}$) with $|\Delta_0(t)| \le 1$ and $|\Delta_S(t)| \le 1$ for all $t$, where $\Delta_S(t) = A_w(t) + B_w(t) - W_S(t)$, $A_w(t) = \sum_{j=1}^t w_j x_{1j}$, $B_w(t) = \sum_{j=1}^t w_j x_{2j}$, $W_S(t) = \sum_{j \le t, y_{Sj} = 1} w_j$.
2. **Stage 2 (Shrunk Continuous Path + 1D Weighted Prefix Rounding):** At $c = \frac{3}{2}$, keeping $|\tilde{\Delta}_1(t)| = |A_w(t) - M_w(t)| \le \frac{3}{2}$ and $|\tilde{\Delta}_2(t)| = |\Delta_S(t) - \tilde{\Delta}_1(t)| \le \frac{3}{2}$ requires $M_w(t) = \sum_{j \le t, y_{Sj} = 1} w_j y_{1j} \in [L(t), U(t)]$ with $L(t) := A_w(t) - \frac{3}{2} - \min(0, \Delta_S(t))$ and $U(t) := A_w(t) + \frac{3}{2} - \max(0, \Delta_S(t))$. Define the **shrunk** interval $L'(t) := L(t) + \frac{1}{2}$, $U'(t) := U(t) - \frac{1}{2}$. For all $0 \le s \le t \le n$, since $|\Delta_S| \le 1$ and $2c - 1 = 2$:
   $$
   U'(t) - L'(s) \;=\; (A_w(t) - A_w(s)) + (2c - 1) - \max(0, \Delta_S(t)) + \min(0, \Delta_S(s)) \;\ge\; 0,
   $$
   and similarly $(W_S(t) - W_S(s)) - (L'(t) - U'(s)) \ge B_w(t) - B_w(s) \ge 0$, with $L'(t) \le W_S(t)$ and $0 \le U'(t)$. Backward tightening constructs a continuous monotone sequence $M^*(t) \in [L'(t), U'(t)]$ with $0 \le M^*(t) - M^*(t-1) \le W_S(t) - W_S(t-1)$. Finally, online 1D greedy rounding over $j$ with $y_{Sj} = 1$ (set $y_{1j} = 1$ iff $M^*(j) - M_w(j-1) > \frac{1}{2}$) maintains $|M_w(t) - M^*(t)| \le \frac{1}{2}$ (since $w_j \le 1$), whence $M_w(t) \in [L(t), U(t)]$ and $|\Delta_1(t)| \le \frac{3}{2}\alpha_1$, $|\Delta_2(t)| \le \frac{3}{2}\alpha_2$ for all $t$. $\square$

Verified in exact `fractions.Fraction` across **350 hard adversarial instances** (including near-extremal support-2 chains and `frontier_v4` Theorem 3's single-BFS-wall instance) in [`verify_target_1a_subclasses_v6.py`](code/verify_target_1a_subclasses_v6.py).

### 3.2 Theorem 4 (`PROVED` + `EXACT-RATIONAL`): Rank-1-Masked Binary-Weight Subclass $\kappa_3^{\text{masked-bin}} \le \frac{3}{2}$ ONLINE!

**Theorem 4.** *For every $m = 3$ instance with **rank-1-masked binary weights** $d_{ij} = a_i w_j b_{ij}$ ($a_i \in (0, 1]$ fixed per row, $w_j \in (0, D]$ arbitrary per column, and $b_{ij} \in \{0, 1\}$ **completely arbitrary per entry**!) and arbitrary full support-3 columns $x_j \in \Delta_3$, normalizing $\tilde{\Delta}_i(t) := \Delta_i(t) / a_i$ admits an $O(1)$-per-step **ONLINE (zero-lookahead)** trapping algorithm inside the 24-vertex symmetric polytope*
$$
Q_{3/2} \;:=\; \Bigl\{s \in \Bigl[-\frac{3}{2}, \frac{3}{2}\Bigr]^3 \;:\; |s_i + s_j| \le 2 \;\; (\forall i < j),\quad |s_0 + s_1 + s_2| \le \frac{3}{2}\Bigr\},
$$
*proving **$\kappa_3^{\text{masked-bin}} \le \frac{3}{2} < 2$ ONLINE** (strictly generalizing `frontier_v5` Theorem 4, which is $b_{ij} \equiv 1$). Moreover, $(c, p) = (\frac{3}{2}, 2)$ is the **exact sharp minimum** of the symmetric polytope family $\{|s_i| \le c, |s_i + s_j| \le p, |\sum s_i| \le a\}$.*

*Proof.* Normalize $D = 1$. By convexity of $Q_{3/2}$, if $s \in Q_{3/2}$ and $s + \delta \in Q_{3/2}$ for $w_j = 1$, then $s + w_j \delta = (1 - w_j)s + w_j(s + \delta) \in Q_{3/2}$ for every $w_j \in (0, 1]$. Thus it suffices to prove 1-step invariance for $w_j = 1$ across all four sizes of $S := \{i : b_{ij} = 1\}$, writing $\sigma := s_0 + s_1 + s_2$:
- **$|S| = 0$:** $s' = s \in Q_{3/2}$.
- **$|S| = 1$ (WLOG $S = \{0\}$):** $s_0' = s_0 + \delta$ with $\delta \in \{-(1 - x_0), +x_0\}$ ($s_1, s_2$ unchanged). The four constraints keep $\delta \in [L_0, U_0]$ with $0 \in [L_0, U_0]$. One of $\{-(1 - x_0), +x_0\}$ lies in $[L_0, U_0]$ iff $U_0 - L_0 \ge 1$. Checking all upper/lower pairs using $|s_i| \le \frac{3}{2}, |s_i + s_j| \le 2, |\sigma| \le \frac{3}{2}$: the two tightest gaps are $(\frac{3}{2} - s_0) - (-\frac{3}{2} - \sigma) = 3 + (s_1 + s_2) \ge 3 - 2 = 1$ and $(2 - s_0 - s_1) - (-2 - s_0 - s_2) = 4 + (s_2 - s_1) \ge 4 - 3 = 1$ (all other pairs have gap $\ge 2$). *(Sharpness for arbitrary $a > 0$: the $|S| = 1$ pair gap forces $2p - 2c \ge 1$, while for $|S| = 2$ on $(s_0, c, c - 1 + \varepsilon)$ keeping $v_1 \le c$ and $v_1 + s_2 \le p$ forces $p \le 2c - 1$ for every $a$; combining $2p - 2c \ge 1$ with $p \le 2c - 1$ gives $2c \ge 3 \implies c \ge \frac{3}{2}$ and $p = 2$ uniquely!)*
- **$|S| = 3$ ($b = (1, 1, 1)$):** $\sigma' = \sigma \in [-\frac{3}{2}, \frac{3}{2}]$. Let $v_i := s_i + x_i$ ($\sum v_i = \sigma + 1$) and pick $r^* = \arg\max_i v_i$ (with $\{j, k\} = \{0, 1, 2\} \setminus \{r^*\}$):
  - $s'_{r^*} = v_{r^*} - 1 \in [\frac{\sigma - 2}{3}, s_{r^*}] \subseteq [-\frac{7}{6}, \frac{3}{2}] \subset [-\frac{3}{2}, \frac{3}{2}]$;
  - $s'_j = v_j \ge s_j \ge -\frac{3}{2}$, and $2 v_j \le v_{r^*} + v_j = (s_{r^*} + s_j) + (x_{r^*} + x_j) \le 2 + 1 = 3 \implies v_j \le \frac{3}{2}$;
  - $s'_j + s'_k \in [s_j + s_k,\; \frac{2}{3}(\sigma + 1)] \subseteq [-2, \frac{5}{3}] \subset [-2, 2]$;
  - $s'_{r^*} + s'_j = (s_{r^*} + s_j) - x_k \le 2$, and $2(v_{r^*} + v_j) \ge (v_{r^*} + v_j) + (v_k + v_j) = (\sigma + 1) + v_j \ge -\frac{3}{2} + 1 - \frac{3}{2} = -2 \implies s'_{r^*} + s'_j = v_{r^*} + v_j - 1 \ge -2$.
- **$|S| = 2$ (WLOG $S = \{0, 1\}$):** Let $v_0 = s_0 + x_0, v_1 = s_1 + x_1$ ($s'_2 = s_2$). If $r = 2$ (off-mask: $(v_0, v_1, s_2)$ with $\sigma' = \sigma + 1 - x_2$) lies in $Q_{3/2}$, pick $r = 2$. Otherwise, at least one of the 6 upper bounds fails for $r = 2$; pick $r^* = \arg\max(v_0, v_1)$ (WLOG $v_0 \ge v_1$, so $r = 0$: $(v_0 - 1, v_1, s_2)$ with $\sigma' = \sigma - x_2$). All upper bounds hold automatically: $v_0 - 1 \le s_0 \le \frac{3}{2}$, $v_1 \le \frac{1}{2}(v_0 + v_1) \le \frac{3}{2}$, $(v_0 - 1) + v_1 = s_0 + s_1 - x_2 \le 2$, $(v_0 - 1) + s_2 \le s_0 + s_2 \le 2$, $\sigma - x_2 \le \frac{3}{2}$, and $v_1 + s_2 \le \frac{1}{2}(v_0 + v_1) + s_2 = \frac{1}{2}(\sigma + s_2 + 1 - x_2) \le \frac{1}{2}(\frac{3}{2} + \frac{3}{2} + 1) = 2$. All lower bounds follow directly from whichever of the 4 trigger inequalities failed for $r = 2$:
  - (T1) $\sigma + 1 - x_2 > \frac{3}{2} \implies \sigma - x_2 > \frac{1}{2}$, $v_0 \ge \frac{1}{2}(\sigma - s_2 + 1 - x_2) > 0$, $(v_0 - 1) + s_2 = (\sigma - x_2) - v_1 > -1$;
  - (T2) $v_0 > \frac{3}{2}$ (implied if $v_1 > \frac{3}{2}$) $\implies v_0 - 1 > \frac{1}{2}$, $(v_0 - 1) + v_1 > -1$, $(v_0 - 1) + s_2 > -1$, $\sigma - x_2 = (v_0 - 1) + (s_1 + s_2 + x_1) > \frac{1}{2} - 2 = -\frac{3}{2}$;
  - (T3) $v_0 + v_1 > 2 \implies v_0 > 1$, $v_0 - 1 > 0$, $(v_0 - 1) + v_1 > 1$, $(v_0 - 1) + s_2 > -\frac{3}{2}$, $\sigma - x_2 > -\frac{1}{2}$;
  - (T4) $v_0 + s_2 > 2$ (implied if $v_1 + s_2 > 2$) $\implies v_0 > \frac{1}{2}$, $v_0 - 1 > -\frac{1}{2}$, $(v_0 - 1) + s_2 > 1$, $(v_0 - 1) + v_1 > -\frac{1}{2} - \frac{3}{2} = -2$, $\sigma - x_2 > -\frac{1}{2}$. $\square$

Verified in exact `fractions.Fraction` on ALL 24 exact vertices of $Q_{3/2}$ ($\times 8$ masks $\times 28$ simplex points) AND across **400 adversarial online trials** ($n = 40$) in [`verify_target_1a_subclasses_v6.py`](code/verify_target_1a_subclasses_v6.py).

### 3.3 Proposition 5 (`PROVED OBSTRUCTION` + `EXACT-RATIONAL`): Sharp Scope Obstructions for General Support-2 & Bounded-Ratio $d_{ij} \in [\rho, 1]$

1. **Star Support-2 Equivalence:** Both `frontier_v4` Theorem 1 ($\kappa_3 \ge 1.221604$) AND `frontier_v4` Theorem 3 (universal convex-body single-BFS wall at $c < 2$) ALREADY lie inside the 2-edge **Star Support-2** subclass (using only edges $\{0, 1\}$ and $\{0, 2\}$, never $\{1, 2\}$). Thus proving $\kappa_3^{\text{supp-2}} < 2$ remains **`OPEN`** and essentially captures the full difficulty of general $\kappa_3 < 2$.
2. **Bounded-Ratio Single-BFS Breakdown at Arbitrary $\rho = 1 - \delta$:** Even when $d_{ij} \in [1 - \delta, 1]$ for arbitrarily small $\delta > 0$, single-BFS box trapping on $[-c, c]^3$ STILL fails for ALL $c < 2$: on the 3-column Star Support-2 instance `Col 1: x=(1-eps, eps, 0), d=(1, 1, 1)`, `Col 2: x=(1-eps, 0, eps), d=(1, 1, 1)`, `Col 3: x=(eps-tau, 1-eps+tau, 0), d=(1, 1-delta, 1)` (trivial kernel at $t = 3$ since $d_{1,1} = 1 \ne 1 - \delta = d_{1,3}$), completion $y = (1, 2, 0)$ violates $\Delta_0(2) = 2(1 - \varepsilon) > c$ at $t = 2$ yet re-enters $(-1, 1)^3 \subset [-c, c]^3$ at $t = 3$ (verified in exact `Fraction` in [`verify_target_1a_subclasses_v6.py`](code/verify_target_1a_subclasses_v6.py)). Thus general offline $\kappa_3(\rho) < 2$ for $\rho \in (0, 1)$ remains **`OPEN`**.

---

## 4. Target 1B — Exact Crossover $c = 2 e^{-(c-1)}$, Completed Ladder ($m = 6, 9, 10, 11, 12$), and Multi-Column Cleanup Barrier

### 4.1 Theorem 6 (`PROVED`): Exact Crossover $c_{\text{cross}} = 2 e^{-(c-1)} \approx 1.37482253$ & Complete $m = 6$ Verdict

Let $E_0(c) := e^{-(c - 1)}$ and $E_1(c) := e^{2 - 2c}$.

**Theorem 6.** *Compare the two 4-row subtrees rooted at $X$ (using 3 fresh helper rows):*
- *`Split1L(PP1, PP1)` (1-level forced chain $X \to Y$ + split $K$ + two fresh `PP1` leaves) requires $X > c - 1$ (so gap $\le 1$) and achieves killable gap $G_{\text{Split1L}}(c) = \min\bigl(1,\; \exp(2 E_0(c) - c)\bigr)$.*
- *`DirSplit(PP1, PP1)` (transfer $J$ into $X$ killed by `PP1`, then final `PP1` on $X$) requires no 1-level chain and achieves gap $G_{\text{Dir}}(c) = 1 + (2 E_0(c) - c)$.*

*Let $c_{\text{cross}} \approx \mathbf{1.3748225282}$ be the unique root of $c = 2 e^{-(c - 1)}$ (where $u(c) := 2 E_0(c) - c = 0$):*
- *For $c < c_{\text{cross}}$ ($u > 0$): $G_{\text{Split1L}}(c) = 1 < 1 + u = G_{\text{Dir}}(c)$, so linear transfer strictly beats binary splitting.*
- *For $c > c_{\text{cross}}$ ($u < 0$): $G_{\text{Split1L}}(c) = e^u > 1 + u = G_{\text{Dir}}(c)$, so binary splitting strictly beats linear transfer!*

*Exhaustive DP over the cleaned-helper binary-tree + linear-transfer grammar on $m = 6$ ([`verify_target_1b_ladder_m6_to_m12.py`](code/verify_target_1b_ladder_m6_to_m12.py)) confirms **$m = 6$ cannot beat `frontier_v2`'s $c_6^{\mathrm{v2}} \approx 1.3625595433$** within this grammar (precisely because $1.362560 < 1.374823 = c_{\text{cross}}$!).* $\square$

### 4.2 Theorem 7 (`PROVED` + `EXACT-RATIONAL`): Completed Ladder for $m = 9, 10, 11, 12$ & General $m = 4q \ge 8$ Closed Form

Above $c_{\text{cross}} \approx 1.374823$, replacing 2-row `PP1` blocks by 4-row `Split1L(PP1, PP1)` blocks (gap $G_1(c) := \exp(2 E_0(c) - c)$) and combining with cleaned-helper subtrees lifts **$m = 9, 10, 11, 12$** strictly above all prior `v2`/`v4`/`v5` bounds (completing the ladder alongside `frontier_v5`'s $m = 4, 5, 7, 8$; the certificates in `verify_target_1b_ladder_m6_to_m12.py` are structured per-block exact-`Fraction` verifications accounting for all off-support $\eta$-drift):

| $m$ | Prior Best (`v2`/`v4`) | New `frontier_v6` Bound | Gain | Exact Analytic Equation & Verified Architecture | Structured Exact `Fraction` Rung |
|---:|---:|---:|---:|---|---|
| $6$ | $1.36255954$ | $1.36255954$ | $0$ | $e^{-(c-1)} - (c-1) = \frac{1}{3}$ (optimal below $c_{\text{cross}} = 1.374823$!) | `> 1.355` (`frontier_v2`) |
| **$9$** | $1.41528315$ | **$1.42211386$** | **$+0.006831$** | $2c - 1 = G_1(c) + \exp\bigl(E_0 + \exp(E_0 + E_1 - c) - c\bigr)$ (`K_0` into cleaned `Split1L` + depth-2 asymmetric BT reusing $A$) | **$\kappa_9 > \mathbf{1.419}$** ($n = 27{,}761$) |
| **$10$** | $1.44245637$ | **$1.44558693$** | **$+0.003131$** | $3c - 2 = E_0(c) + 2 G_1(c)$ ($J_0$ + two 4-row `Split1L` transfers + fresh `PP1(B, R_0)` — **ZERO cleanup!**) | **$\kappa_{10} > \mathbf{1.444}$** ($n = 67{,}288$) |
| **$11$** | $1.44245637$ | **$1.44950184$** | **$+0.007045$** | $3c - 2 = 2 G_1(c) + \exp(E_0 + E_1 - c)$ ($J_0$ + two 4-row `Split1L` transfers + 3-row cleaned-helper `Split1L`) | **$\kappa_{11} > \mathbf{1.4465}$** ($n = 98{,}041$) |
| **$12$** | $1.46283182$ | **$1.46971106$** | **$+0.006879$** | $G_1(c) - (c - 1) = \frac{1}{3}$ ($J_0$ + two 4-row `Split1L` transfers + final 4-row `Split1L` — **ZERO cleanup!**) | **$\kappa_{12} > \mathbf{1.467}$** ($n = 42{,}687$) |

**General $m = 4q \ge 8$ Closed-Form Depth-1 Binary-Tree Ladder (`PROVED`):** *For every multiple of four $m = 4q \ge 8$, $\kappa_{4q} \ge c_{4q}^{(1)}$, the unique root of*
$$
\exp\!\bigl(2 e^{-(c - 1)} - c\bigr) - (c - 1) \;=\; \frac{4}{m},
$$
*strictly improving `frontier_v2`'s $e^{-(c-1)} - (c-1) = \frac{2}{m}$ for every $m = 4q \ge 8$ (recovering `frontier_v5`'s $m = 8$ at $q = 2$, yielding new $m = 12$ at $q = 3$, and converging as $q \to \infty$ to $c_\infty^{(1)} \approx \mathbf{1.6022470800} > 1 + W(1) \approx 1.56714329$).*
*Proof.* Partition the $4q$ rows into $q - 1$ disjoint 4-row transfer blocks $T_1, \dots, T_{q-1}$ plus one final 4-row block $T_q$ containing accumulator $B$. For each $k = 1, \dots, q - 1$, column $J_k$ splits $(1 - p, p)$ between the root $X_k$ of $T_k$ and $B$ (weight $1$ on $\{X_k, B\}$, $\eta$ elsewhere): whenever $1 - p > c - G_1(c) \iff p < G_1(c) - (c - 1)$, running `Split1L(PP1, PP1)` on $T_k$ kills every branch $J_k \not\to X_k$ (including off-support), forcing $J_k \to X_k$ and adding $+p - O(n\eta)$ to $B$. After all $q - 1$ transfers, $B$ sits at $(q - 1)p - O(n\eta)$, which is killed by `Split1L(PP1, PP1)` on $T_q$ whenever $(q - 1)p > c - G_1(c)$. An admissible $p > 0$ exists iff $(q - 1)(G_1(c) - (c - 1)) > c - G_1(c) \iff q(G_1(c) - (c - 1)) > 1 \iff G_1(c) - (c - 1) > \frac{1}{q} = \frac{4}{m}$. $\square$

### 4.3 Theorem 8 (`PROVED OBSTRUCTION` + `MILP-VERIFIED`): Universal Multi-Column Decoupled Cleanup Barrier & Coupled $m = 3$ Probe

**Theorem 8.** *Fix any $c \in (1, 2)$ and suppose a modulo-$1$ helper row $A$ starts in $S_0 = \{a \in [-c, c] : a \equiv \delta \pmod 1\}$. Then:*
1. *(Universal Multi-Column Decoupled Cleanup Barrier — Closes `frontier_v5` Remark 3!)* *For **ANY** finite sequence of $k \ge 1$ decoupled cleanup columns $Z_1, \dots, Z_k$ touching $A$ with arbitrary weights $d_j \in (0, 1]$ and splits $x_j \in [0, 1]$ (and weight $\eta \to 0$ on all other rows), there ALWAYS exists a legal assignment $(y_1, \dots, y_k) \in \{0, 1\}^k$ from $a^{(0)} := \min S_0 \in [-c,\; 1 - c)$ that stays in $[-c, c]$ at every step AND ends at $a^{(k)} \le 1 - c$!*
   *Proof.* Inductively maintain $a^{(j)} \in [-c,\; 1 - c]$ (which has width $(1 - c) - (-c) = 1$). At step $j$, $a_- := a^{(j-1)} - d_j(1 - x_j) \le 1 - c$ and $a_+ := a^{(j-1)} + d_j x_j \ge -c$ satisfy $a_+ - a_- = d_j \le 1$. Thus if $a_- < -c$ then $a_+ = a_- + d_j < 1 - c$ (so $a_+ \in [-c, 1 - c]$); otherwise $a_- \in [-c, 1 - c]$. $\square$
2. *(Coupled `{B, A}` Cleanup & Support-3 $m = 3$ Probe at $c = 1.225 > 1.221604$)* *Exhaustive grid search finds coupled columns on $\{B, A\}$ (e.g. $\delta = 0.75, x = (0.30, 0.70, 0), d = (0.75, 1, \eta)$) pushing every individual branch into a `PP2`-explosive state — yet the two surviving branches from $A = -0.25$ (`(0.048, +0.45)` vs `(+0.798, -0.55)`) require opposite ping-pong orientations (`A -> B` vs `B -> A`). HiGHS MILP ([`verify_milp_v6.py`](code/verify_milp_v6.py)) confirms `A = -0.25` escapes `Z + interleaved` (`status == 0`) AND its `Z -> B` survivor `(0.048, +0.45)` steers through `pp_BA` cleanly into $[-0.22, 0.22]^2 \subset [-(c-1), c-1]^2$ (`status == 0`), where $\kappa_2 = 1$ escapes all subsequent 2-row continuations. Beating $\kappa_3 \ge 1.221604$ remains **`OPEN`**.*

---

## 5. Updated Programme Bounds & Remaining Open Frontier

| Quantity | Prior (`frontier_v5`) | Updated (`frontier_v6`) | Status |
|---|---|---|---|
| $\kappa_2$ | $= 1$ | $= 1$ | **PROVED** |
| $\kappa_3$ | $[1.221604,\; 2]$ (`rank-1 <= 1`, `1-var <= 3/2`) | $[1.221604,\; 2]$ (**`prop-pair <= 3/2`**, **`masked-bin <= 3/2` ONLINE**) | **OPEN** (two all-3-rows-varying subclasses PROVED $\le 3/2$!) |
| $\kappa_4, \kappa_5$ | $[1.292151, 3]$, $[1.329065, 4]$ | $[1.292151, 3]$, $[1.329065, 4]$ | **UNCHANGED** |
| $\kappa_6$ | $[1.362560,\; 5]$ | $[1.362560,\; 5]$ (DP-optimal below $c_{\text{cross}} = 1.374823$) | **OPEN** (crossover PROVED!) |
| $\kappa_7, \kappa_8$ | $[1.383681, 6]$, $[1.413393, 7]$ | $[1.383681, 6]$, $[1.413393, 7]$ | **UNCHANGED** |
| **$\kappa_9$** | $[1.415283,\; 8]$ | **$[1.422114,\; 8]$** (`> 1.419` exact `Fraction` certified!) | **TIGHTENED** ($+0.00683$!) |
| **$\kappa_{10}$** | $[1.442456,\; 9]$ | **$[1.445587,\; 9]$** (`> 1.444` exact `Fraction` certified!) | **TIGHTENED** ($+0.00313$!) |
| **$\kappa_{11}$** | $[1.442456,\; 10]$ | **$[1.449502,\; 10]$** (`> 1.4465` exact `Fraction` certified!) | **TIGHTENED** ($+0.00705$!) |
| **$\kappa_{12}$** | $[1.462832,\; 11]$ | **$[1.469711,\; 11]$** (`> 1.467` exact `Fraction` certified!) | **TIGHTENED** ($+0.00688$!) |
| $\kappa$ | $[1 + \ln 2,\; \infty]$ | $[1 + \ln 2,\; \infty]$ (v5 loopholes (a) & (b) ESCAPE; asymmetric reservoir $(S_+ < 1, S_- < m/2)$ & sharp $c - 2^{-(m-1)}$ boundary PROVED) | **OPEN** |

---

## 6. Verification Commands

All results in this report are reproduced cleanly (exit code `0`) by:

```powershell
python detector-chains\frontier_v6\code\verify_target_1c_asymmetric_reservoir.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python detector-chains\frontier_v6\code\verify_target_1a_subclasses_v6.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python detector-chains\frontier_v6\code\verify_target_1b_ladder_m6_to_m12.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python detector-chains\frontier_v6\code\verify_milp_v6.py; if ($LASTEXITCODE -ne 0) { exit 1 }
```
