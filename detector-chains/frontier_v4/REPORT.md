# Frontier v4: $\kappa_3 \ge 1.221604$ via Weight-1-Preserving Cleanup, Odd-$m$ Ladder, Universal Single-BFS & Hull Walls, and the Non-Fresh `PP2` Potential $\Phi_*$ at $1 + \ln 2$

**Date:** 29 November 2026  
**Scope:** Builds directly on `chairman-small-rows/`, `detector-chains/frontier_next/`, `detector-chains/frontier_v2/`, and `detector-chains/frontier_v3/` in an isolated subdirectory without modifying any existing committed files. Every theorem, obstruction, and certificate carries strict epistemic labels (`PROVED`, `EXACT-RATIONAL`, `MILP-VERIFIED`, `OBSTRUCTION`, `NUMERICAL`, `OPEN`) and standalone verifiers in [`code/`](code/).

---

## 1. Executive Summary

Recall that for a fractional assignment $x \in [0, 1]^{m \times n}$ ($\sum_{i=1}^m x_{ij} = 1$) and machine-dependent weights $d \in (0, D]^{m \times n}$ (normalized to $D = 1$, non-negative for upper bounds),
$$
\Delta_i(t) = \sum_{j=1}^t d_{ij}(x_{ij} - y_{ij}), \qquad
\kappa_m = \sup_{m\text{-row instances}} \min_y \max_{i, t} \frac{|\Delta_i(t)|}{D}, \qquad
\kappa = \sup_{m \ge 1} \kappa_m,
$$
where $y \in \{0, 1\}^{m \times n}$ ($\sum_{i=1}^m y_{ij} = 1$) allows arbitrary **off-support** assignments.

| Frontier Target | Prior Best (`frontier_v3`) | This Work (`frontier_v4`) | Epistemic Status & Verifier |
|---|---|---|---|
| **Target 1B:** $\kappa_3$ lower bound & Odd-$m$ Ladder | $\kappa_3 \ge 1.10172066$ (dirty helper $A \ge -c$); odd-$m$ bounds only via $\kappa_{m-1}$ | **$\kappa_3 \ge 1.2216035722$** ($2c - 1 = e^{-(c-1)} + e^{2-2c}$, more than **doubling** $\kappa_3 - 1$ from $0.1017$ to $0.2216$!) via **Weight-1-Preserving `PP1` + Modulo-1 Cleanup $Z_1$** ($A \ge 1 - c$). Extends to **Odd-$m$ Cleaned-Helper Ladder**: **$\kappa_5 \ge 1.323562$**, **$\kappa_7 \ge 1.379893$**, **$\kappa_9 \ge 1.415283$**! | **PROVED** (Theorems 1–2) + **EXACT-RATIONAL** (`kappa_3 > 1.215`, `kappa_5 > 1.315`, `kappa_7 > 1.375`, [`verify_kappa3_and_odd_m_ladder.py`](code/verify_kappa3_and_odd_m_ladder.py)) + **MILP-VERIFIED** (off-support allowed, [`verify_milp_v4.py`](code/verify_milp_v4.py)) |
| **Target 1A:** Beating $\kappa_m \le m - 1$ ($\kappa_3 < 2$) | $\kappa_m \le m - 1$; $L_\infty$-cube BFS-box trapping sharp at $m - 1$; $0 \notin \mathrm{conv}(R_3)$ at $c = 1$ | **Still OPEN** ($1.221604 \le \kappa_3 \le 2$); **three sharp new obstructions**: (i) **NO** arbitrary **convex** body / polytope / zonotope / truncated cube $Q \subseteq [-c, c]^m$ ($0 \in \mathrm{int}(Q)$) satisfies single-BFS trapping for $c < m - 1$; (ii) **$0 \in \mathrm{conv}(R_t)$ fails** for ALL $c < 1 + W(1) \approx 1.567143$ on $m = 3$ (with proved non-empty $R_n$, and on general $m$ no schedule with $\Delta_B \le 0$ survives below $1 + \ln 2$); (iii) abstract 1-step closure of Relaxed-BFS ($z \in \mathrm{conv}(S_t)$) fails on an explicit 5-vertex abstract set system $S_3$, yet passes **100% of 1,050+ adversarial trials** on $m = 3$ ($c \ge 1.60$) and $m = 4$ ($c \ge 2.00$). | **PROVED OBSTRUCTIONS** (Theorems 3–4, Prop. 5(a)) + **EXACT-RATIONAL** + **MILP-VERIFIED** ($0 \notin \mathrm{conv}(R_n)$ at $c = 1.45, 1.50$) + **NUMERICAL** ([`verify_target_1a_obstructions_and_relaxed_bfs.py`](code/verify_target_1a_obstructions_and_relaxed_bfs.py)) |
| **Target 1C:** Non-fresh `PP2` attack on $1 + \ln 2 \approx 1.693147$ | Barrier $E(a)$ ruled out fresh-partner chains & single-row `PP1`, leaving non-fresh `PP2` loophole $(0.95, 0.43)$ open | **Still OPEN** ($\kappa \ge 1 + \ln 2$ unbroken); closes the **single-path & disjoint-split non-fresh `PP2` loophole** (including $(0.95, 0.43)$) via universal parameter-free piecewise-$C^1$, convex, $1$-Lipschitz potential $\Phi_*(a)$ covering **arbitrary support-$q$ non-fresh forced chains** ($\beta_r \in (-c, c)$) AND excluding EVERY `PP2`-explosive pair; plus **unconditional 2-row safe-square escape** via $\kappa_2 = 1$ for ALL non-disjoint 2-row continuations from $(a_0, b_0) \in [-(c-1), c-1]^2$ *(non-disjoint $\ge 3$-row splits and $L = \emptyset$ lower-side interactions remain OPEN)*. | **PROVED OBSTRUCTIONS** (Theorems 6–7) + **EXACT-RATIONAL** + **MILP-VERIFIED** ([`verify_target_1c_nonfresh_pp2_barrier.py`](code/verify_target_1c_nonfresh_pp2_barrier.py), [`verify_milp_v4.py`](code/verify_milp_v4.py)) |

---

## 2. Target 1B — Pushing $\kappa_3$ from $1.101721$ to $1.221604$ & the Odd-$m$ Cleaned-Helper Ladder

### 2.1 Key Discovery: Weight-1-Preserving Ping-Pong (`w1_pp1`) + Modulo-1 Cleanup $Z_1$

Why did `frontier_v2` Theorem 1 stall at $\kappa_3 \ge 1.10172066$ (solving $2c - 1 = e^{-(c-1)} + e^{1 - 2c}$), far below the $m = 4$ bound $c_4^* = 1.26624861$?
In `frontier_v2`, Block 1 ran a standard multi-level ping-pong `PP1` on $\{H, A\}$, which used fractional weights $d_A = r^{k-j} < 1$ on even levels ($A \to H$). On the surviving branch ($J_0 \to B, J_1 \to H$), this destroyed the modulo-$1$ congruence of row $A$, forcing Block 2 to assume worst-case helper pollution $A \ge -c$ (requiring $c - p_1 < e^{1 - 2c}$).

We eliminate this entire loss with a single structural insight: **even levels ($A \to H$) of `PP1` do not need fractional weights at all!**

**Lemma 1 (Weight-1-Preserving Ping-Pong, `PROVED`).** *Fix $c > 1$ and initial heights $(H, A) = (h_0, 0)$ with $h_0 > c - e^{-(c-1)}$. Consider the modified 2-row ping-pong `w1_pp1` on $\{H, A\}$ in which:*
- *Every **odd level** ($2r + 1$, direction $H \to A$) is a full geometric chain of depth $k$ (`frontier_v2` Lemma A) with weights $d_H = r^{k-j} \in (0, 1]$ on $H$, **$d_A \equiv 1$** on $A$, and $d_{\text{other}} = \eta$;*
- *Every **even level** ($2r + 2$, direction $A \to H$) is a **single weight-$(1, 1)$ column** ($d_A = 1$, $d_H = 1$, $d_{\text{other}} = \eta$) with split $x_A = c - A_{\text{cur}} \in (0, 1)$ and $x_H = 1 - x_A$.*

*Then:*
1. *(Zero Threshold Loss)* *On any schedule starting at $(h_0, 0)$, the gap sequence $u_{2r+1} := c - A_{2r+1}$ obeys the **same contraction recurrence per odd level** as full ping-pong (requiring roughly twice as many levels since even levels copy $A$ onto $H$): $u_1 = c + \ln(c - h_0) < 1$ and $u_{2r+1} = 1 + \ln u_{2r-1}$ as $k \to \infty$, exploding past $c$ in finitely many levels for **every** $h_0 > c - e^{-(c-1)}$.*
2. *(Exact Modulo-$1$ Preservation Under ALL Assignments)* *Because **every** column of `w1_pp1` has $d_A = 1$, under every possible assignment—to $H$, to $A$, or **off-support** to any other row—row $A$ changes by $+(1 - x_j)$ or $-x_j = (1 - x_j) - 1$ on odd levels, and by $+x_A$ or $-(1 - x_A) = x_A - 1$ on even levels. Hence on **every** schedule, $\Delta_A$ changes by a fixed design constant $C_A \pmod 1$ independent of the schedule!*

*Proof.* After odd level $2r + 1$, $H$ drains to $c - 1$ and $A$ rises to $A_{2r+1} = (c - 1) - \ln(c - H_{2r})$ (with $A_1 = -\ln(c - h_0)$). Since $u_1 = c - A_1 < 1$, we have $A_{2r+1} > c - 1$ inductively, so $x_A = c - A_{2r+1} \in (0, 1)$. On even level $2r + 2$, any assignment other than $A$ (including off-support) pushes $A$ to $A_{2r+1} + x_A = c$; assigning to $A$ drains $A$ to $A_{2r+1} - (1 - x_A) = c - 1$ and lifts $H$ from $c - 1$ to $(c - 1) + (1 - x_A) = A_{2r+1}$, copying $A$'s exact height onto $H$! Thus odd level $2r + 3$ starts from $(H, A) = (A_{2r+1}, c - 1)$, giving $u_{2r+3} = c - ((c - 1) - \ln u_{2r+1}) = 1 + \ln u_{2r+1}$, which strictly decreases past $0$ in finitely many levels. Modulo-$1$ invariance of $A$ is immediate from $d_A \equiv 1$. $\square$

**Lemma 2 (Generalized Modulo-$1$ Helper Cleanup for $c \in (1, 3/2)$, `PROVED`).** *Fix $c \in (1, 3/2)$ and suppose row $A$ satisfies $\Delta_A \equiv C_A \pmod 1$ (up to $\pm \varepsilon_{\eta}$ with $\varepsilon_{\eta} = O(n\eta)$) on every legal schedule in $[-c, c]^m$. Appending at most one shift column $Z_{\mathrm{shift}}$ on $\{H, A\}$ with weights $(\eta, 1)$ (so $\delta := C_A' \bmod 1 \in (c - 1 + \gamma,\; 2 - c - \gamma)$ is non-empty for $c < 3/2$), followed by one cleanup column $Z_1$ on $\{H, A\}$ with weights $(\eta, 1)$ and split $x_H = x_c := c + \delta - 1 + \varepsilon_{\mathrm{clean}} \in (0, 1)$, $x_A = 1 - x_c$, guarantees that on **every** surviving schedule (including off-support assignments of $Z_{\mathrm{shift}}, Z_1$):*
$$
\Delta_A^{\mathrm{after}} \;\ge\; 1 - c - \varepsilon_{\mathrm{clean}} - O(n\eta).
$$

*Proof.* Because $\delta \in (c - 1 + \gamma, 2 - c - \gamma)$, we have $\delta - 2 < -c$ and $\delta + 1 > c$, so the **only** two legal values of $A \equiv \delta \pmod 1$ inside $[-c, c]$ are $A_{\mathrm{low}} = \delta - 1$ and $A_{\mathrm{high}} = \delta$ (up to $O(n\eta)$). On $Z_1$, assigning $Z_1 \to A$ shifts $A$ by $-x_c$, while assigning $Z_1 \to H$ or off-support shifts $A$ by $+(1 - x_c)$. From $A_{\mathrm{low}} = \delta - 1$, $Z_1 \to A$ pushes $A$ to $\delta - 1 - x_c = -c - \varepsilon_{\mathrm{clean}} < -c$ (illegal), forcing $Z_1 \not\to A$ and lifting $A$ to $(\delta - 1) + (1 - x_c) = 1 - c - \varepsilon_{\mathrm{clean}}$. From $A_{\mathrm{high}} = \delta$, $Z_1 \to A$ lands at $\delta - x_c = 1 - c - \varepsilon_{\mathrm{clean}}$ and $Z_1 \not\to A$ lands at $2 - c - \varepsilon_{\mathrm{clean}} > 1 - c - \varepsilon_{\mathrm{clean}}$. $\square$

### 2.2 Theorem 1 (`PROVED`): $\kappa_3 \ge 1.2216035722$

**Theorem 1.** *Let $c_3^{\mathrm{new}} \approx \mathbf{1.2216035722}$ be the unique root of*
$$
2c - 1 \;=\; e^{-(c - 1)} + e^{2 - 2c}.
$$
*Then $\kappa_3 \ge c_3^{\mathrm{new}}$ (improving on `frontier_v2`'s $1.1017206620$ by $+0.11988$, more than doubling $\kappa_3 - 1$).*

*Proof.* Work on three rows $\{B, A, H\}$ at any budget $c \in (1, c_3^{\mathrm{new}})$:
1. **Zero-pollution split $J_0$ on $\{B, A\}$:** weights $(1, \eta)$, splits $(u, 1 - u)$ with $u = 1 - \delta_0$.
2. **Block 1 ($J_1$ + `w1_pp1` + cleanup $Z_{\mathrm{shift}}, Z_1$):** place $J_1$ on $\{B, H\}$ with weights $(1, 1)$ and splits $(p_1, 1 - p_1)$, followed by `w1_pp1` on $\{H, A\}$ (Lemma 1) and modulo-$1$ cleanup on $A$ (Lemma 2). Whenever $p_1 < 1 - c + e^{-(c-1)}$, `w1_pp1` forces $J_1 \to H$ in all three branches of $J_0$. Choosing $u + p_1 > c$ kills $J_0 \not\to B$ immediately. The sole surviving branch ($J_0 \to B, J_1 \to H$) exits Block 1 with $\Delta_B = p_1 - \delta_0 - O(n\eta)$ and (by Lemma 2) **$\Delta_A \ge 1 - c - \varepsilon_{\mathrm{clean}} - O(n\eta)$**.
3. **Block 2 (Cleaned-Helper `PP2` directly on $\{B, A\}$):** Level 1 ($B \to A$) lifts $A$ from $\ge 1 - c$ to $\ge (1 - c) - \ln(c - p_1)$, which ignites `PP2` past $c$ whenever $(1 - c) - \ln(c - p_1) > c - 1 \iff c - p_1 < e^{2 - 2c} \iff p_1 > c - e^{2 - 2c}$ (automatically implying $p_1 > c - 1$).

A valid $p_1$ satisfying $c - e^{2 - 2c} < p_1 < 1 - c + e^{-(c-1)}$ exists iff $2c - 1 < e^{-(c-1)} + e^{2 - 2c}$, i.e., $c < c_3^{\mathrm{new}} \approx 1.2216035722$. Scaling $k, \delta_0, \varepsilon_{\mathrm{clean}}, \eta$ absorbs all finite-$k$ and $O(n\eta)$ terms. $\square$

### 2.3 Theorem 2 (`PROVED`): Odd-$m$ Cleaned-Helper Ladder

**Theorem 2.** *For every odd $m = 2q + 1 \ge 3$, let $c_m^{\mathrm{new}}$ be the unique root of*
$$
q\bigl(1 - c + e^{-(c - 1)}\bigr) \;=\; c - e^{2 - 2c}.
$$
*Then $\kappa_m \ge c_m^{\mathrm{new}}$. In particular:*
- *$m = 3$ ($q = 1$): $\kappa_3 \ge \mathbf{1.2216035722}$ (up from $1.1017206620$)*
- *$m = 5$ ($q = 2$): $\kappa_5 \ge \mathbf{1.3235615508}$ (up from $1.2662486082$ via $\kappa_4$)*
- *$m = 7$ ($q = 3$): $\kappa_7 \ge \mathbf{1.3798927534}$ (up from $1.3625595433$ via $\kappa_6$)*
- *$m = 9$ ($q = 4$): $\kappa_9 \ge \mathbf{1.4152831499}$ (up from $1.4121950815$ via $\kappa_8$)*

*Proof.* On $2q + 1$ rows $\{B, A_1, H_1, \dots, A_{q-1}, H_{q-1}, H_q, A_q\}$, place zero-pollution $J_0$ on $\{B, A_q\}$ with $(u, 1 - u)$, run $q - 1$ clean ping-pong blocks on $(B, A_r, H_r)$ (each transferring $p_1 < 1 - c + e^{-(c-1)}$ without touching $A_q$), run Block $q$ (`w1_pp1` + modulo-$1$ cleanup on $\{H_q, A_q\}$, adding a $q$-th share $p_1$ to $B$ while lifting $A_q \ge 1 - c - \varepsilon_{\mathrm{clean}}$), and finish with cleaned-helper `PP2` on $\{B, A_q\}$ from $B = q p_1 - \delta_0$ and $A_q \ge 1 - c$. A valid $p_1$ exists iff $c - e^{2 - 2c} < q(1 - c + e^{-(c-1)})$. $\square$

### 2.4 Exact Rational & Independent HiGHS MILP Certificates (`EXACT-RATIONAL` + `MILP-VERIFIED`)

Exact `fractions.Fraction` verification ([`verify_kappa3_and_odd_m_ladder.py`](code/verify_kappa3_and_odd_m_ladder.py), accounting explicitly for ALL off-support assignments):
- **$m = 3$:** certified $\kappa_3 > \mathbf{1.120}$ ($n = 178$), **$\kappa_3 > 1.150$** ($n = 289$), **$\kappa_3 > 1.180$** ($n = 636$), **$\kappa_3 > 1.200$** ($n = 1{,}990$), and **$\kappa_3 > 1.215$** ($n = 19{,}553$).
- **$m = 5$:** certified $\kappa_5 > \mathbf{1.280}$ ($> c_4^*$, $n = 818$), **$\kappa_5 > 1.300$** ($n = 2{,}359$), **$\kappa_5 > 1.315$** ($n = 14{,}216$).
- **$m = 7$:** certified $\kappa_7 > \mathbf{1.370}$ ($> c_6^*$, $n = 13{,}167$), **$\kappa_7 > 1.375$** ($n = 49{,}573$).

Independent HiGHS MILP infeasibility certificates (ALL off-support assignments allowed, [`verify_milp_v4.py`](code/verify_milp_v4.py)):
- **`m = 3, n = 147`** (`w1 = 19` lvls, `fin = 5` lvls): **MILP INFEASIBLE at budget $1.12$** (`1.16s`) — directly beats `frontier_v2`'s asymptotic $1.10172066$ limit!
- **`m = 3, n = 247`** (`w1 = 25` lvls, `fin = 8` lvls): **MILP INFEASIBLE at budget $1.15$** (`13.00s`). *(An additional `m = 3, n = 297` instance was also certified MILP INFEASIBLE at budget $1.16$ in `93.94s`.)*
- **`m = 5, n = 137`** (`w1 = 17` lvls, `fin = 7` lvls): **MILP INFEASIBLE at budget $1.22$** (`7.90s`).
- **Target 1A (`0 not in conv(R_n)` on $m = 3$):** `m = 3, n = 163` at $c = 1.45$ (`unconstrained FEASIBLE 0.19s`, `Delta_B <= 0 INFEASIBLE 0.01s`) and `m = 3, n = 352` at $c = 1.50$ (`unconstrained FEASIBLE 1.50s`, `Delta_B <= 0 INFEASIBLE 0.03s`).
- **Target 1C (`PP2` & escape audit):** referee pair `(0.95, 0.43)` at $c = 1.6932$ (`n = 1885`) **MILP INFEASIBLE** (`0.02s`); non-disjoint `K + PP2(X,Y) + PP2(Y,X)` from `(0.69, 0.69)` at $c = 1.6935$ (`n = 313`) **MILP FEASIBLE** (`0.06s`, escape confirmed).

---

## 3. Target 1A — Beyond Single-BFS Cube Trapping on $\kappa_3 < 2$ and $\kappa_m < m - 1$

Beating $\kappa_m \le m - 1$ (specifically $\kappa_3 < 2$) remains **OPEN** (now squeezed to **$1.221604 \le \kappa_3 \le 2$**). We systematically attacked all candidate invariants beyond `frontier_v3`'s $L_\infty$-cube BFS trapping and established **three sharp obstructions** plus a **1,050-trial Relaxed-BFS stress map**:

### 3.1 Theorem 3 (`PROVED OBSTRUCTION`): Universal Convex-Body Single-BFS Wall at $m - 1$

**Theorem 3.** *For every $m \ge 3$, every $c < m - 1$, and **every convex** subset $Q \subseteq [-c, c]^m$ with $\mathbf{0} \in \mathrm{int}(Q)$ (symmetric or asymmetric—ruling out ALL 3D truncated cubes, asymmetric polytopes, zonotopes, and norm balls!), single-BFS $Q$-trapping (requiring every completion of $F_t$ lying in $Q$ to have an in-$Q$ prefix history) **fails** by step $t \le m$.*

*Proof.* Fix $\varepsilon > 0$ small enough that $(m - 1)(1 - \varepsilon) > c$, so $p_{m-1} := ((m - 1)(1 - \varepsilon), 0, \dots, 0) \notin [-c, c]^m \supseteq Q$. Since $\mathbf{0} \in \mathrm{int}(Q)$, choose $\rho > 0$ with $B_\rho(\mathbf{0}) \subset Q$. For $s \in \{0, 1, \dots, m - 1\}$, write $q_s(\eta) := (s(1 - \varepsilon),\; -\eta(1 - \varepsilon), \dots, -\eta(1 - \varepsilon), 0, \dots, 0)$ (with $s$ entries equal to $-\eta(1 - \varepsilon)$). Let $r \in \{1, \dots, m - 1\}$ be the **smallest** integer such that there exist arbitrarily small $\eta > 0$ with $q_r(\eta) \notin Q$; then for all sufficiently small $\eta > 0$, $q_{r-1}(\eta) \in Q$ (for $r = 1$, $q_0(\eta) = \mathbf{0} \in B_\rho(\mathbf{0}) \subset Q$). Place $r$ support-$2$ columns on $\{0, j\}$ ($j = 1, \dots, r$) with $x_0 = 1 - \varepsilon$ and weights $d_0 = 1$, $d_j = \eta$. At $t = r$, $|F_r| = r \le m - 1$ has trivial kernel and the all-away completion $\mathbf{0}_0$ lands at $q_r(\eta) \notin Q$. Now append Column $r + 1$ on $\{0, 1\}$ with weight $d_0 = 1$:
- **Case $r = 1$:** set $x_0 = \varepsilon$ and $d_1 = 2\eta$ (trivial kernel since $d_{1,1} = \eta \ne 2\eta$). Then $\Delta^{(2)}(\mathbf{0}_0, 0) = (0,\; +\eta(1 - \varepsilon),\; 0, \dots, 0) \in B_\rho(\mathbf{0}) \subset Q$ for $\eta < \rho$.
- **Case $r \ge 2$:** fix $\tau \in (0, \varepsilon)$, set $\lambda := 1 - \frac{\tau}{(r - 1)(1 - \varepsilon)} \in (0, 1)$, and set $x_0 = \varepsilon - \tau \in (0, 1)$ and $d_1 = \alpha\eta$ with $\alpha := \frac{\tau}{(r - 1)(1 - \varepsilon + \tau)} \in (0, 1)$ (so $d_{1, r+1} = \alpha\eta \ne \eta = d_{1,1}$, keeping the kernel trivial at $t = r + 1 \le m$). Assigning Column $r + 1$ to row $0$ yields
$$
\Delta^{(r+1)}(\mathbf{0}_0, 0) \;=\; \bigl(\lambda(r - 1)(1 - \varepsilon),\; -\lambda\eta(1 - \varepsilon),\; -\eta(1 - \varepsilon), \dots, -\eta(1 - \varepsilon), 0, \dots, 0\bigr) \;=\; \lambda\, q_{r-1}(\eta) + (1 - \lambda)\,\mathbf{v}(\eta),
$$
where $\mathbf{v}(\eta) = (0,\; 0,\; -\eta(1 - \varepsilon), \dots, -\eta(1 - \varepsilon), -\frac{\eta(1 - \varepsilon)}{1 - \lambda}, 0, \dots, 0)$ (with rows $2, \dots, r - 1$ equal to $-\eta(1-\varepsilon)$ and row $r$ equal to $-\frac{\eta(1-\varepsilon)}{1-\lambda}$). Since $1 - \lambda > 0$ is independent of $\eta$, we have $\mathbf{v}(\eta) \in B_\rho(\mathbf{0}) \subset Q$ for all sufficiently small $\eta > 0$. By **convexity of $Q$**, $q_{r-1}(\eta) \in Q$ and $\mathbf{v}(\eta) \in Q$ imply $\Delta^{(r+1)}(\mathbf{0}_0, 0) \in Q$, creating an un-eliminable bad completion. $\square$

Verified in exact `fractions.Fraction` for $m = 3, 4, 5, 6$, all $r \in \{1, \dots, m - 1\}$, and explicit asymmetric convex polytopes including $Q = \{x_0 + 10 x_1 \le 0.99\} \cap [-1.9, 1.9]^3$ in [`verify_target_1a_obstructions_and_relaxed_bfs.py`](code/verify_target_1a_obstructions_and_relaxed_bfs.py).

### 3.2 Theorem 4 (`PROVED OBSTRUCTION`): Sharp Origin-Enclosing Convex Hull Wall

**Theorem 4.** *Let $R_t$ be the set of all reachable prefix discrepancies inside $[-c, c]^m$ at step $t$.*
1. *On $m = 3$ machines, there exist feasible instances ($R_n \neq \emptyset$) for which the origin-enclosing convex-hull property **$0 \in \mathrm{conv}(R_t)$ FAILS for every $c < 1 + W(1) \approx 1.56714329$** (jumping from $c = 1$ in `frontier_next` Proposition 8).*
2. *On general $m$ machines, for every $c < 1 + \ln 2 \approx 1.69314718$, replacing `PP1` by the recursive binary-tree killer of `frontier_next` Theorem 3 forces $\Delta_B(n) > 0$ on every surviving schedule in $R_n$ (so $0 \notin \mathrm{conv}(R_n)$; explicitly certifying $R_n \neq \emptyset$ for the general-$m$ binary-tree gadget remains open, unlike $m = 3$ in part (1)).*

*Proof.* (1) For any $c \in (1, 1 + W(1))$, we have $1 - c + e^{-(c-1)} > 0$. Choose $0 < p_1 < \min(c - 1,\; 1 - c + e^{-(c-1)})$ and take a single Block 1 on $\{B, A, H\}$: column $J_1$ on $\{B, H\}$ with weights $(1, 1)$ and splits $(p_1, 1 - p_1)$, followed by clean 2-row ping-pong `PP1` on $\{H, A\}$ (with $d_B = \eta$). Any schedule with $J_1 \not\to H$ (including off-support) enters `PP1` with $H \ge 1 - p_1 > c - e^{-(c-1)}$ and $A \ge -\eta$ and exits $[-c, c]^3$. Conversely, choosing $J_1 \to H$ lands at $(B, H, A) = (p_1, -p_1, 0)$ with $(H, A) \in [-(c - 1), c - 1]^2$, so $\kappa_2 = 1$ on $\{H, A\}$ guarantees a surviving schedule in $[-c, c]^3$ (proving $R_n \neq \emptyset$ for small $\eta$). Hence EVERY surviving schedule has $J_1 \to H$, forcing $\Delta_B(n) \ge p_1 - (n - 1)\eta > 0$ on ALL of $R_n$, so $0 \notin \mathrm{conv}(R_n)$. (2) Replace `PP1` by the recursive binary-tree killer of `frontier_next` Theorem 3 for any $c < 1 + \ln 2$. $\square$

Verified in exact `Fraction` on $m = 3$ up to $c = 1.560$ (`Delta_B >= 0.004982 > 0`) AND independently **MILP-VERIFIED** at $c = 1.45$ and $c = 1.50$ (`unconstrained FEASIBLE`, `Delta_B <= 0 INFEASIBLE`).

### 3.3 Proposition 5 (`PROVED OBSTRUCTION` + `NUMERICAL`): Relaxed-BFS ($z \in \mathrm{conv}(S_t)$) Audit

Going beyond single-BFS full-box trapping, consider **Relaxed-BFS**, which maintains a BFS $z^{(t)}$ on $F_t$ and the subset $S_t \subseteq \prod_{j \in F_t} \mathrm{supp}(z_j^{(t)})$ of **alive** in-box completions such that $0 \in \mathrm{conv}(\Delta^{(t)}(S_t))$ (equivalently $z^{(t)} \in \mathrm{conv}(S_t)$ by BFS injectivity!).

- **Proposition 5(a) (`PROVED OBSTRUCTION` + `EXACT-RATIONAL`):** *The abstract 1-step induction closure of Relaxed-BFS fails for arbitrary alive subsets $S_t$ with $z^{(t)} \in \mathrm{conv}(S_t)$.* Specifically, on the 3-column Triangle BFS $F_3 = \{0, 1, 2\}$ with $z_0 = (\frac{51}{100}, \frac{49}{100}, 0)$, $z_1 = (0, \frac{50}{100}, \frac{50}{100})$, $z_2 = (\frac{50}{100}, 0, \frac{50}{100})$ and $d_0 = (1, 1, 1)$, $d_1 = (1, \frac{1}{2}, \frac{1}{4})$, $d_2 = (1, 1, 1)$, the abstract 5-vertex alive set $S_3 = \{e_1 + e_3 \ge 1,\; e_1 \ge e_2\}$ satisfies $z^{(3)} = \frac{49}{100}(0,0,1) + \frac{50}{100}(1,1,0) + \frac{1}{100}(1,0,1) \in \mathrm{conv}(S_3)$. Appending support-$2$ column $x_3 = (\frac{1}{2}, 0, \frac{1}{2})$, $d_3 = (1, 1, \frac{2}{3})$ creates a 1D kernel $\delta = (+2, +4, +1, -3)$ whose **both** BFS endpoints $z^+$ and $z^-$ exit $\mathrm{conv}(S_3)$ (`0` valid BFS candidates in exact `Fraction`!). *(Scope note: $S_3$ is an abstract set-system counterexample, not realized by an explicit prior column history at a fixed budget $c$.)*
- **Proposition 5(b) (`NUMERICAL` Stress Map):** Despite this abstract 1-step obstruction (and Theorem 4 below $1 + W(1)$), Relaxed-BFS passed **100% of 1,050 adversarial trials** (`hub_extreme`, `hub_pos`, `supp2_wild`, `full`) on $m = 3$ ($250/250$ each at $c \in \{1.60, 1.75, 1.90\}$, $n = 24$, `max_missing_inbox = 1`) and $m = 4$ ($150/150$ each at $c \in \{2.00, 2.50\}$, $n = 20$, `max_missing_inbox <= 2`). Thus the exact structural threshold of $0 \in \mathrm{conv}(R_t)$ on $m = 3$ is squeezed to $[1 + W(1),\, 2] \approx [1.567143,\, 2]$.

---

## 4. Target 1C — Closing the Single-Path & Disjoint-Split Non-Fresh `PP2` Loophole at $1 + \ln 2$

Referees of `frontier_v2`/`frontier_v3` noted that `frontier_v2`'s linear excess potential $E(a) = \max(0, a - (h^* - 1))$ only prevented single-row `PP1` kills ($a \ge h^*$), leaving open the non-fresh `PP2` loophole: pre-loaded pairs such as $(0.95, 0.43)$ at $c = 1.6932$ have $E(0.95) + E(0.43) = 0.9935 < 1$, yet **immediately explode** under plain 2-row `PP2` (confirmed MILP INFEASIBLE in [`verify_milp_v4.py`](code/verify_milp_v4.py)).

We close the single-path and disjoint-split non-fresh `PP2` loophole via a **parameter-free exponential-linear potential $\Phi_*$** and an **unconditional 2-row safe-square escape theorem**, while explicitly delineating the two remaining open regimes ($\ge 3$-row non-disjoint splits and $L = \emptyset$ lower-side interactions).

### 4.1 Theorem 6 (`PROVED OBSTRUCTION`): Universal Parameter-Free Non-Fresh `PP2` Potential $\Phi_*$

**Theorem 6.** *Define the parameter-free, piecewise-$C^1$, convex, nondecreasing, $1$-Lipschitz potential $\Phi_* : \mathbb{R} \to [0, \infty)$ by*
$$
\Phi_*(a) \;:=\;
\begin{cases}
0 & \text{if } a \le 0, \\[4pt]
\dfrac{e^a - 1}{2} & \text{if } 0 \le a \le \ln 2, \\[6pt]
a + \dfrac{1}{2} - \ln 2 & \text{if } a \ge \ln 2.
\end{cases}
$$
*(Note: $\Phi_*$ is $C^1$ at $a = \ln 2$ and has a convex kink at $a = 0$ with $\Phi_*'(0^-) = 0 < \frac{1}{2} = \Phi_*'(0^+)$.) Fix **any** budget $c \ge 1 + \ln 2 \approx 1.69314718$, and let $a = (a_1, \dots, a_m) \in [-c, c]^m$ satisfy $S := \sum_{i=1}^m \Phi_*(a_i) < 1$. Then:*
1. *(Initial State)* *Starting from $(1, 0, \dots, 0)$, $S_0 = \Phi_*(1) = \frac{3}{2} - \ln 2 \approx 0.806853 < 1$.*
2. *(Complete Closure of ALL Non-Fresh `PP2`-Explosive Pairs)* *For **every** pair $(a_i, a_j)$ with $a_i > c - 1$, we have $a_j - \ln(c - a_i) < c - 1$; equivalently, **every** `PP2`-explosive pair (fresh OR non-fresh!) satisfies $\Phi_*(a_i) + \Phi_*(a_j) > 1$. In particular, $(0.95, 0.43)$ has $\Phi_*(0.95) + \Phi_*(0.43) = 1.025482 > 1$, $(1.15, 0.19)$ has $1.061478 > 1$, and $(1.19, 0.19)$ has $1.101478 > 1$.*
3. *(Universal Support-$q$ NON-FRESH Forced-Chain Monotonicity)* *For **every** $q \ge 2$, **every** active height $\alpha = c - u \in (c - 1, c)$ and **arbitrary non-fresh partner heights** $\beta_1, \dots, \beta_{q-1} \in (-c, c)$ with $\Phi_*(\alpha) + \sum_{r=1}^{q-1} \Phi_*(\beta_r) \le 1$, and **every** non-monotone support-$q$ forced chain $X \to \{Y_1, \dots, Y_{q-1}\}$ stopping at gap $w \in [u, 1]$ (`frontier_v3` Theorem 3),*
   $$
   \Delta \Phi_* \;:=\; \Phi_*(c - w) + \sum_{r=1}^{q-1} \Phi_*(\beta_r + \Delta_{Y_r}^{\mathrm{gain}}) - \Phi_*(\alpha) - \sum_{r=1}^{q-1} \Phi_*(\beta_r) \;\le\; 0.
   $$
4. *(Disjoint $q$-Way Splits with $|L| \ge 1$ & Zero-Branching Transfers)* *Under any $q$-way split column ($q \ge 2$) partitioned into pairwise disjoint child subtrees $I_1, \dots, I_q$ whose set of $-c$-legal branches $L$ is **non-empty** ($|L| \ge 1$), at least one legal branch $r \in L$ satisfies $\sum_{i \in I_r} \Phi_*(a_i^{(r)}) \le \frac{S + 1}{|L|} < 1$ (if $|L| \ge 2$) or $\le S < 1$ (if $|L| = 1$). Likewise, any zero-branching transfer $K + \mathrm{PP1}(X, Z)$ onto already-positive banked rows $Y_1, \dots, Y_r$ (consuming $X, Z$, which exit $\le 0$ on the adversary's escape) satisfies $\sum_{j=1}^r \Phi_*(b_j + x_{Y_j}) \le \sum_{j=1}^r \Phi_*(b_j) + \Phi_*(\alpha)$.*

*Proof.*
- *(Convexity & Global Upper Bound):* $\Phi_*$ is continuous at $0$ ($0 = 0$) and $\ln 2$ ($\frac{2-1}{2} = \frac{1}{2} = \ln 2 + \frac{1}{2} - \ln 2$), with nondecreasing derivative $\Phi_*'(a) = 0$ ($a < 0$), $\frac{1}{2} e^a \in (\frac{1}{2}, 1)$ ($0 < a < \ln 2$), and $1$ ($a > \ln 2$). Thus $\Phi_*$ is convex, nondecreasing, $1$-Lipschitz, and satisfies $\Phi_*(x) \le \frac{1}{2}(e^x - 1)$ for **all** $x \ge 0$ (equality on $[0, \ln 2]$, derivative $1 \le \frac{1}{2} e^x$ on $[\ln 2, \infty)$).
- *(2) Exact `PP2` Closure:* Suppose $a_i > c - 1 \ge \ln 2$ and $a_j - \ln(c - a_i) \ge c - 1$. Then $\Phi_*(a_i) = a_i + \frac{1}{2} - \ln 2 > \frac{1}{2}$. If $a_j \ge \ln 2$, then $\Phi_*(a_j) \ge \frac{1}{2}$, so $\Phi_*(a_i) + \Phi_*(a_j) > 1$. If $0 \le a_j < \ln 2$, then $e^{a_j} \ge e^{c - 1}(c - a_i) \ge 2(c - a_i) \ge 2(1 + \ln 2 - a_i)$, giving
  $$
  \Phi_*(a_i) + \Phi_*(a_j) \;=\; \Bigl(a_i + \frac{1}{2} - \ln 2\Bigr) + \frac{e^{a_j} - 1}{2} \;\ge\; a_i - \ln 2 + (1 + \ln 2 - a_i) \;=\; 1
  $$
  (strict whenever $a_j - \ln(c - a_i) > c - 1$). If $a_j < 0$, then $-\ln(c - a_i) > c - 1 \ge \ln 2 \implies c - a_i < \frac{1}{2} \implies a_i > c - \frac{1}{2} \ge \frac{1}{2} + \ln 2 \implies \Phi_*(a_i) > 1$.
- *(3) Non-Fresh Support-$q$ Forced Chains:* If $c > \frac{3}{2} + \ln 2$, no $\alpha > c - 1$ satisfies $\Phi_*(\alpha) \le 1$ (vacuous). Otherwise both $\alpha = c - u$ and $\alpha_{\mathrm{end}} = c - w$ lie in $[\ln 2, \infty)$, so $\Phi_*(c - w) - \Phi_*(c - u) = u - w$. Since $\Phi_*(\alpha) > \frac{1}{2}$, every partner satisfies $\Phi_*(\beta_r) \le 1 - \Phi_*(\alpha) < \frac{1}{2}$, hence $\beta_r < \ln 2$ and $\Phi_*(\beta_r) = \frac{1}{2}(e^{\beta_r^+} - 1)$ where $\beta_r^+ := \max(0, \beta_r) \in [0, \ln 2)$. Moreover, for every individual $r^* \in \{1, \dots, q - 1\}$,
  $$
  \Phi_*(\alpha) + \Phi_*(\beta_{r^*}) \;\le\; 1
  \;\Longleftrightarrow\;
  \frac{1}{2} e^{\beta_{r^*}^+} \;\le\; (1 + \ln 2) - \alpha \;\le\; c - \alpha \;=\; u.
  $$
  Let $g_r := \Delta_{Y_r}^{\mathrm{gain}} \ge 0$; by `frontier_v3` Theorem 3, $\sum_{r=1}^{q-1} g_r \le G := \ln(w / u)$. Using monotonicity and $\Phi_*(x) \le \frac{1}{2}(e^x - 1)$ on $[0, \infty)$,
  $$
  \sum_{r=1}^{q-1} \bigl(\Phi_*(\beta_r + g_r) - \Phi_*(\beta_r)\bigr)
  \;\le\; \sum_{r=1}^{q-1} \frac{1}{2} e^{\beta_r^+} (e^{g_r} - 1).
  $$
  Because $g \mapsto e^g - 1$ is convex and vanishes at $0$, the right-hand side is convex over the simplex $\{g_r \ge 0, \sum g_r \le G\}$ and achieves its maximum at a single vertex $r^*$ with $g_{r^*} = G$:
  $$
  \sum_{r=1}^{q-1} \bigl(\Phi_*(\beta_r + g_r) - \Phi_*(\beta_r)\bigr)
  \;\le\; \Bigl(\max_r \frac{1}{2} e^{\beta_r^+}\Bigr)\bigl(e^G - 1\bigr)
  \;\le\; u\Bigl(\frac{w}{u} - 1\Bigr) \;=\; w - u.
  $$
  Adding $\Phi_*(c - w) - \Phi_*(c - u) = u - w$ gives $\Delta \Phi_* \le 0$.
- *(4) Disjoint Splits ($|L| \ge 1$) & Zero-Branching Transfers:* Identical to `frontier_v2` Theorem 4(2) and `frontier_v3` Theorem 4(b) because $\Phi_*$ is nondecreasing, $1$-Lipschitz, vanishes on $(-\infty, 0]$, and satisfies $\alpha + \frac{1}{2} - \ln 2 \le \Phi_*(\alpha)$ for all $\alpha \in \mathbb{R}$ by convexity. $\square$

*Honest Open Scope of $\Phi_*$:* (i) $\Phi_*$ is a **one-sided (upper-boundary) potential** and does not handle $L = \emptyset$ (all branches blocked by $-c$); (ii) $\Phi_* < 1$ is **not** preserved under **non-disjoint** splits on $\ge 3$ rows (for example, from $(0.4, 0.4, 0.4)$ with $\sum \Phi_* = 0.738 < 1$, a 3-way weight-1 split pushes every branch to $\Phi_* = 1.080 > 1$ containing a `PP2`-explosive pair, even though that specific continuation still survives by MILP). Closing $\ge 3$-row non-disjoint splits and two-sided ($-c$) interactions at $1 + \ln 2$ remains **OPEN**.

### 4.2 Theorem 7 (`PROVED OBSTRUCTION`): Unconditional 2-Row Safe-Square Escape for Non-Disjoint Sibling Reuse

What if an adversary uses a **non-disjoint** split $K$ on $\{X, Y\}$ so that BOTH sibling branches $(h', h' - 1)$ and $(h' - 1, h')$ lie in $\{\Phi_* > 1\}$ and explode individually under `PP2`?

**Theorem 7.** *Fix any $c \ge 1 + \ln 2$ and any $h \in [c - e^{c-1},\; h^*]$ where $h^* = c - e^{-(c-1)}$ (in particular, any $h \in (c - 1,\; h^*]$). Consider the pre-split state $(a_0, b_0) = (c - 1,\; -\ln(c - h))$ on 2 rows $\{X, Y\}$ (which produces any non-disjoint sibling-reuse split $\{(h', h' - 1),\; (h' - 1, h')\}$). Because $-(c - 1) \le -\ln(c - h) \le c - 1$ (and $> 0$ for $h > c - 1$), we have $(a_0, b_0) \in [-(c - 1),\; c - 1]^2$. By $\kappa_2 = 1$ (`chairman-small-rows` Theorem 3 / `frontier_v3` Theorem 1 for $m = 2$), for **every** finite sequence of columns supported on $\{X, Y\}$ (arbitrary weights, arbitrary splits, non-fresh `PP2`, two-sided traps, anything!), there exists a schedule whose discrepancies stay inside $(a_0, b_0) + [-1, 1]^2 \subseteq [-c, c]^2$.*

*Proof.* Immediate from $\kappa_2 = 1$ by translating the origin to $(a_0, b_0) \in [-(c - 1), c - 1]^2$. $\square$

Verified constructively in exact `Fraction` (on `K + PP2(X,Y) + PP2(Y,X)` from $(0.69, 0.69)$ at $c = 1.6935$, plus 200 random adversarial 2-row continuations) in [`verify_target_1c_nonfresh_pp2_barrier.py`](code/verify_target_1c_nonfresh_pp2_barrier.py), and independently via HiGHS MILP in [`verify_milp_v4.py`](code/verify_milp_v4.py).

---

## 5. Updated Programme Bounds & Remaining Open Frontier

| Quantity | Prior (`frontier_v3`) | Updated (`frontier_v4`) | Status |
|---|---|---|---|
| $\kappa_2$ | $= 1$ | $= 1$ | **PROVED** |
| **$\kappa_3$** | $[1.101721,\; 2]$ | **$[1.221604,\; 2]$** | **TIGHTENED** (+0.11988 lower bound!) |
| $\kappa_4$ | $[1.266249,\; 3]$ | $[1.266249,\; 3]$ | **OPEN** |
| **$\kappa_5$** | $[1.266249,\; 4]$ | **$[1.323562,\; 4]$** | **TIGHTENED** (+0.05731 lower bound!) |
| $\kappa_6$ | $[1.362560,\; 5]$ | $[1.362560,\; 5]$ | **OPEN** |
| **$\kappa_7$** | $[1.362560,\; 6]$ | **$[1.379893,\; 6]$** | **TIGHTENED** (+0.01733 lower bound!) |
| $\kappa_8$ | $[1.412195,\; 7]$ | $[1.412195,\; 7]$ | **OPEN** |
| **$\kappa_9$** | $[1.412195,\; 8]$ | **$[1.415283,\; 8]$** | **TIGHTENED** (+0.00309 lower bound!) |
| $\kappa$ | $[1 + \ln 2,\; \infty]$ | $[1 + \ln 2,\; \infty]$ (single-path/disjoint non-fresh `PP2` & 2-row reuse closed; $\ge 3$-row non-disjoint & $-c$ open) | **OPEN** |

---

## 6. Verification Commands

All results in this report are reproduced cleanly (exit code 0) by:

```bash
python detector-chains/frontier_v4/code/verify_kappa3_and_odd_m_ladder.py
python detector-chains/frontier_v4/code/verify_target_1a_obstructions_and_relaxed_bfs.py
python detector-chains/frontier_v4/code/verify_target_1c_nonfresh_pp2_barrier.py
python detector-chains/frontier_v4/code/verify_milp_v4.py
```
