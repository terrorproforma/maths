# Theorem 7d: Exact Proof of Strict Complex-vs-Real Single-Qubit Separation ($\mathcal{L}_{\mathrm{qubit}} > 3 = \mathcal{L}_{\mathrm{rebit}}$)

> **Epistemic Status:** **`PROVED`** (exact algebraic arithmetic in $\mathbb{Q}(\sqrt{5})$, exact $SO(3, \mathbb{Q}(\sqrt{5}))$ icosahedral symmetry verification $|I| = 60$, exact integer exhaustive enumeration with explicit overflow guard and independent arbitrary-precision Python `int` verification of the returned maximizer, and 36-digit outward-rounded `Decimal` enclosures verified bit-for-bit invariant under hostile ambient `Decimal` contexts — **zero IEEE-754 `float64`, zero heuristics, zero MILP solvers in the TCB**).

---

## 1. Main Theorem

**Theorem 7d (Strict Separation $\mathcal{L}_{\mathrm{qubit}} > 3 = \mathcal{L}_{\mathrm{rebit}}$, `PROVED`).**
*Complex single-qubit quantum mechanics ($\mathbb{C}^2$, 3D Bloch sphere $S^2$) strictly outperforms real single-rebit quantum mechanics ($\mathbb{R}^2$, 2D Bloch circle $S^1$) under single-party prepare-and-measure linear dimension witnesses:*
$$\mathcal{L}_{\mathrm{rebit}} \;=\; 3 \;<\; \frac{23\sqrt{5} + 15}{22} \;\approx\; 3.01952561 \;<\; \frac{2503\sqrt{5} - 907}{1540} \;\approx\; 3.04537542 \;\le\; \mathcal{L}_{\mathrm{qubit}} \;\le\; 3.74930376 \;<\; 3.75 \;<\; \frac{12}{\pi} \;<\; 4.$$

**Operational Corollary (Explicit $30 \times 30$ Real-vs-Complex Single-Qubit Dimension Witness).**
*For the explicit $30 \times 30$ integer witnesses $W_1$ and $W_2$ defined below on the regular icosidodecahedron, with rank-1 binary supremum $\gamma_+(W) := \max_{a, b \in \{0, 1\}^{30}} a^T W b$:*
- *Every rank-1 binary table $H = a b^T$ ($a, b \in \{0, 1\}^{30}$) satisfies $\langle W_1, a b^T \rangle \le \gamma_+(W_1) = 330$ and $\langle W_2, a b^T \rangle \le \gamma_+(W_2) = 23{,}100$.*
- *Every real single-rebit prepare-and-measure table ($\mathbb{R}^2$, arbitrary pure or mixed states and arbitrary sharp or unsharp POVMs, by Theorem 7a $\mathcal{L}_{\mathrm{rebit}} = 3$) satisfies*
  $$\langle W_1, H_{\mathrm{rebit}} \rangle \;\le\; 3 \times 330 \;=\; 990, \qquad \langle W_2, H_{\mathrm{rebit}} \rangle \;\le\; 3 \times 23{,}100 \;=\; 69{,}300.$$
- *A single complex qubit ($\mathbb{C}^2$, prepared and measured along the 30 unit vertices of the regular icosidodecahedron) strictly violates both universal rebit ceilings:*
  $$\langle W_1, H_{\mathrm{qubit}} \rangle \;=\; 225 + 345\sqrt{5} \;\approx\; 996.443 \;>\; 990, \qquad \langle W_2, H_{\mathrm{qubit}} \rangle \;=\; 37{,}545\sqrt{5} - 13{,}605 \;\approx\; 70{,}348.17 \;>\; 69{,}300.$$

---

## 2. Exact Construction and Complete Proof

### 2.1 Exact $\mathbb{Q}(\sqrt{5})$ Coordinates and $SO(3)$ Vertex-Transitivity

Let $\varphi := \frac{1 + \sqrt{5}}{2} \in \mathbb{Q}(\sqrt{5})$, so $\frac{\varphi}{2} = \frac{1 + \sqrt{5}}{4}$ and $\frac{1}{2\varphi} = \frac{\sqrt{5} - 1}{4}$. Define the 30 vertices $V \subset \mathbb{Q}(\sqrt{5})^3$ of the regular **icosidodecahedron** as:
- the $6$ signed coordinate axes $(\pm 1, 0, 0)$, $(0, \pm 1, 0)$, $(0, 0, \pm 1)$, and
- the $24$ cyclic permutations of $\bigl(\pm \tfrac{1}{2},\, \pm \tfrac{\varphi}{2},\, \pm \tfrac{1}{2\varphi}\bigr)$.

Every $v \in V$ satisfies $v \cdot v = 1$ identically in $\mathbb{Q}(\sqrt{5})$ (since $\frac{1}{4} + \frac{6 + 2\sqrt{5}}{16} + \frac{6 - 2\sqrt{5}}{16} = \frac{1}{4} + \frac{12}{16} = 1$), so $\rho_u := \frac{1}{2}(I_2 + u \cdot \sigma)$ and $E_v := \frac{1}{2}(I_2 + v \cdot \sigma)$ define valid pure single-qubit states and projective rank-1 POVM effects with exact probability table
$$H_{uv} \;=\; \operatorname{Tr}(\rho_u E_v) \;=\; \frac{1 + u \cdot v}{2} \;\in\; \mathbb{Q}(\sqrt{5}).$$

Every vertex $u \in V$ has the identical inner-product distribution across $v \in V$:

| Dot product $u \cdot v$ | Multiplicity | $w_1(u \cdot v)$ (Thm 7d(a)) | $w_2(u \cdot v)$ (Thm 7d(b)) |
|---:|---:|---:|---:|
| $+1$ | $1$ | $-2$ | $-332$ |
| $+\varphi / 2$ | $4$ | $+2$ | $+43$ |
| $+1/2$ | $4$ | $+11$ | $+499$ |
| $+1/(2\varphi)$ | $4$ | $+7$ | $+1000$ |
| $0$ | $4$ | $0$ | $+167$ |
| $-1/(2\varphi)$ | $4$ | $-7$ | $-762$ |
| $-1/2$ | $4$ | $-11$ | $-608$ |
| $-\varphi / 2$ | $4$ | $-7$ | $-698$ |
| $-1$ | $1$ | $-20$ | $-50{,}000$ |

The three explicit orthogonal matrices in $SO(3, \mathbb{Q}(\sqrt{5}))$:
$$g_1 = \begin{pmatrix}0&1&0\\0&0&1\\1&0&0\end{pmatrix}, \qquad g_2 = \begin{pmatrix}1&0&0\\0&-1&0\\0&0&-1\end{pmatrix}, \qquad g_3 = \begin{pmatrix}-\tfrac{1}{2}&\tfrac{\varphi}{2}&\tfrac{1}{2\varphi}\\\tfrac{\varphi}{2}&\tfrac{1}{2\varphi}&\tfrac{1}{2}\\\tfrac{1}{2\varphi}&\tfrac{1}{2}&-\tfrac{\varphi}{2}\end{pmatrix}$$
generate the exact 60-element chiral icosahedral rotation group $I \subset SO(3, \mathbb{Q}(\sqrt{5}))$ preserving $V$ and acting transitively on all $30$ vertices ($\operatorname{Orbit}_I(v_0) = V$), verified algebraically in `verify_icosidodecahedron_vertex_transitivity_qsqrt5`. Because any $I$-invariant witness $W_{uv} = w(u \cdot v)$ depends only on $u \cdot v$, every nonempty subset $a \in \{0, 1\}^{30}$ is $I$-equivalent to a subset with $a_{v_0} = 1$ having the exact same score $\sum_{v \in V} \max(0, (a^T W)_v)$.

### 2.2 Theorem 7d(a): Exact Antipodal-Pair Elimination & $3^{14}$ Enumeration (`~0.2s`)

For $W_1$ defined by $w_1 = (-20, -7, -11, -7, 0, +7, +11, +2, -2)$:
1. **Exact Inner Product:** Summing one row (and noting $H_{u,-u} = 0$ so $w_1(-1) = -20$ contributes identically $0$):
   $$\sum_{v \in V} w_1(u \cdot v)\,\frac{1 + u \cdot v}{2} = -2 + (-10 + 9\varphi) + 22 + (14\varphi - 14) = 23\varphi - 4,$$
   and multiplying by $30$ vertices yields $\langle W_1, H \rangle = 30(23\varphi - 4) = 225 + 345\sqrt{5}$ identically in $\mathbb{Q}(\sqrt{5})$.
2. **Exact Antipodal-Pair Elimination (2-Line Proof):** For every antipodal pair $\{u, -u\} \subset V$ and every $v \in V$,
   $$W_1(u, v) + W_1(-u, v) = w_1(u \cdot v) + w_1(-u \cdot v) \in \{-22,\, -5,\, 0\} \;\le\; 0.$$
   Deleting any antipodal pair $\{u, -u\}$ from a row indicator $a \in \{0, 1\}^{30}$ therefore replaces every column sum $(a^T W_1)_v$ by $(a^T W_1)_v - (W_1(u, v) + W_1(-u, v)) \ge (a^T W_1)_v$, which cannot decrease $\sum_v \max(0, (a^T W_1)_v)$. By induction, $\gamma_+(W_1)$ is attained on an antipodal-free subset ($a_u + a_{-u} \le 1$ for all 15 pairs).
3. **Exact Enumeration & Integer Proof:** By vertex-transitivity we fix $a_{v_0} = 1, a_{-v_0} = 0$, leaving exactly $3^{14} = 4{,}782{,}969$ antipodal-free subsets. Exhaustive exact `int32` enumeration (`certify_theorem7d_antipodal_icosidodecahedron`, ~`0.3s`, with explicit pre-cast Python-`int` column-$L^1$ overflow guard $< 2^{30}$ and independent Python-`int` check confirming the returned maximizer attains $330$) gives $\gamma_+(W_1) = 330$ (independently cross-checked across all $2^{29} = 536{,}870{,}912$ subsets with zero antipodal assumption, also giving $330$; $W_1$ has multiple maximizing subsets across several $(|a|, |b|)$ profiles, so the JSON's $(|a|, |b|)$ records one representative maximizer). Therefore:
   $$\frac{\langle W_1, H \rangle}{\gamma_+(W_1)} = \frac{225 + 345\sqrt{5}}{330} = \frac{15 + 23\sqrt{5}}{22} > 3 \iff 23\sqrt{5} > 51 \iff 2645 > 2601. \quad \square$$

### 2.3 Theorem 7d(b): Sharpened Unrestricted Witness via Full $2^{29}$ Enumeration

Relaxing antipodal-pair negativity on the same 30-vertex icosidodecahedron to $w_2 = (-50000, -698, -608, -762, +167, +1000, +499, +43, -332)$ gives:
- Exact $\mathbb{Q}(\sqrt{5})$ inner product $\langle W_2, H \rangle = -13{,}605 + 37{,}545\sqrt{5}$.
- Exact full $2^{29} = 536{,}870{,}912$-subset `int32` Gray-code enumeration (`certify_theorem7d_unrestricted_icosidodecahedron`, using only exact $|I| = 60$ vertex-transitivity, zero antipodal assumption, zero pruning) gives $\gamma_+(W_2) = 23{,}100$ (with the JSON recording one representative maximizer).
- Exact integer inequality:
  $$\frac{\langle W_2, H \rangle}{\gamma_+(W_2)} = \frac{-13{,}605 + 37{,}545\sqrt{5}}{23{,}100} = \frac{2503\sqrt{5} - 907}{1540} > 3 \iff 2503\sqrt{5} > 5527 \iff 31{,}325{,}045 > 30{,}547{,}729. \quad \square$$

---

## 3. Why Earlier $N \le 14$ Polyhedra Missed This Separation & Remaining Open Gap

Why did all 13 geometries in ANANKE v7's $S^2/B^3$ audit (up to 14 vertices, including regular hexagon, cuboctahedron, icosahedron, and rhombic dodecahedron) peak at $\le 3.000000$? In both witnesses $W_1$ and $W_2$, the positive weight is concentrated in a mid-latitude ring around $t \in [1/(2\varphi),\, 1/2]$ ($\theta \in [60^\circ, 72^\circ]$) while short-range self-overlap ($t = +1$) and the entire southern hemisphere ($t < 0$) carry negative weights. On the 30-vertex icosidodecahedron, every vertex has $4$ neighbors at $t = 1/2$ and $4$ at $t = 1/(2\varphi) \approx 0.309$ under exact $|I| = 60$ symmetry, cleanly populating that positive ring.

The exact value of $\mathcal{L}_{\mathrm{qubit}} \in \bigl[\frac{2503\sqrt{5}-907}{1540},\, 3.749304\bigr] \approx [3.045375,\, 3.749304]$ remains **`OPEN`**.

## 4. Reproducibility

- Implementation: [`src/ananke/theorem7d_qubit_vs_rebit.py`](../src/ananke/theorem7d_qubit_vs_rebit.py)
- Certification runner & JSON summary: [`experiments/certify_theorem7d_qubit_vs_rebit.py`](../experiments/certify_theorem7d_qubit_vs_rebit.py) $\to$ [`results/certify_theorem7d_qubit_vs_rebit.json`](../results/certify_theorem7d_qubit_vs_rebit.json)
- Regression & hostile-context tests: [`tests/test_theorem7d_qubit_vs_rebit.py`](../tests/test_theorem7d_qubit_vs_rebit.py)
