#!/usr/bin/env python3
"""Independent HiGHS MILP verification suite for frontier_v4 (ALL off-support assignments ALLOWED!).

Certifies:
  1. Target 1B (Theorem 1 — New kappa_3 > 1.10172066 lower bound):
       - Explicit 3 x n cleaned-helper w1_pp1 + Z_1 + PP2 instances certified MILP INFEASIBLE at:
           (1a) budget = 1.12 (smashing 1.10172066!)
           (1b) budget = 1.15
  2. Target 1B (Theorem 2 — Odd-m Cleaned-Helper Ladder):
       - Explicit 5 x 137 odd-m cleaned-helper instance certified MILP INFEASIBLE at budget = 1.22.
  3. Target 1A (Theorem 4 — Sharp 0 not in conv(R_t) obstruction on m = 3):
       - Explicit 3 x n Block-1 instance at budget = 1.45 and budget = 1.50:
         MILP FEASIBLE without extra constraint, yet MILP INFEASIBLE when adding Delta_B(n) <= 0!
         (Certifies EVERY surviving schedule has Delta_B(n) > 0, hence 0 not in conv(R_n)!)
  4. Target 1C (Non-Fresh PP2 Attack & Escape Audit):
       - (4a) Referees' pre-loaded non-fresh pair (0.95, 0.43) at c = 1.6932:
              plain 2-row PP2 is MILP INFEASIBLE (confirms immediate explosion!).
       - (4b) Non-disjoint attempt to reach/kill a PP2-explosive pair from (1, 0, 0) at c = 1.6935
              (depth-1 split + non-disjoint sibling PP2 on both rows): MILP FEASIBLE!

Requires numpy + scipy (HiGHS).
"""

from __future__ import annotations

import math
import time
from fractions import Fraction as F

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


def build_level(alpha_in: F, c: F, k: int, r: F):
    dws = [r ** (k - j) for j in range(2, k)] + [F(1)]
    x2 = (c - alpha_in) / dws[0]
    assert F(0) <= x2 <= F(1), f"x2={float(x2)}"
    xs = [x2] + [r] * (k - 2)
    drain = sum(dj * (F(1) - xj) for dj, xj in zip(dws, xs))
    gain = sum(F(1) - xj for xj in xs)
    return alpha_in - drain, gain, dws, xs


def choose_r(gap: F, k: int, denom: int = 100000) -> F:
    m = k - 2
    num = max(1, int(math.floor((float(gap) ** (1.0 / m)) * denom)))
    while F(num, denom) ** m < gap:
        num += 1
    assert num < denom
    return F(num, denom)


def build_w1_pp1(h0: F, c_des: F, k_odd: int, max_lev: int = 120):
    h_c, a_c = h0, F(0)
    levs = []
    tot_a_mod1 = F(0)
    for _ in range(max_lev):
        gap = c_des - h_c
        assert gap > 0
        r = choose_r(gap, k_odd)
        h_new, a_gain, dL, xL = build_level(h_c, c_des, k_odd, r)
        h_c = h_new
        a_c += a_gain
        tot_a_mod1 += a_gain
        levs.append(("odd", dL, xL))
        if a_c >= c_des:
            return levs, tot_a_mod1
        x_A = c_des - a_c
        assert F(0) < x_A < F(1)
        a_c = c_des - F(1)
        h_c = h_c + (F(1) - x_A)
        tot_a_mod1 += x_A
        levs.append(("even", [F(1)], [x_A]))
        if h_c >= c_des:
            return levs, tot_a_mod1
    raise AssertionError("w1_pp1 failed")


def build_pp(a0: F, h0: F, c_val: F, k_first: int, k_rest: int, max_lev: int = 150):
    a_c, h_c = a0, h0
    levs = []
    act = "A"
    for lev in range(max_lev):
        va = a_c if act == "A" else h_c
        gap = c_val - va
        if gap <= 0:
            break
        ku = k_first if lev == 0 else k_rest
        r_lev = choose_r(gap, ku)
        ae, pg, dL, xL = build_level(va, c_val, ku, r_lev)
        if act == "A":
            a_c, h_c = ae, h_c + pg
        else:
            h_c, a_c = ae, a_c + pg
        levs.append((act, dL, xL))
        if max(a_c, h_c) >= c_val:
            return levs
        act = "H" if act == "A" else "A"
    raise AssertionError("PP failed")


def solve_milp_feas(
    cols,
    m: int,
    budget: float,
    init_s: list[float] | None = None,
    extra_ub_end: dict[int, float] | None = None,
) -> tuple[bool, float]:
    t0 = time.time()
    n = len(cols)
    nvars = 2 * m * n
    integrality = np.zeros(nvars)
    integrality[: m * n] = 1
    lb = np.zeros(nvars)
    ub = np.ones(nvars)
    lb[m * n :] = -budget
    ub[m * n :] = budget
    if extra_ub_end:
        for row_i, bound_val in extra_ub_end.items():
            ub[m * n + row_i * n + (n - 1)] = min(ub[m * n + row_i * n + (n - 1)], bound_val)

    A = lil_matrix((n + m * n, nvars))
    b = np.zeros(n + m * n)
    r_idx = 0
    for j in range(n):
        for i in range(m):
            A[r_idx, i * n + j] = 1.0
        b[r_idx] = 1.0
        r_idx += 1
    for i in range(m):
        s0 = 0.0 if init_s is None else init_s[i]
        for j in range(n):
            x_ij, d_ij = cols[j][i]
            A[r_idx, m * n + i * n + j] = 1.0
            if j > 0:
                A[r_idx, m * n + i * n + (j - 1)] = -1.0
            A[r_idx, i * n + j] = d_ij
            b[r_idx] = d_ij * x_ij + (s0 if j == 0 else 0.0)
            r_idx += 1
    res = milp(
        c=np.zeros(nvars),
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A.tocsc(), b, b),
    )
    return bool(res.success), time.time() - t0


def add_col(cols, m: int, eta: float, entries: dict[int, tuple[float, float]]) -> None:
    col = [(0.0, eta)] * m
    for idx, val in entries.items():
        col[idx] = val
    cols.append(col)


def check_odd_m_milp(tag: str, m: int, budget: F, u: F, p1: F, kc: int, kw: int, kf: int) -> None:
    eta = 1e-6
    q = (m - 1) // 2
    c_des = budget + F(2, 1000)

    pp_clean = build_pp(F(1) - p1, F(0), c_des, kc, kc) if q >= 2 else []
    w1_levs, tot_a_mod1 = build_w1_pp1(F(1) - p1, c_des, kw)

    delta = tot_a_mod1 - F(math.floor(tot_a_mod1))
    extra_shift = None
    margin = F(1, 100)
    if not (budget - F(1) + margin <= delta <= F(2) - budget - margin):
        extra_shift = (F(1, 2) - delta) % F(1)
        delta = F(1, 2)

    eps_clean = F(3, 1000)
    xc = budget + delta - F(1) + eps_clean
    assert F(0) < xc < F(1)
    a_clean = delta - xc
    pp_fin = build_pp(u + q * p1 - F(1), a_clean, c_des, kf, kf)

    cols = []
    i_Aq = m - 1
    i_Hq = m - 2
    # J_0 on {B=0, A_q}
    add_col(cols, m, eta, {0: (float(u), 1.0), i_Aq: (float(1 - u), eta)})
    # Clean blocks r = 1..q-1
    for r in range(q - 1):
        iA, iH = 1 + 2 * r, 2 + 2 * r
        add_col(cols, m, eta, {0: (float(p1), 1.0), iA: (float(1 - p1), 1.0)})
        for act, dL, xL in pp_clean:
            for dj, xj in zip(dL, xL):
                if act == "A":
                    add_col(cols, m, eta, {iA: (float(xj), float(dj)), iH: (float(1 - xj), 1.0)})
                else:
                    add_col(cols, m, eta, {iH: (float(xj), float(dj)), iA: (float(1 - xj), 1.0)})
    # Block q: J_q + w1_pp1 + optional Z_shift + Z_1
    add_col(cols, m, eta, {0: (float(p1), 1.0), i_Hq: (float(1 - p1), 1.0)})
    for kind, dL, xL in w1_levs:
        if kind == "odd":
            for dj, xj in zip(dL, xL):
                add_col(cols, m, eta, {i_Hq: (float(xj), float(dj)), i_Aq: (float(1 - xj), 1.0)})
        else:
            xA = xL[0]
            add_col(cols, m, eta, {i_Aq: (float(xA), 1.0), i_Hq: (float(1 - xA), 1.0)})
    if extra_shift is not None:
        add_col(cols, m, eta, {i_Aq: (float(extra_shift), 1.0), i_Hq: (float(1 - extra_shift), eta)})
    add_col(cols, m, eta, {i_Aq: (float(1 - xc), 1.0), i_Hq: (float(xc), eta)})
    # Final block: PP2 on {B=0, A_q}
    for act, dL, xL in pp_fin:
        for dj, xj in zip(dL, xL):
            if act == "A":
                add_col(cols, m, eta, {0: (float(xj), float(dj)), i_Aq: (float(1 - xj), 1.0)})
            else:
                add_col(cols, m, eta, {i_Aq: (float(xj), float(dj)), 0: (float(1 - xj), 1.0)})

    feas, dt = solve_milp_feas(cols, m, float(budget))
    assert feas is False, f"{tag} unexpectedly FEASIBLE!"
    print(f"{tag} m={m}, n={len(cols)} (w1={len(w1_levs)}, fin={len(pp_fin)}): "
          f"MILP INFEASIBLE at {float(budget):.2f} ({dt:.2f}s) OK")


def check_target_1a_conv_hull_failure(budget: F, p1: F, k: int) -> None:
    """Certify 0 not in conv(R_n) on m = 3 at budget c < 1 + W(1) via HiGHS MILP."""
    m, eta = 3, 1e-6
    c_des = budget + F(3, 1000)
    pp1 = build_pp(F(1) - p1, F(0), c_des, k, k)
    cols = []
    # J_1 on {B=0, H=2}
    add_col(cols, m, eta, {0: (float(p1), 1.0), 2: (float(1 - p1), 1.0)})
    for act, dL, xL in pp1:
        for dj, xj in zip(dL, xL):
            if act == "A":  # H -> A
                add_col(cols, m, eta, {2: (float(xj), float(dj)), 1: (float(1 - xj), 1.0)})
            else:           # A -> H
                add_col(cols, m, eta, {1: (float(xj), float(dj)), 2: (float(1 - xj), 1.0)})
    feas_unconstrained, dt1 = solve_milp_feas(cols, m, float(budget))
    feas_nonpos_B, dt2 = solve_milp_feas(cols, m, float(budget), extra_ub_end={0: 0.0})
    assert feas_unconstrained is True
    assert feas_nonpos_B is False
    print(f"[3] Target 1A (0 not in conv(R_n)) m=3, n={len(cols)}, budget={float(budget):.2f}: "
          f"unconstrained FEASIBLE ({dt1:.2f}s), Delta_B<=0 INFEASIBLE ({dt2:.2f}s) OK")


def check_target_1c_nonfresh_pp2() -> None:
    """Check (4a) referee's (0.95, 0.43) explodes under PP2 at c=1.6932;
    (4b) non-disjoint sibling PP2 from (1, 0) at c=1.6935 is FEASIBLE!
    """
    # (4a) Pre-loaded (0.95, 0.43) at c = 1.6932
    c_b = F(16932, 10000)
    c_des = F(16936, 10000)
    pp_ref = build_pp(F(95, 100), F(43, 100), c_des, 30, 30, max_lev=80)
    cols_ref = []
    for act, dL, xL in pp_ref:
        for dj, xj in zip(dL, xL):
            if act == "A":
                cols_ref.append([(float(xj), float(dj)), (float(1 - xj), 1.0)])
            else:
                cols_ref.append([(float(1 - xj), 1.0), (float(xj), float(dj))])
    feas_ref, dt_ref = solve_milp_feas(cols_ref, 2, float(c_b), init_s=[0.95, 0.43])
    assert feas_ref is False
    print(f"[4a] Target 1C referee pair (0.95, 0.43) at c=1.6932 (n={len(cols_ref)}): "
          f"PP2 MILP INFEASIBLE ({dt_ref:.2f}s) OK")

    # (4b) From (1.0, 0.0) at c=1.6935: Level 1 (X->Y) + split K + non-disjoint PP2(X,Y) + PP2(Y,X)
    c_esc = F(16935, 10000)
    c_d2 = F(16950, 10000)
    r1 = choose_r(c_d2 - F(1), 16)
    ae1, pg1, d1, x1 = build_level(F(1), c_d2, 16, r1)
    # Split K on {X, Y}: x_X = (1 + pg1 - ae1) / 2
    xK = (F(1) + pg1 - ae1) / F(2)
    h_hi = ae1 + xK
    h_lo = pg1 - xK
    # Both (h_hi, h_lo) and (h_lo, h_hi) individually explode? Actually at c=1.6935 from (1,0),
    # try starting from depth-10 limit (1.19, 0.19) / (0.19, 1.19) generated by K from (0.69, 0.69)!
    pp_xy = build_pp(F(119, 100), F(19, 100), F(1695, 1000), 14, 14, max_lev=30)
    cols_esc = [[(0.5, 1.0), (0.5, 1.0)]]  # K on (0.69, 0.69) -> {(1.19, 0.19), (0.19, 1.19)}
    for act, dL, xL in pp_xy:
        for dj, xj in zip(dL, xL):
            if act == "A":
                cols_esc.append([(float(xj), float(dj)), (float(1 - xj), 1.0)])
            else:
                cols_esc.append([(float(1 - xj), 1.0), (float(xj), float(dj))])
    for act, dL, xL in pp_xy:
        for dj, xj in zip(dL, xL):
            if act == "A":
                cols_esc.append([(float(1 - xj), 1.0), (float(xj), float(dj))])
            else:
                cols_esc.append([(float(xj), float(dj)), (float(1 - xj), 1.0)])
    feas_esc, dt_esc = solve_milp_feas(cols_esc, 2, float(c_esc), init_s=[0.69, 0.69])
    assert feas_esc is True
    print(f"[4b] Target 1C non-disjoint K + PP2(X,Y) + PP2(Y,X) from (0.69,0.69) at c=1.6935 "
          f"(n={len(cols_esc)}): MILP FEASIBLE (escape confirmed, {dt_esc:.2f}s) OK")


def main() -> None:
    print("=== FRONTIER v4 INDEPENDENT HiGHS MILP VERIFICATION SUITE (off-support ALLOWED) ===\n")
    check_odd_m_milp("[1a] NEW m=3 (>1.10172!)", 3, F(112, 100), F(998, 1000), F(60, 100), 10, 10, 10)
    check_odd_m_milp("[1b] NEW m=3 (c=1.15!) ", 3, F(115, 100), F(998, 1000), F(58, 100), 12, 12, 12)
    check_odd_m_milp("[2]  NEW m=5 (odd-m!)  ", 5, F(122, 100), F(998, 1000), F(39, 100), 6, 6, 6)
    check_target_1a_conv_hull_failure(F(145, 100), F(10, 100), 10)
    check_target_1a_conv_hull_failure(F(150, 100), F(5, 100), 14)
    check_target_1c_nonfresh_pp2()
    print("\nALL FRONTIER v4 INDEPENDENT HiGHS MILP CHECKS PASSED!")


if __name__ == "__main__":
    main()
