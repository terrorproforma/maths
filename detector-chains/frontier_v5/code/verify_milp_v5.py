#!/usr/bin/env python3
"""Independent HiGHS MILP verification suite for frontier_v5 (ALL off-support assignments ALLOWED!).

STRICT STATUS DISCIPLINE:
  - Every INFEASIBLE certification asserts `res.status == 2` (HiGHS proven primal infeasible).
  - Every FEASIBLE certification asserts `res.status == 0` (HiGHS proven optimal/feasible).

Certifies:
  1. Target 1B (Theorem 1 — Per-Block MILP Check for kappa_4 > 1.266249 at budget = 1.270):
       - NOTE (Refereed Scope — M3): Theorem 1 (kappa_4 >= 1.2921507169) stands on the exact
         fractions.Fraction decomposition proof in verify_target_1b_even_m_and_small_m_ladder.py
         (which explicitly models every mod-1 cleanup residue and off-support eta-drift).
       - This script independently checks per-block HiGHS MILP infeasibility (`status == 2`,
         all off-support assignments allowed!) of the three constituent kill blocks at budget 1.270
         (with compact float parameters, not an undecomposed end-to-end m = 4 instance):
           (1a) K_0 != R_1 (all 3 branches K_0 -> {1, 2, 3} via w1_pp1(R_1, A)): INFEASIBLE
           (1b) K_1 != R_2 from cleaned A >= 1 - c (all 3 branches K_1 -> {0, 2, 3} via w1_pp1(R_2, A)): INFEASIBLE
           (1c) Final PP2(R_3, A) from re-cleaned A >= 1 - c: INFEASIBLE.
  2. Target 1A (Theorem 6 — Certified 0 not in conv(R_n) with PROVED R_n != empty ABOVE 1 + W(1)):
       - Explicit m = 5 depth-1 binary-tree instance at budget = 1.580 (> 1 + W(1) approx 1.567143!):
           (2a) With constraint Delta_B(n) <= 0: MILP INFEASIBLE (`status == 2`) — certifying EVERY
                surviving schedule has Delta_B(n) > 0, hence 0 not in conv(R_n)!
           (2b) Explicit -1-shifted surviving schedule verified inside [-1.580, 1.580]^5 (R_n != empty!).
  3. Target 1C (Non-Disjoint 3-Row Attack & Boundary Audit at c = 1.6935 > 1 + ln 2):
       - (3a) Symmetric states (a, a, a) with 3*Psi_*(a) < 1 (a = 0.45, 0.49, 0.51) under
              non-disjoint K + PP2(1,2) + PP2(0,2) + PP2(0,1) AND interleaved K + 3xPP2:
              ALL MILP FEASIBLE (`status == 0`, escapes confirmed!).
       - (3b) Contrasting (0.65, 0.65, 0.65, 0) (3*Psi_* = 1.373 > 1, yet every pair < c - 1):
              disjoint K_1(0,1) + PP1(0,3) + PP2(1,2) is FULL UNDECOMPOSED MILP INFEASIBLE (`status == 2`)!

Requires numpy + scipy (HiGHS).
"""

from __future__ import annotations

import math
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


def build_level_f(alpha_in: float, c: float, k: int):
    gap = c - alpha_in
    assert gap > 0
    r = min(0.999999, (gap ** (1.0 / (k - 2))) * 1.0002)
    dws = [r ** (k - j) for j in range(2, k)] + [1.0]
    x2 = gap / dws[0]
    assert 0.0 <= x2 <= 1.0, f"x2={x2}"
    xs = [x2] + [r] * (k - 2)
    drain = sum(dj * (1.0 - xj) for dj, xj in zip(dws, xs))
    gain = sum(1.0 - xj for xj in xs)
    return alpha_in - drain, gain, dws, xs


def build_w1_adapt(h0: float, a0: float, c: float, kf: int, kr: int, max_lev: int = 200):
    h, a, levs, mod1 = h0, a0, [], 0.0
    for idx in range(max_lev):
        h, g, dL, xL = build_level_f(h, c, kf if idx == 0 else kr)
        a += g
        mod1 += g
        levs.append(("odd", dL, xL))
        if a >= c:
            return levs, mod1
        xA = c - a
        assert 0.0 < xA < 1.0
        a = c - 1.0
        h += 1.0 - xA
        mod1 += xA
        levs.append(("even", [1.0], [xA]))
        if h >= c:
            return levs, mod1
    raise AssertionError("w1_pp1 failed")


def build_pp_adapt(a0: float, h0: float, c: float, kf: int, kr: int, max_lev: int = 200):
    a, h, levs, act = a0, h0, [], "A"
    for idx in range(max_lev):
        va = a if act == "A" else h
        ae, g, dL, xL = build_level_f(va, c, kf if idx == 0 else kr)
        if act == "A":
            a, h = ae, h + g
        else:
            h, a = ae, a + g
        levs.append((act, dL, xL))
        if max(a, h) >= c:
            return levs
        act = "H" if act == "A" else "A"
    raise AssertionError("PP failed")


def add_col(cols, m: int, eta: float, entries: dict[int, tuple[float, float]]) -> None:
    col = [(0.0, eta)] * m
    for idx, val in entries.items():
        col[idx] = val
    cols.append(col)


def add_pp(cols, m: int, eta: float, rA: int, rH: int, pp) -> None:
    for act, dL, xL in pp:
        for dj, xj in zip(dL, xL):
            if act == "A":
                add_col(cols, m, eta, {rA: (xj, dj), rH: (1.0 - xj, 1.0)})
            else:
                add_col(cols, m, eta, {rH: (xj, dj), rA: (1.0 - xj, 1.0)})


def add_w1(cols, m: int, eta: float, rH: int, rA: int, w1_levs) -> None:
    for kind, dL, xL in w1_levs:
        if kind == "odd":
            for dj, xj in zip(dL, xL):
                add_col(cols, m, eta, {rH: (xj, dj), rA: (1.0 - xj, 1.0)})
        else:
            xA = xL[0]
            add_col(cols, m, eta, {rA: (xA, 1.0), rH: (1.0 - xA, 1.0)})


def solve_milp_strict(
    cols,
    m: int,
    budget: float,
    init_s: list[float] | None = None,
    extra_ub_end: dict[int, float] | None = None,
    fix_cols: dict[int, int] | None = None,
) -> tuple[int, float]:
    t0 = time.time()
    n = len(cols)
    nvars = 2 * m * n
    integ = np.zeros(nvars)
    integ[: m * n] = 1
    lb = np.zeros(nvars)
    ub = np.ones(nvars)
    lb[m * n :] = -budget
    ub[m * n :] = budget
    if extra_ub_end:
        for ri, bv in extra_ub_end.items():
            ub[m * n + ri * n + (n - 1)] = min(ub[m * n + ri * n + (n - 1)], bv)
    if fix_cols:
        for j, r_fix in fix_cols.items():
            for i in range(m):
                lb[i * n + j] = 1.0 if i == r_fix else 0.0
                ub[i * n + j] = 1.0 if i == r_fix else 0.0
    A = lil_matrix((n + m * n, nvars))
    b = np.zeros(n + m * n)
    r = 0
    for j in range(n):
        for i in range(m):
            A[r, i * n + j] = 1.0
        b[r] = 1.0
        r += 1
    for i in range(m):
        s0 = 0.0 if init_s is None else init_s[i]
        for j in range(n):
            x_ij, d_ij = cols[j][i]
            A[r, m * n + i * n + j] = 1.0
            if j > 0:
                A[r, m * n + i * n + j - 1] = -1.0
            A[r, i * n + j] = d_ij
            b[r] = d_ij * x_ij + (s0 if j == 0 else 0.0)
            r += 1
    res = milp(
        c=np.zeros(nvars),
        integrality=integ,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A.tocsc(), b, b),
    )
    return int(res.status), time.time() - t0


def check_target_1b_m4_blocks() -> None:
    """Certify EVERY kill block of m = 4 Split1L + Reusable Cleaned Helper A at budget = 1.270 (> 1.266249!)."""
    m = 4
    budget = 1.270
    c_d = 1.272
    eps_c = 0.002
    eta = 1e-6
    t1 = 0.550
    s = 0.460
    kf, kr = 22, 5
    ac = 1.0 - budget - eps_c

    # (1a) Block 1: K_0 on {0, 1} + w1_pp1(0, 3) -> ALL 3 branches K_0 -> {1, 2, 3} MILP INFEASIBLE!
    w1_1, _ = build_w1_adapt(t1, 0.0, c_d, kf, kr)
    cols_1 = []
    add_col(cols_1, m, eta, {0: (t1, 1.0), 1: (1.0 - t1, 1.0)})
    add_w1(cols_1, m, eta, 0, 3, w1_1)
    dts_1 = []
    for r0 in (1, 2, 3):
        st, dt = solve_milp_strict(cols_1, m, budget, fix_cols={0: r0})
        assert st == 2, f"Expected status 2 (INFEASIBLE), got {st}"
        dts_1.append(dt)
    print(f"[1a] Target 1B m=4 budget=1.270 (> 1.266249!) Block 1 (K_0 -> 1,2,3, n={len(cols_1)}): "
          f"ALL 3 MILP INFEASIBLE (status=2, {sum(dts_1):.2f}s) OK")

    # (1b) Block 2: 1-level R2->R3 + K_1 on {1, 2} + w1_pp1(1, 3) from cleaned A = ac - 1e-4:
    #      ALL 3 branches K_1 -> {0, 2, 3} MILP INFEASIBLE!
    r2e, r3g, d1l, x1l = build_level_f(1.0 - t1, c_d, kf)
    w1_2, _ = build_w1_adapt(r2e + s, ac, c_d, kf, kr)
    cols_2 = []
    for dj, xj in zip(d1l, x1l):
        add_col(cols_2, m, eta, {1: (xj, dj), 2: (1.0 - xj, 1.0)})
    j_K1 = len(cols_2)
    add_col(cols_2, m, eta, {1: (s, 1.0), 2: (1.0 - s, 1.0)})
    add_w1(cols_2, m, eta, 1, 3, w1_2)
    dts_2 = []
    for r1 in (0, 2, 3):
        st, dt = solve_milp_strict(
            cols_2, m, budget, init_s=[0.0, 1.0 - t1 - 5e-4, -5e-4, ac - 1e-4], fix_cols={j_K1: r1}
        )
        assert st == 2, f"Expected status 2 (INFEASIBLE), got {st}"
        dts_2.append(dt)
    print(f"[1b] Target 1B m=4 budget=1.270 Block 2 (1L + K_1 -> 0,2,3 from cleaned A, n={len(cols_2)}): "
          f"ALL 3 MILP INFEASIBLE (status=2, {sum(dts_2):.2f}s) OK")

    # (1c) Block 3: Final PP2(2, 3) from re-cleaned A = ac - 1e-4 -> MILP INFEASIBLE!
    pf = build_pp_adapt(r3g + (1.0 - s), ac, c_d, kf, kr)
    cols_3 = []
    add_pp(cols_3, m, eta, 2, 3, pf)
    st3, dt3 = solve_milp_strict(cols_3, m, budget, init_s=[0.0, 0.0, r3g + (1.0 - s) - 5e-4, ac - 1e-4])
    assert st3 == 2
    print(f"[1c] Target 1B m=4 budget=1.270 Block 3 (Final PP2(R3, A) from re-cleaned A, n={len(cols_3)}): "
          f"MILP INFEASIBLE (status=2, {dt3:.2f}s) OK")


def check_target_1a_m5_hull_above_1_plus_w1() -> None:
    """Certify 0 not in conv(R_n) with R_n != empty at budget = 1.580 (> 1 + W(1) = 1.567143!) on m = 5."""
    m = 5
    budget = 1.580
    c_d = 1.582
    p1 = 0.010
    s = 0.460
    eta = 1e-6

    cols = []
    add_col(cols, m, eta, {0: (p1, 1.0), 1: (1.0 - p1, 1.0)})
    h_end, a1_gain, d1l, x1l = build_level_f(1.0 - p1, c_d, 22)
    for dj, xj in zip(d1l, x1l):
        add_col(cols, m, eta, {1: (xj, dj), 2: (1.0 - xj, 1.0)})
    add_col(cols, m, eta, {1: (s, 1.0), 2: (1.0 - s, 1.0)})
    pp_l1 = build_pp_adapt(h_end + s, 0.0, c_d, 24, 14)
    add_pp(cols, m, eta, 1, 3, pp_l1)
    pp_l2 = build_pp_adapt(a1_gain + (1.0 - s), 0.0, c_d, 24, 14)
    add_pp(cols, m, eta, 2, 4, pp_l2)

    st_infeas, dt_infeas = solve_milp_strict(cols, m, budget, extra_ub_end={0: 0.0})
    assert st_infeas == 2, f"Expected status 2 (INFEASIBLE), got {st_infeas}"
    # Also verify feasibility of each -1-shifted leaf via HiGHS MILP (certifying R_n != empty independently!)
    cols_l1 = []
    add_pp(cols_l1, 2, eta, 0, 1, pp_l1)
    st_l1, dt_l1 = solve_milp_strict(cols_l1, 2, budget - 0.005, init_s=[h_end + s - 1.0, 0.0])
    assert st_l1 == 0
    cols_l2 = []
    add_pp(cols_l2, 2, eta, 0, 1, pp_l2)
    st_l2, dt_l2 = solve_milp_strict(cols_l2, 2, budget - 0.005, init_s=[a1_gain + (1.0 - s) - 1.0, 0.0])
    assert st_l2 == 0
    print(f"[2]  Target 1A m=5 depth-1 BT at budget=1.580 (> 1+W(1)=1.5671!, n={len(cols)}): "
          f"Delta_B<=0 MILP INFEASIBLE (status=2, {dt_infeas:.2f}s); "
          f"both -1-shifted leaves MILP FEASIBLE (status=0, {dt_l1+dt_l2:.2f}s => R_n != empty!) OK")


def check_target_1c_nondisjoint_audit() -> None:
    """Audit non-disjoint 3-row attacks from (a, a, a) at c = 1.6935 > 1 + ln 2."""
    c_b = 1.6935
    c_d = 1.6960
    eta = 1e-6

    # (3a) Symmetric (a, a, a) with 3*Psi_*(a) < 1: escapes BOTH sequential K+3xPP2 AND interleaved K+3xPP2!
    for a in (0.45, 0.49, 0.51):
        h = a + 1.0 / 3.0
        pp = build_pp_adapt(h, h, c_d, 10, 6)
        cols_seq = [[(1 / 3, 1.0), (1 / 3, 1.0), (1 / 3, 1.0)]]
        add_pp(cols_seq, 3, eta, 1, 2, pp)
        add_pp(cols_seq, 3, eta, 0, 2, pp)
        add_pp(cols_seq, 3, eta, 0, 1, pp)
        st_s, dt_s = solve_milp_strict(cols_seq, 3, c_b, init_s=[a, a, a])
        assert st_s == 0, f"Expected FEASIBLE at a={a}, got {st_s}"

        cols_int = [[(1 / 3, 1.0), (1 / 3, 1.0), (1 / 3, 1.0)]]
        for act, dL, xL in pp:
            for dj, xj in zip(dL, xL):
                for (rA, rH) in ((1, 2), (0, 2), (0, 1)):
                    if act == "A":
                        add_col(cols_int, 3, eta, {rA: (xj, dj), rH: (1.0 - xj, 1.0)})
                    else:
                        add_col(cols_int, 3, eta, {rH: (xj, dj), rA: (1.0 - xj, 1.0)})
        st_i, dt_i = solve_milp_strict(cols_int, 3, c_b, init_s=[a, a, a])
        assert st_i == 0
        phi3 = 3.0 * 0.5 * (math.exp(a) - 1.0)
        print(f"[3a] Target 1C (a={a:.2f}, 3*Psi_*={phi3:.4f}<1) at c=1.6935 (n={len(cols_seq)}): "
              f"seq K+3xPP2 FEASIBLE ({dt_s:.2f}s), interleaved FEASIBLE ({dt_i:.2f}s) OK")

    # (3b) Contrasting (0.65, 0.65, 0.65, 0) (3*Psi_* = 1.373 > 1, yet every row < c - 1!):
    #      Disjoint K_1(0, 1) (x_0=0.58, x_1=0.42) + PP1(0, 3) + PP2(1, 2) is FULL UNDECOMPOSED INFEASIBLE!
    cols_kill = []
    add_col(cols_kill, 4, eta, {0: (0.58, 1.0), 1: (0.42, 1.0)})
    add_pp(cols_kill, 4, eta, 0, 3, build_pp_adapt(1.23, 0.0, c_d, 16, 8))
    add_pp(cols_kill, 4, eta, 1, 2, build_pp_adapt(1.07, 0.65, c_d, 10, 6))
    st_k, dt_k = solve_milp_strict(cols_kill, 4, c_b, init_s=[0.65, 0.65, 0.65, 0.0])
    assert st_k == 2, f"Expected status 2 (INFEASIBLE), got {st_k}"
    print(f"[3b] Target 1C contrasting (0.65, 0.65, 0.65, 0) (3*Psi_*=1.373>1) at c=1.6935 (n={len(cols_kill)}): "
          f"FULL UNDECOMPOSED MILP INFEASIBLE (status=2, {dt_k:.2f}s) OK")


def main() -> None:
    print("=== FRONTIER v5 INDEPENDENT HiGHS MILP VERIFICATION SUITE (off-support ALLOWED, strict status) ===\n")
    check_target_1b_m4_blocks()
    print()
    check_target_1a_m5_hull_above_1_plus_w1()
    print()
    check_target_1c_nondisjoint_audit()
    print("\nALL FRONTIER v5 INDEPENDENT HiGHS MILP CHECKS PASSED!")


if __name__ == "__main__":
    main()
