#!/usr/bin/env python3
"""Independent HiGHS MILP verification suite for frontier_v6 (ALL off-support assignments ALLOWED!).

STRICT STATUS DISCIPLINE:
  - Every INFEASIBLE certification asserts `res.status == 2` (HiGHS proven primal infeasible).
  - Every FEASIBLE certification asserts `res.status == 0` (HiGHS proven optimal/feasible).

Certifies:
  1. Target 1C (Off-Support Asymmetry & Escape of frontier_v5 Loopholes (a) and (b) at c = 1.6935 > 1 + ln 2):
       (1a) m = 2 -c-PP2(-0.71, -0.70): MILP INFEASIBLE (status == 2);
            m = 3 -c-PP2(-0.71, -0.70, +0.30) EVEN WITH d_2 = 1.0: MILP FEASIBLE (status == 0) -- off-support collapse!
       (1b) Loophole (a): m = 3 (-1.18, 0, 0) [Psi_* = 0.9869 < 1] + col(0.45, 0.275, 0.275) + 3x negPP:
            MILP FEASIBLE (status == 0) AND escapes ALL THE WAY into safe cube [-0.69, 0.69]^3!
       (1c) Loophole (b1):
            - Existential 4-column reachability of (-0.40)^4 -> (-1.15, -0.15^3) from (0,0,0,0) verified (status == 0);
            - m = 4 (-1.15, -0.15, -0.15, -0.15) + 3x negPP((0,1)+(0,2)+(0,3)):
              MILP FEASIBLE (status == 0) AND escapes ALL THE WAY into safe cube [-0.69, 0.69]^4!
  2. Target 1C (Theorem 2 -- Sharp Boundary of S_- < m/2 via Multi-Row -c-Side Forced Chains at c = 1.6935):
       (2a) m = 3 (-1.40, -1.40, 0) under 2-to-1 -c-side forced chain: FULL UNDECOMPOSED MILP INFEASIBLE (status == 2)!
       (2b) m = 3 (-1.662, 0, 0) [S_- = 1.4689 < 1.5!] under 1-to-2 -c-side forced chain:
            FULL UNDECOMPOSED MILP INFEASIBLE (status == 2)!
  3. Target 1B (Theorem 8 -- Coupled {B, A} Cleanup Probe on m = 3 at c = 1.225 > 1.221604):
       (3a) Residue A = +0.75 dies under Z + interleaved (status == 2);
       (3b) Residue A = -0.25 escapes Z + interleaved (status == 0), AND on Z -> B survivor (0.048, +0.45)
            steers through pp_BA into [-0.22, 0.22]^2 subset [-(c-1), c-1]^2 (status == 0)!

Requires numpy + scipy (HiGHS).
"""

from __future__ import annotations

import time
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


def solve_milp_strict(
    cols,
    m: int,
    budget: float,
    init_s: list[float] | None = None,
    end_lb: list[float] | None = None,
    end_ub: list[float] | None = None,
    time_limit: float = 60.0,
) -> tuple[int, float, list[float] | None]:
    t0 = time.time()
    n = len(cols)
    nvars = 2 * m * n
    integ = np.zeros(nvars)
    integ[: m * n] = 1
    lb = np.zeros(nvars)
    ub = np.ones(nvars)
    lb[m * n :] = -budget
    ub[m * n :] = budget
    if end_lb is not None:
        for i in range(m):
            lb[m * n + i * n + (n - 1)] = max(lb[m * n + i * n + (n - 1)], end_lb[i])
    if end_ub is not None:
        for i in range(m):
            ub[m * n + i * n + (n - 1)] = min(ub[m * n + i * n + (n - 1)], end_ub[i])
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
        options={"time_limit": time_limit},
    )
    sol_s = [float(res.x[m * n + i * n + (n - 1)]) for i in range(m)] if res.status == 0 else None
    return int(res.status), time.time() - t0, sol_s


def build_level_f(alpha_in: float, c: float, k: int, r_mult: float = 1.0002):
    gap = c - alpha_in
    assert gap > 0
    r = min(0.999999, (gap ** (1.0 / (k - 2))) * r_mult)
    dws = [r ** (k - j) for j in range(2, k)] + [1.0]
    x2 = gap / dws[0]
    assert 0.0 <= x2 <= 1.0
    xs = [x2] + [r] * (k - 2)
    drain = sum(dj * (1.0 - xj) for dj, xj in zip(dws, xs))
    gain = sum(1.0 - xj for xj in xs)
    return alpha_in - drain, gain, dws, xs


def build_pp_adapt(a0: float, h0: float, c: float, kf: int, kr: int, max_lev: int = 250, r_mult: float = 1.0002):
    a, h, levs, act = a0, h0, [], "A"
    for idx in range(max_lev):
        va = a if act == "A" else h
        ae, g, dL, xL = build_level_f(va, c, kf if idx == 0 else kr, r_mult=r_mult)
        if act == "A":
            a, h = ae, h + g
        else:
            h, a = ae, a + g
        levs.append((act, dL, xL))
        if max(a, h) >= c:
            return levs
        act = "H" if act == "A" else "A"
    raise AssertionError("PP failed")


def add_neg_pp_d1(cols, m: int, rA: int, rH: int, pp) -> None:
    for act, dL, xL in pp:
        for dj, xj in zip(dL, xL):
            col = [(0.0, 1.0)] * m
            if act == "A":
                col[rA] = (1.0 - xj, dj)
                col[rH] = (xj, 1.0)
            else:
                col[rH] = (1.0 - xj, dj)
                col[rA] = (xj, 1.0)
            cols.append(col)


def add_pos_pp_eta(cols, m: int, eta: float, rA: int, rH: int, pp) -> None:
    for act, dL, xL in pp:
        for dj, xj in zip(dL, xL):
            col = [(0.0, eta)] * m
            if act == "A":
                col[rA] = (xj, dj)
                col[rH] = (1.0 - xj, 1.0)
            else:
                col[rH] = (xj, dj)
                col[rA] = (1.0 - xj, 1.0)
            cols.append(col)


def check_target_1c_loophole_escapes() -> None:
    c_b = 1.6935
    c_d = 1.7000

    # (1a) Off-support collapse of -c-PP2 from m = 2 to m = 3:
    pp_71 = build_pp_adapt(0.71, 0.70, 1.6980, 12, 8)
    cols2 = []
    add_neg_pp_d1(cols2, 2, 0, 1, pp_71)
    st2, dt2, _ = solve_milp_strict(cols2, 2, c_b, init_s=[-0.71, -0.70])
    assert st2 == 2
    cols3 = []
    add_neg_pp_d1(cols3, 3, 0, 1, pp_71)
    st3, dt3, s3 = solve_milp_strict(cols3, 3, c_b, init_s=[-0.71, -0.70, 0.30])
    assert st3 == 0
    print(f"[1a] Target 1C Off-Support Collapse: m=2 -c-PP2(-0.71,-0.70) INFEASIBLE (status=2, {dt2:.2f}s); "
          f"m=3 (-0.71,-0.70,+0.30) [d_2=1.0] FEASIBLE (status=0, {dt3:.2f}s) OK")

    # (1b) Loophole (a): m = 3 (-1.18, 0, 0) + col + 3xnegPP escapes into safe cube [-0.69, 0.69]^3!
    pp_73 = build_pp_adapt(0.73, 0.725, c_d, 10, 6, r_mult=1.001)
    cols_a = [[(0.45, 1.0), (0.275, 1.0), (0.275, 1.0)]]
    add_neg_pp_d1(cols_a, 3, 0, 1, pp_73)
    add_neg_pp_d1(cols_a, 3, 0, 2, pp_73)
    add_neg_pp_d1(cols_a, 3, 1, 2, pp_73)
    st_a, dt_a, s_a = solve_milp_strict(
        cols_a, 3, c_b, init_s=[-1.18, 0.0, 0.0], end_lb=[-0.69] * 3, end_ub=[0.69] * 3
    )
    assert st_a == 0
    print(f"[1b] Target 1C Loophole (a) (-1.18,0,0)+col+3xnegPP (n={len(cols_a)}): "
          f"FEASIBLE into [-0.69,0.69]^3 (status=0, {dt_a:.2f}s, end={[round(v, 3) for v in s_a]}) OK")

    # (1c) Loophole (b1): Existential reachability from (0,0,0,0) AND escape from (-1.15, -0.15^3) into [-0.69,0.69]^4!
    eta = 1e-6
    cols_reach = []
    for i in range(4):
        col = [(0.4 / 3.0, eta)] * 4
        col[i] = (0.6, 1.0)
        cols_reach.append(col)
    cols_reach.append([(0.25, 1.0)] * 4)
    st_r, dt_r, s_r = solve_milp_strict(
        cols_reach, 4, c_b, init_s=[0.0] * 4,
        end_lb=[-1.151, -0.151, -0.151, -0.151],
        end_ub=[-1.149, -0.149, -0.149, -0.149],
    )
    assert st_r == 0

    pp_115 = build_pp_adapt(1.15, 0.15, c_d, 10, 6, r_mult=1.001)
    cols_b = []
    add_neg_pp_d1(cols_b, 4, 0, 1, pp_115)
    add_neg_pp_d1(cols_b, 4, 0, 2, pp_115)
    add_neg_pp_d1(cols_b, 4, 0, 3, pp_115)
    st_b, dt_b, s_b = solve_milp_strict(
        cols_b, 4, c_b, init_s=[-1.15, -0.15, -0.15, -0.15], end_lb=[-0.69] * 4, end_ub=[0.69] * 4
    )
    assert st_b == 0
    print(f"[1c] Target 1C Loophole (b1): (0)^4 -> (-1.15,-0.15^3) existentially reachable (status=0, {dt_r:.3f}s); "
          f"+3xnegPP (n={len(cols_b)}) FEASIBLE into [-0.69,0.69]^4 (status=0, {dt_b:.2f}s) OK")

    # (1d) Non-forced m=2 split on (+1.185, 0) [Psi_* = 0.992 < 1] where BOTH branches are individually PP2-explosive:
    #      escapes sequential AND interleaved 2xPP2!
    pp0 = build_pp_adapt(0.7597, 0.6553, 1.6960, 14, 8)
    pp1 = build_pp_adapt(1.2887, -0.1597, 1.6960, 14, 8)
    l0, l1 = [], []
    add_pos_pp_eta(l0, 2, eta, 0, 1, pp0)
    add_pos_pp_eta(l1, 2, eta, 0, 1, pp1)
    cols_m2 = [[(0.196, 0.529), (0.804, 0.815)]]
    for i in range(max(len(l0), len(l1))):
        if i < len(l1):
            cols_m2.append(l1[i])
        if i < len(l0):
            cols_m2.append(l0[i])
    st_m2, dt_m2, _ = solve_milp_strict(cols_m2, 2, c_b, init_s=[1.185, 0.0])
    assert st_m2 == 0
    print(f"[1d] Target 1C Non-forced m=2 split (+1.185,0)+interleaved 2xPP2 (n={len(cols_m2)}): "
          f"FEASIBLE (status=0, {dt_m2:.2f}s) OK")


def check_target_1c_sharp_boundary_kills() -> None:
    c_b = 1.6935
    c_d = 1.6960

    # (2a) 2-to-1 -c-side forced chain kills m = 3 (-1.40, -1.40, 0) [status == 2]!
    cols_2to1 = []
    a0, a1 = 1.40, 1.40
    for _ in range(400):
        g0, g1 = c_d - a0, c_d - a1
        if g0 >= 0.985 and g1 >= 0.985:
            break
        x0 = 0.01 if g0 < 0.985 else 0.0
        x1 = 0.01 if g1 < 0.985 else 0.0
        d0 = min(1.0, g0 / (1.0 - x0)) if g0 < 0.985 else 1.0
        d1 = min(1.0, g1 / (1.0 - x1)) if g1 < 0.985 else 1.0
        cols_2to1.append([(x0, d0), (x1, d1), (1.0 - x0 - x1, 1.0)])
        a0 -= d0 * x0
        a1 -= d1 * x1
    st1, dt1, _ = solve_milp_strict(cols_2to1, 3, c_b, init_s=[-1.40, -1.40, 0.0])
    assert st1 == 2
    print(f"[2a] Target 1C Theorem 2: m=3 (-1.40,-1.40,0) 2-to-1 -c chain (n={len(cols_2to1)}): "
          f"FULL MILP INFEASIBLE (status=2, {dt1:.3f}s) OK")

    # (2b) 1-to-2 -c-side forced chain kills m = 3 (-1.662, 0, 0) [S_- = 1.4689 < 1.5!] [status == 2]!
    cols_1to2 = []
    h = 1.662
    for _ in range(800):
        gap = c_d - h
        if gap >= 0.995:
            break
        x0 = 0.005
        d0 = gap / (1.0 - x0)
        if d0 > 1.0:
            break
        x1 = 0.5 * (1.0 - x0)
        cols_1to2.append([(x0, d0), (x1, 1.0), (x1, 1.0)])
        h -= d0 * x0
    st2, dt2, _ = solve_milp_strict(cols_1to2, 3, c_b, init_s=[-1.662, 0.0, 0.0])
    assert st2 == 2
    print(f"[2b] Target 1C Theorem 2: m=3 (-1.662,0,0) [S_-=1.4689<1.5] 1-to-2 -c chain (n={len(cols_1to2)}): "
          f"FULL MILP INFEASIBLE (status=2, {dt2:.3f}s) OK")


def check_target_1b_coupled_cleanup_probe() -> None:
    c_b = 1.225
    c_d = 1.226
    eta = 1e-6
    p1 = 0.573
    pp_BA = build_pp_adapt(0.798, -0.55, c_d, 25, 10)
    pp_AB = build_pp_adapt(0.45, 0.048, c_d, 25, 10)

    # Interleaved Z + (pp_BA, pp_AB): A=+0.75 dies (status=2), A=-0.25 escapes (status=0)!
    l_BA, l_AB = [], []
    add_pos_pp_eta(l_BA, 3, eta, 0, 1, pp_BA)
    add_pos_pp_eta(l_AB, 3, eta, 1, 0, pp_AB)
    cols_int = [[(0.30, 0.75), (0.70, 1.0), (0.0, eta)]]
    for i in range(max(len(l_BA), len(l_AB))):
        if i < len(l_BA):
            cols_int.append(l_BA[i])
        if i < len(l_AB):
            cols_int.append(l_AB[i])
    st_p, dt_p, _ = solve_milp_strict(cols_int, 3, c_b, init_s=[p1, 0.75, 0.0])
    assert st_p == 2
    st_m, dt_m, _ = solve_milp_strict(cols_int, 3, c_b, init_s=[p1, -0.25, 0.0])
    assert st_m == 0

    # Sequential Z -> B survivor (0.048, +0.45) steers through pp_BA into safe square [-0.22, 0.22]^2!
    cols_ba = []
    add_pos_pp_eta(cols_ba, 2, eta, 0, 1, pp_BA)
    st_sq, dt_sq, s_sq = solve_milp_strict(
        cols_ba, 2, c_b, init_s=[0.048, 0.45], end_lb=[-0.22, -0.22], end_ub=[0.22, 0.22]
    )
    assert st_sq == 0
    print(f"[3]  Target 1B Coupled Cleanup Probe (c=1.225 > 1.221604): A=+0.75 INFEASIBLE (status=2, {dt_p:.2f}s); "
          f"A=-0.25 escapes Z+interleaved (status=0, {dt_m:.2f}s) AND Z->B steers into [-0.22,0.22]^2 "
          f"(status=0, {dt_sq:.2f}s, end={[round(v, 3) for v in s_sq]}) OK")


def main() -> None:
    print("=== FRONTIER v6 INDEPENDENT HiGHS MILP VERIFICATION SUITE (off-support ALLOWED, strict status) ===\n")
    check_target_1c_loophole_escapes()
    print()
    check_target_1c_sharp_boundary_kills()
    print()
    check_target_1b_coupled_cleanup_probe()
    print("\nALL FRONTIER v6 INDEPENDENT HiGHS MILP CHECKS PASSED!")


if __name__ == "__main__":
    main()
