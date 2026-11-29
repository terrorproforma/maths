#!/usr/bin/env python3
"""Independent exhaustive exact-rational BFS over all 3^33 schedules (off-support included)
for the ultra-compact 3x33 cleaned-helper counterexample from frontier_v2.

Maintains the exact reachable set of 3D discrepancy tuples (Delta_B, Delta_A, Delta_H)
in pure fractions.Fraction arithmetic inside [-c, c]^3 at c = 1001/1000, branching on
ALL 3 rows at every column (including off-support moves), and asserts that the survivor
set is EMPTY after column 33.
"""

from __future__ import annotations

from fractions import Fraction as F
import time

from verify_m3_and_small_m_ladder import build_and_verify_level, build_pp, choose_r


def build_exact_3x33_instance() -> tuple[list[list[F]], list[list[F]]]:
    """Build the exact 3x33 cleaned-helper instance from verify_m3_and_small_m_ladder.py."""
    c_des = F(1002, 1000)
    u = F(995, 1000)
    p1 = F(17, 50)
    k1 = 10
    eta = F(1, 10**6)
    r1 = choose_r(c_des - (F(1) - p1), k1, denom=10000)
    d1, x1, _, term_A = build_and_verify_level(F(1) - p1, c_des, k1, r1)
    delta = term_A - F(int(term_A))
    xc = delta + F(1, 200)
    pp2 = build_pp(u + p1 - F(1), delta - xc, c_des, k_first=4, k_rest=4, max_lev=20)

    x_cols: list[list[F]] = []
    d_cols: list[list[F]] = []
    # J_0 on {B=0, A=1}
    x_cols.append([u, F(1) - u, F(0)])
    d_cols.append([F(1), eta, eta])
    # J_1 on {B=0, H=2}
    x_cols.append([p1, F(0), F(1) - p1])
    d_cols.append([F(1), eta, F(1)])
    # Chain H -> A
    for dj, xj in zip(d1, x1):
        x_cols.append([F(0), F(1) - xj, xj])
        d_cols.append([eta, F(1), dj])
    # Cleanup Z_1 on {H=2, A=1}
    x_cols.append([F(0), F(1) - xc, xc])
    d_cols.append([eta, F(1), eta])
    # Block 2: ping-pong on {B=0, A=1}
    for act, dws, xs, _ in pp2:
        for dj, xj in zip(dws, xs):
            if act == "A":  # B -> A
                x_cols.append([xj, F(1) - xj, F(0)])
                d_cols.append([dj, F(1), eta])
            else:  # A -> B
                x_cols.append([F(1) - xj, xj, F(0)])
                d_cols.append([F(1), dj, eta])
    assert len(x_cols) == 33
    return x_cols, d_cols


def verify_exhaustive_exact_bfs(budget: F = F(1001, 1000)) -> tuple[int, int]:
    """Exhaustive exact-Fraction reachable-state BFS across all 3^33 schedules."""
    x_cols, d_cols = build_exact_3x33_instance()
    states: set[tuple[F, F, F]] = {(F(0), F(0), F(0))}
    peak_states = 1

    for t, (xc, dc) in enumerate(zip(x_cols, d_cols), start=1):
        assert sum(xc) == F(1) and all(v >= 0 for v in xc)
        assert all(F(0) < v <= F(1) for v in dc)
        # Precompute the 3 exact discrepancy increments (one per machine, off-support included)
        deltas = [
            tuple(dc[i] * (xc[i] - (F(1) if i == r else F(0))) for i in range(3))
            for r in range(3)
        ]
        nxt: set[tuple[F, F, F]] = set()
        for s0, s1, s2 in states:
            for d0, d1, d2 in deltas:
                n0, n1, n2 = s0 + d0, s1 + d1, s2 + d2
                if -budget <= n0 <= budget and -budget <= n1 <= budget and -budget <= n2 <= budget:
                    nxt.add((n0, n1, n2))
        states = nxt
        if len(states) > peak_states:
            peak_states = len(states)
        if not states:
            break

    assert len(states) == 0, f"Expected 0 survivors at budget {budget}, found {len(states)}"
    return len(states), peak_states


def main() -> None:
    t0 = time.perf_counter()
    budget = F(1001, 1000)
    survivors, peak = verify_exhaustive_exact_bfs(budget)
    elapsed = time.perf_counter() - t0
    print(
        f"[3x33 Exhaustive Exact-Fraction BFS] budget={budget} ({float(budget):.4f}): "
        f"survivors={survivors} (all 3^33 schedules incl. off-support ruled out), "
        f"peak_states={peak}, elapsed={elapsed:.3f}s -> PASS"
    )


if __name__ == "__main__":
    main()
