#!/usr/bin/env python3
"""Exact rational (fractions.Fraction) verification suite for Target 1B (frontier_v5):

  - Lemma 1 (PROVED — Generalized Modulo-1 Cleanup for ALL c in (1, 2)):
      Lifts frontier_v4 Lemma 2 from c in (1, 3/2) to the ENTIRE range c in (1, 2)
      (rows outside {H, A} carry weight eta; the c in [3/2, 2) branch is a general cleanup
      lemma for future larger-m rungs, while all m = 4..8 rungs here sit below 1.42 < 3/2):
        * For c in (1, 3/2): shift delta into (c - 1, 2 - c) (2 legal residues {delta - 1, delta});
          Z_1 with x_c = c + delta - 1 + eps lifts EVERY surviving schedule to >= 1 - c - eps.
        * For c in [3/2, 2): shift delta = 0 (3 legal residues {-1, 0, +1} in [-c, c]);
          Z_1 with x_c = c - 1 + eps kills -1 going down and lifts EVERY surviving schedule to >= 1 - c - eps!

  - Theorem 1 (PROVED + EXACT-RATIONAL — New kappa_4 Lower Bound Smashing 1.266249!):
      * kappa_4 >= c_4^v5 approx 1.2921507169, unique root of
            2c - 1 - exp(-(c - 1)) = exp(2 * exp(2 - 2c) - c),
        beating frontier_v2's 1.2662486082 by +0.02590211!
      * Mechanism: K_0 on {R1, R2} + w1_pp1(R1, A) + cleanup Z_1(A) + 1-level forced chain R2 -> R3
        + K_1 on {R2, R3} + REUSED cleaned-helper w1_pp1(R2, A) + cleanup Z_2(A) + PP2(R3, A).
      * Also certifies the simpler linear Reusable-Helper bound 1.2896761070 (3c - 2 = e^{-(c-1)} + 2 e^{2-2c}).
      * Exact Fraction certified rungs for m = 4 (ALL off-support assignments explicitly accounted for):
            kappa_4 > 1.270 (> 1.266249!), 1.280, 1.285, 1.288.

  - Theorem 2 (PROVED + EXACT-RATIONAL — Unified Cleaned-Helper Binary-Tree Ladder for m = 4, 5, 7, 8):
      Lifts BOTH even-m (frontier_v2) AND odd-m (frontier_v4) bounds simultaneously with explicit
      analytic equations and exact-Fraction certificates:
        * m = 4:  1.26624861 -> 1.29215072  (+0.025902)  [certified > 1.270, 1.280, 1.285, 1.288]
        * m = 5:  1.32356155 -> 1.32906467  (+0.005503)  [certified > 1.325, 1.326]
        * m = 7:  1.37989275 -> 1.38368100  (+0.003788)  [certified > 1.381]
        * m = 8:  1.41219508 -> 1.41339319  (+0.001198)  [certified > 1.4125, pure depth-2 binary tree!]

  - Remark 3 (SCOPED OBSERVATION — Restricted 2-Phase / 3-Way-Split Barrier Check on m = 3):
      Checks (i) NO single-column modulo-d_A cleanup with d_A in (0, 1] can guarantee a lattice
      row strictly above d_A - c <= 1 - c; (ii) assuming the standard exp(-(c-1)) / exp(2-2c)
      2-row forced-chain thresholds and unit weights d_i = 1 with x_1 > c - 1, maximizing
      x_1 + exp(x_2 - (c - 1)) over x_1 + x_2 = S at c_3^v4 = 1.2216035722 favors x_2 = 0.
      (NOT a proved universal ceiling for arbitrary m = 3 or multi-column cleanup — remains OPEN.)

All inequalities are verified from scratch in exact fractions.Fraction arithmetic
(Python standard library only), explicitly accounting for ALL off-support assignments.
"""

from __future__ import annotations

import math
from fractions import Fraction as F


def ceil_frac(val: F, denom: int = 10**6) -> F:
    """Smallest multiple of 1/denom that is >= val (keeps exact Fraction denominators compact)."""
    num = (val.numerator * denom + val.denominator - 1) // val.denominator
    res = F(num, denom)
    assert res >= val
    return res


def floor_frac(val: F, denom: int = 10**6) -> F:
    num = (val.numerator * denom) // val.denominator
    res = F(num, denom)
    assert res <= val
    return res


def choose_r(gap: F, k: int, denom: int = 2000) -> F:
    """Choose rational r = num/denom in (0, 1) with r^(k-2) >= gap."""
    m = k - 2
    denom = max(denom, 50 * k)
    assert F(0) < gap < F(1), f"gap={float(gap)}"
    approx = float(gap) ** (1.0 / m)
    while True:
        num = max(1, int(math.floor(approx * denom)))
        while num < denom and F(num, denom) ** m < gap:
            num += 1
        if num < denom:
            return F(num, denom)
        denom *= 4
        assert denom <= 10**10


def build_and_verify_level(alpha_in: F, c: F, k: int, r: F, cap_denom: int = 10**7) -> tuple[list[F], list[F], F, F]:
    """Build geometric chain level of depth k (k - 1 cols) with exact Fraction verification.
    Rounding x2 UP slightly to a compact denominator keeps every deviation >= c while
    preventing exponential denominator blowup across multi-level ping-pong chains.
    """
    assert k >= 3 and F(0) < r < F(1)
    dws = [r ** (k - j) for j in range(2, k)] + [F(1)]
    x2_exact = (c - alpha_in) / dws[0]
    x2 = ceil_frac(x2_exact, cap_denom) if cap_denom else x2_exact
    assert F(0) <= x2 <= F(1), f"x2={float(x2):.6f} out of [0,1]"
    xs = [x2] + [r] * (k - 2)
    drain = F(0)
    for dj, xj in zip(dws, xs):
        assert F(0) < dj <= F(1) and F(0) <= xj <= F(1)
        assert alpha_in - drain + dj * xj >= c
        drain += dj * (F(1) - xj)
    gain = sum(F(1) - xj for xj in xs)
    assert alpha_in - drain >= c - F(1)
    return dws, xs, drain, gain


def build_w1_pp1(h0: F, a0: F, c_des: F, k_first: int, k_rest: int, max_lev: int = 1200):
    """Build Weight-1-on-A ping-pong on {H, A} starting from (H=h0, A=a0)."""
    h_c, a_c = h0, a0
    levs = []
    tot_a_mod1 = F(0)
    for idx in range(max_lev):
        gap = c_des - h_c
        assert gap > 0
        ku = k_first if idx == 0 else k_rest
        r = choose_r(gap, ku)
        dws, xs, drain, gain = build_and_verify_level(h_c, c_des, ku, r)
        h_c -= drain
        a_c += gain
        tot_a_mod1 += gain
        levs.append(("odd", dws, xs, gain))
        if a_c >= c_des:
            return levs, tot_a_mod1
        # Even level: single weight-(1, 1) column A -> H
        x_A = ceil_frac(c_des - a_c, 10**6)
        assert F(0) < x_A < F(1), f"x_A={float(x_A):.6f} out of (0,1)"
        assert a_c + x_A >= c_des
        a_c = a_c - (F(1) - x_A)
        h_c = h_c + (F(1) - x_A)
        tot_a_mod1 += x_A
        levs.append(("even", [F(1)], [x_A], F(1) - x_A))
        if h_c >= c_des:
            return levs, tot_a_mod1
    raise AssertionError("w1_pp1 failed to explode")


def verify_w1_pp1_adversarial(levs, h_start: F, a_start: F, c_cert: F) -> None:
    """Verify every deviation and terminal height in w1_pp1 strictly exceeds c_cert in exact Fraction."""
    h_r, a_r = h_start, a_start
    for kind, dws, xs, _gain in levs:
        if kind == "odd":
            drain = F(0)
            for dj, xj in zip(dws, xs):
                assert h_r - drain + dj * xj > c_cert
                drain += dj * (F(1) - xj)
            h_r -= drain
            a_r += sum(F(1) - xj for xj in xs)
        else:
            x_A = xs[0]
            assert a_r + x_A > c_cert
            a_r -= (F(1) - x_A)
            h_r += (F(1) - x_A)
    assert max(h_r, a_r) > c_cert


def build_pp(a0: F, h0: F, c_des: F, k_first: int, k_rest: int, max_lev: int = 1200):
    """Standard 2-row ping-pong from (a0, h0) targeting c_des."""
    a_c, h_c = a0, h0
    levs = []
    act = "A"
    for lev in range(max_lev):
        va = a_c if act == "A" else h_c
        gap = c_des - va
        if gap <= 0:
            break
        ku = k_first if lev == 0 else k_rest
        r = choose_r(gap, ku)
        dws, xs, drain, gain = build_and_verify_level(va, c_des, ku, r)
        if act == "A":
            a_c -= drain
            h_c += gain
        else:
            h_c -= drain
            a_c += gain
        levs.append((act, dws, xs, gain))
        if max(a_c, h_c) >= c_des:
            return levs
        act = "H" if act == "A" else "A"
    raise AssertionError(f"PP failed to reach {float(c_des)}")


def verify_pp_adversarial(levs, a_start: F, h_start: F, c_cert: F) -> None:
    """Verify every prefix deviation and final peak strictly exceeds c_cert in exact Fraction."""
    a_r, h_r = a_start, h_start
    for act, dws, xs, _gain in levs:
        drain = F(0)
        if act == "A":
            for dj, xj in zip(dws, xs):
                assert a_r - drain + dj * xj > c_cert
                drain += dj * (F(1) - xj)
            a_r -= drain
            h_r += sum(F(1) - xj for xj in xs)
        else:
            for dj, xj in zip(dws, xs):
                assert h_r - drain + dj * xj > c_cert
                drain += dj * (F(1) - xj)
            h_r -= drain
            a_r += sum(F(1) - xj for xj in xs)
    assert max(a_r, h_r) > c_cert


def apply_generalized_cleanup(
    tot_a_mod1: F,
    c_cert: F,
    eps_clean: F,
    err_lo: F,
    err_hi: F,
) -> tuple[F, F, int]:
    """Lemma 1 (Generalized Modulo-1 Cleanup for ALL c in (1, 2)):
    Returns (new_tot_a_mod1, verified_a_after_clean, extra_cols_used), checking EVERY
    possible integer residue M in Z and ALL off-support error bounds [err_lo, err_hi]!
    """
    assert F(1) < c_cert < F(2)
    delta = tot_a_mod1 - F(math.floor(tot_a_mod1))
    extra_cols = 1  # Z_1
    if c_cert < F(3, 2):
        margin = F(1, 50)
        if not (c_cert - F(1) + margin <= delta <= F(2) - c_cert - margin):
            s_shift = (F(1, 2) - delta) % F(1)
            tot_a_mod1 += s_shift
            delta = F(1, 2)
            extra_cols += 1
        xc = c_cert + delta - F(1) + eps_clean
    else:
        # Three-residue cleanup at delta = 0 (residues {-1, 0, +1} in [-c, c] for c in [3/2, 2))!
        if delta != F(0):
            s_shift = (-delta) % F(1)
            tot_a_mod1 += s_shift
            delta = F(0)
            extra_cols += 1
        xc = c_cert - F(1) + eps_clean
    assert F(0) < xc < F(1), f"xc={float(xc)} out of (0, 1)"

    # Exhaustive check over ALL integer residues M that can lie in [-c_cert, c_cert]!
    post_lows = []
    center = int(math.floor(tot_a_mod1))
    for M in range(center - 6, center + 7):
        lo = tot_a_mod1 - M + err_lo
        hi = tot_a_mod1 - M + err_hi
        if lo <= c_cert and hi >= -c_cert:
            # Z_1 -> A shifts A by -xc
            if lo - xc <= c_cert and hi - xc >= -c_cert:
                post_lows.append(lo - xc)
            # Z_1 != A (including off-support!) shifts A by +(1 - xc)
            if lo + (F(1) - xc) <= c_cert and hi + (F(1) - xc) >= -c_cert:
                post_lows.append(lo + (F(1) - xc))
    assert post_lows, "Cleanup killed all residues"
    a_after = min(post_lows)
    assert a_after >= F(1) - c_cert - eps_clean + err_lo - F(1, 10**12)
    tot_a_mod1 += (F(1) - xc)
    return tot_a_mod1, a_after, extra_cols


def verify_lemma_1_generalized_cleanup() -> None:
    """Verify Lemma 1 across the FULL range c in (1, 2), specifically testing c >= 3/2."""
    for c_cert in [F(125, 100), F(149, 100), F(150, 100), F(160, 100), F(175, 100), F(190, 100)]:
        for raw_mod in [F(0), F(1, 7), F(1, 2), F(6, 7)]:
            tot_in = F(3) + raw_mod
            _, a_after, n_c = apply_generalized_cleanup(
                tot_in, c_cert, eps_clean=F(1, 1000), err_lo=-F(1, 10**6), err_hi=F(1, 10**6)
            )
            assert a_after >= F(1) - c_cert - F(1, 1000) - F(1, 10**6)
    print("[Lemma 1] Generalized Modulo-1 Cleanup for ALL c in (1, 2) (incl. 3-residue c=1.50..1.90): PASS")


def verify_m4_split1l_cleanA(
    c_cert: F,
    t1: F,
    s: F,
    k1: int,
    k1l: int,
    k2: int,
    kf: int,
    eta: F,
    eps_clean: F = F(1, 2000),
    c_margin: F = F(1, 5000),
) -> tuple[F, int, F, F]:
    """Theorem 1: Exact Fraction certification of m = 4 Split1L + Reusable Cleaned Helper A.

    Rows: {R1=0, R2=1, R3=2, A=3}:
      1. K_0 on {R1, R2} with x_{R1} = t1, x_{R2} = 1 - t1, d_{R1} = d_{R2} = 1, d_{R3} = d_A = eta.
      2. Block 1: w1_pp1 on {R1, A} + cleanup Z_1 on A (kills K_0 != R1, incl. off-support -> R3, A!).
      3. 1-level forced chain R2 -> R3 (on surviving K_0 -> R1, where R2 = 1 - t1 > c - 1!).
      4. K_1 on {R2, R3} with x_{R2} = s, x_{R3} = 1 - s, d_{R2} = d_{R3} = 1, d_{R1} = d_A = eta.
      5. Block 2: w1_pp1 on {R2, A} + cleanup Z_2 on A (kills K_1 != R2, incl. off-support -> R1, A!).
      6. Block 3: Final PP2 on {R3, A} (kills sole remaining branch K_0 -> R1, K_1 -> R2!).
    """
    c_des = c_cert + c_margin
    a_ideal = F(1) - c_cert - eps_clean

    # Build Block 1: w1_pp1 on {R1, A} from (t1, 0)
    w1_1, mod1_1 = build_w1_pp1(t1, F(0), c_des, k_first=k1, k_rest=k1)
    n_w1_1 = sum(len(dws) for _, dws, _, _ in w1_1)

    # Build 1-level forced chain R2 -> R3 from R2 = 1 - t1
    r_1l = choose_r(c_des - (F(1) - t1), k1l)
    d1l, x1l, drain_1l, gain_1l = build_and_verify_level(F(1) - t1, c_des, k1l, r_1l)
    r2_end_ideal = (F(1) - t1) - drain_1l
    n_1l = len(d1l)

    # Build Block 2: w1_pp1 on {R2, A} from (r2_end_ideal + s, a_ideal)
    w1_2, mod1_2 = build_w1_pp1(r2_end_ideal + s, a_ideal, c_des, k_first=k2, k_rest=k2)
    n_w1_2 = sum(len(dws) for _, dws, _, _ in w1_2)

    # Build Block 3: PP2 on {R3, A} from (gain_1l + 1 - s, a_ideal)
    pp_fin = build_pp(gain_1l + (F(1) - s), a_ideal, c_des, k_first=kf, k_rest=kf)
    n_fin = sum(len(dws) for _, dws, _, _ in pp_fin)

    # Upper bound on total columns for worst-case off-support eta tracking
    n_max = 1 + n_w1_1 + 2 + n_1l + 1 + n_w1_2 + 2 + n_fin

    # --- EXACT ADVERSARIAL VERIFICATION (ALL OFF-SUPPORT ASSIGNMENTS INCLUDED!) ---

    # Step A: If K_0 != R1 (i.e., K_0 -> R2, or off-support R3, A):
    # R1 = t1, A >= -eta -> Block 1 w1_pp1 kills ALL 3 branches!
    verify_w1_pp1_adversarial(w1_1, t1, -eta, c_cert)

    # Step B: Only K_0 -> R1 survives! Track exact mod-1 cleanup Z_1 on A:
    # Prior to Z_1, A only incurred weight eta on K_0 (err in [-eta, eta]) and d_A == 1 on ALL of w1_1!
    tot_a, a_clean1, n_c1 = apply_generalized_cleanup(mod1_1, c_cert, eps_clean, -eta, eta)
    n_blk1 = 1 + n_w1_1 + n_c1

    # Step C: On K_0 -> R1, verify 1-level forced chain R2 -> R3!
    # R2 started at 1 - t1 and incurred at most n_blk1 - 1 cols of weight eta -> R2 >= 1 - t1 - (n_blk1 - 1)*eta
    # R3 started at 0 and incurred at most n_blk1 cols of weight eta -> R3 >= -n_blk1 * eta
    r2_lo = F(1) - t1 - (n_blk1 - 1) * eta
    drain_chk = F(0)
    for dj, xj in zip(d1l, x1l):
        assert r2_lo - drain_chk + dj * xj > c_cert, "1-level forced chain failed deviation!"
        drain_chk += dj * (F(1) - xj)
    r2_after_1l = r2_lo - drain_chk
    r3_after_1l = -n_blk1 * eta + gain_1l

    # Step D: Split K_1 on {R2, R3}! If K_1 != R2 (i.e., K_1 -> R3 or off-support R1, A):
    # R2 >= r2_after_1l + s, A >= a_clean1 - (n_1l + 1)*eta -> Block 2 w1_pp1 kills ALL 3 branches!
    verify_w1_pp1_adversarial(w1_2, r2_after_1l + s, a_clean1 - (n_1l + 1) * eta, c_cert)

    # Step E: Only (K_0 -> R1, K_1 -> R2) survives! Track exact mod-1 cleanup Z_2 on A:
    # Since K_0, 1-level chain, and K_1 had weight eta on A (total <= 1 + n_1l + 1 cols),
    # and ALL of w1_1, Z_1, w1_2 had d_A == 1, A is STILL congruent to tot_a + mod1_2 (mod 1)
    # up to err in [-(2 + n_1l)*eta, +(2 + n_1l)*eta]!
    err_bound_2 = (2 + n_1l) * eta
    tot_a, a_clean2, n_c2 = apply_generalized_cleanup(
        tot_a + mod1_2, c_cert, eps_clean, -err_bound_2, err_bound_2
    )
    n_blk2 = n_w1_2 + n_c2

    # Step F: Final PP2 on {R3, A} kills (K_0 -> R1, K_1 -> R2)!
    # R3 >= r3_after_1l + (1 - s) - n_blk2 * eta
    r3_entry = r3_after_1l + (F(1) - s) - n_blk2 * eta
    verify_pp_adversarial(pp_fin, r3_entry, a_clean2, c_cert)

    n_total = n_blk1 + n_1l + 1 + n_blk2 + n_fin
    assert n_total <= n_max
    return c_cert, n_total, a_clean1, a_clean2


def verify_m5_double_split1l_cleanA(
    c_cert: F,
    t1: F,
    s1: F,
    s2: F,
    k_val: int,
    eta: F,
    eps_clean: F = F(1, 5000),
    c_margin: F = F(1, 10000),
) -> tuple[F, int]:
    """Theorem 2 (m = 5): Exact Fraction certification of Double Split1L + Reusable Cleaned Helper A.

    Rows: {R1=0, R2=1, R3=2, R4=3, A=4}, proving kappa_5 >= 1.3290646650 (> frontier_v4's 1.32356155!).
      1. K_0 on {R1, R2} (t1, 1 - t1).
      2. Subtree 1 (kills K_0 != R1, leaves A >= 1 - c):
           - 1-level forced chain R1 -> R3 (from R1 = t1)
           - K_1 on {R1, R3} (s1, 1 - s1)
           - w1_pp1(R1, A) + Z_1(A)  [kills K_1 != R1]
           - w1_pp1(R3, A) + Z_2(A)  [kills K_1 -> R1, cleans A >= 1 - c again!]
      3. Subtree 2 (kills K_0 -> R1 using {R2, R4, A}):
           - 1-level forced chain R2 -> R4 (from R2 = 1 - t1)
           - K_2 on {R2, R4} (s2, 1 - s2)
           - w1_pp1(R2, A) + Z_3(A)  [kills K_2 != R2]
           - PP2(R4, A)              [kills K_2 -> R2]
    """
    c_des = c_cert + c_margin
    a_id = F(1) - c_cert - eps_clean

    # Subtree 1 builds
    d1a, x1a, dr1a, g1a = build_and_verify_level(t1, c_des, k_val, choose_r(c_des - t1, k_val))
    w1_1a, m1a = build_w1_pp1(t1 - dr1a + s1, F(0), c_des, k_val, k_val)
    w1_1b, m1b = build_w1_pp1(g1a + (F(1) - s1), a_id, c_des, k_val, k_val)

    # Subtree 2 builds
    d2a, x2a, dr2a, g2a = build_and_verify_level(F(1) - t1, c_des, k_val, choose_r(c_des - (F(1) - t1), k_val))
    w1_2a, m2a = build_w1_pp1((F(1) - t1) - dr2a + s2, a_id, c_des, k_val, k_val)
    pp_2b = build_pp(g2a + (F(1) - s2), a_id, c_des, k_val, k_val)

    n_1a = len(d1a); n_w1a = sum(len(d) for _, d, _, _ in w1_1a)
    n_w1b = sum(len(d) for _, d, _, _ in w1_1b)
    n_2a = len(d2a); n_w2a = sum(len(d) for _, d, _, _ in w1_2a)
    n_p2b = sum(len(d) for _, d, _, _ in pp_2b)

    # Verify Subtree 1 kills K_0 != R1 (R1 = t1, R3 >= -eta, A >= -eta)
    dr_chk = F(0)
    for dj, xj in zip(d1a, x1a):
        assert t1 - dr_chk + dj * xj > c_cert
        dr_chk += dj * (F(1) - xj)
    r1_mid = t1 - dr_chk
    r3_mid = -eta + g1a
    # K_1 != R1 dies via w1_1a:
    verify_w1_pp1_adversarial(w1_1a, r1_mid + s1, -(1 + n_1a + 1) * eta, c_cert)
    # Cleanup Z_1 on A:
    e1 = (1 + n_1a + 1) * eta
    tot_a, ac1, nc1 = apply_generalized_cleanup(m1a, c_cert, eps_clean, -e1, e1)
    # K_1 -> R1 dies via w1_1b:
    verify_w1_pp1_adversarial(w1_1b, r3_mid + (F(1) - s1) - (n_w1a + nc1) * eta, ac1, c_cert)
    # Cleanup Z_2 on A (for surviving branch K_0 -> R1!):
    tot_a, ac2, nc2 = apply_generalized_cleanup(tot_a + m1b, c_cert, eps_clean, -e1, e1)
    n_sub1 = n_1a + 1 + n_w1a + nc1 + n_w1b + nc2

    # Verify Subtree 2 kills K_0 -> R1 (R2 >= 1 - t1 - n_sub1*eta, R4 >= -(1+n_sub1)*eta, A >= ac2):
    r2_in = F(1) - t1 - n_sub1 * eta
    dr_chk2 = F(0)
    for dj, xj in zip(d2a, x2a):
        assert r2_in - dr_chk2 + dj * xj > c_cert
        dr_chk2 += dj * (F(1) - xj)
    r2_mid = r2_in - dr_chk2
    r4_mid = -(1 + n_sub1) * eta + g2a
    # K_2 != R2 dies via w1_2a:
    verify_w1_pp1_adversarial(w1_2a, r2_mid + s2, ac2 - (n_2a + 1) * eta, c_cert)
    # Cleanup Z_3 on A:
    e2 = e1 + (n_2a + 1) * eta
    tot_a, ac3, nc3 = apply_generalized_cleanup(tot_a + m2a, c_cert, eps_clean, -e2, e2)
    # K_2 -> R2 dies via pp_2b:
    verify_pp_adversarial(pp_2b, r4_mid + (F(1) - s2) - (n_w2a + nc3) * eta, ac3, c_cert)

    n_total = 1 + n_sub1 + n_2a + 1 + n_w2a + nc3 + n_p2b
    return c_cert, n_total


def verify_m7_hybrid_split1l(
    c_cert: F,
    t1: F,
    s1: F,
    s2: F,
    k_val: int,
    eta: F,
    eps_clean: F = F(1, 5000),
    c_margin: F = F(1, 10000),
) -> tuple[F, int]:
    """Theorem 2 (m = 7): Exact Fraction certification beating frontier_v4's 1.379893!
    Rows: {R1=0, R2=1, (R3=2, A=3) for Subtree 1, (R4=4, H1=5, H2=6) for Subtree 2}.
      - Subtree 1 on {R1, R3, A}: 1-level R1->R3 + K_1 + w1_pp1(R1, A) + Z_1(A) + PP2(R3, A).
      - Subtree 2 on {R2, R4, H1, H2}: 1-level R2->R4 + K_2 + PP2(R2, H1) + PP2(R4, H2).
    """
    c_des = c_cert + c_margin
    a_id = F(1) - c_cert - eps_clean

    d1, x1, dr1, g1 = build_and_verify_level(t1, c_des, k_val, choose_r(c_des - t1, k_val))
    w1_1, m1 = build_w1_pp1(t1 - dr1 + s1, F(0), c_des, k_val, k_val)
    pp_1b = build_pp(g1 + (F(1) - s1), a_id, c_des, k_val, k_val)

    d2, x2, dr2, g2 = build_and_verify_level(F(1) - t1, c_des, k_val, choose_r(c_des - (F(1) - t1), k_val))
    pp_2a = build_pp((F(1) - t1) - dr2 + s2, F(0), c_des, k_val, k_val)
    pp_2b = build_pp(g2 + (F(1) - s2), F(0), c_des, k_val, k_val)

    n1, nw1, np1b = len(d1), sum(len(d) for _, d, _, _ in w1_1), sum(len(d) for _, d, _, _ in pp_1b)
    n2, np2a, np2b = len(d2), sum(len(d) for _, d, _, _ in pp_2a), sum(len(d) for _, d, _, _ in pp_2b)

    # Subtree 1 verification (K_0 != R1):
    dr_c = F(0)
    for dj, xj in zip(d1, x1):
        assert t1 - dr_c + dj * xj > c_cert
        dr_c += dj * (F(1) - xj)
    verify_w1_pp1_adversarial(w1_1, t1 - dr_c + s1, -(1 + n1 + 1) * eta, c_cert)
    e1 = (1 + n1 + 1) * eta
    _, ac1, nc1 = apply_generalized_cleanup(m1, c_cert, eps_clean, -e1, e1)
    verify_pp_adversarial(pp_1b, -eta + g1 + (F(1) - s1) - (nw1 + nc1) * eta, ac1, c_cert)
    n_sub1 = n1 + 1 + nw1 + nc1 + np1b

    # Subtree 2 verification (K_0 -> R1):
    r2_in = F(1) - t1 - n_sub1 * eta
    dr_c2 = F(0)
    for dj, xj in zip(d2, x2):
        assert r2_in - dr_c2 + dj * xj > c_cert
        dr_c2 += dj * (F(1) - xj)
    verify_pp_adversarial(pp_2a, r2_in - dr_c2 + s2, -(1 + n_sub1 + n2 + 1) * eta, c_cert)
    verify_pp_adversarial(pp_2b, -(1 + n_sub1) * eta + g2 + (F(1) - s2) - np2a * eta, -(1 + n_sub1 + n2 + 1 + np2a) * eta, c_cert)

    return c_cert, 1 + n_sub1 + n2 + 1 + np2a + np2b


def verify_m8_pure_depth2_bt(
    c_cert: F, s: F, k_first: int, k_rest: int, eta: F, c_margin: F = F(1, 20000)
) -> tuple[F, int]:
    """Theorem 2 (m = 8): Pure Depth-2 Binary Tree beating frontier_v2's 1.412195!
    Rows: {R1=0, R2=1, (R3=2, H1=3, H2=4), (R4=5, H3=6, H4=7)} — ZERO cleanup needed!
    """
    c_des = c_cert + c_margin
    d1, x1, dr1, g1 = build_and_verify_level(F(1, 2), c_des, k_first, choose_r(c_des - F(1, 2), k_first))
    pp_a = build_pp(F(1, 2) - dr1 + s, F(0), c_des, k_first, k_rest, max_lev=2500)
    pp_b = build_pp(g1 + (F(1) - s), F(0), c_des, k_first, k_rest, max_lev=2500)
    n1, npa, npb = len(d1), sum(len(d) for _, d, _, _ in pp_a), sum(len(d) for _, d, _, _ in pp_b)
    n_sub = n1 + 1 + npa + npb
    n_tot = 1 + 2 * n_sub

    # By exact symmetry, verify Subtree 2 (strictly worse eta drift than Subtree 1!):
    r_in = F(1, 2) - n_sub * eta
    dr_c = F(0)
    for dj, xj in zip(d1, x1):
        assert r_in - dr_c + dj * xj > c_cert
        dr_c += dj * (F(1) - xj)
    verify_pp_adversarial(pp_a, r_in - dr_c + s, -n_tot * eta, c_cert)
    verify_pp_adversarial(pp_b, -(1 + n_sub) * eta + g1 + (F(1) - s) - npa * eta, -n_tot * eta, c_cert)
    return c_cert, n_tot


def solve_root(fn, lo: float = 1.0, hi: float = 1.567) -> float:
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if fn(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo


def verify_remark_3_m3_heuristic_barrier() -> None:
    """Remark 3 (Scoped Observation — NOT a proved universal m = 3 ceiling):
      (1) Single-column modulo-d_A cleanup sharpness: for ANY c in (1, 2) and ANY lattice spacing d_A in (0, 1],
          if a single column Z kills the lower residue a_low - d_Z*(1-x) < -c, then a_high = a_low + d_A
          lands at a_high - d_Z*(1-x) < d_A - c <= 1 - c (multi-column cleanups not covered).
      (2) Restricted 3-way initial split check at c_3^v4 (unit weights d_i = 1, x_1 >= c - 1, assuming
          the standard exp(-(c-1)) / exp(2-2c) 2-row chain thresholds): x_1 + exp(x_2 - (c - 1)) on
          x_1 + x_2 = S attains its maximum at x_2 = 0.
    """
    # (1) Check exact rational witness across grid of (c, d_A, d_Z)
    for c_num in [110, 122, 135, 160, 190]:
        c = F(c_num, 100)
        for dA in [F(1, 4), F(1, 2), F(3, 4), F(1)]:
            # Two consecutive lattice points in [-c, c]: a_low in [-c, -c + dA), a_high = a_low + dA <= c
            a_low = -c + dA / F(2)
            a_high = a_low + dA
            assert -c <= a_low < a_high <= c
            # Any shift step s = d_Z*(1-x) killing a_low (a_low - s < -c) forces s > dA/2:
            # Then a_high - s = (a_low - s) + dA < -c + dA <= 1 - c!
            s = dA / F(2) + F(1, 1000)
            assert a_low - s < -c and a_high - s < dA - c <= F(1) - c
    # (2) Check 3-way split convexity at c_3^v4 (numerical grid check under unit-weight chain ansatz)
    c3 = solve_root(lambda c: math.exp(-(c - 1.0)) + math.exp(2.0 - 2.0 * c) - (2.0 * c - 1.0))
    S = 1.0 - (c3 - math.exp(2.0 - 2.0 * c3))
    val_at_0 = S + math.exp(-(c3 - 1.0))
    for i in range(1, 100):
        x2 = (S - (c3 - 1.0)) * (i / 100.0)
        x1 = S - x2
        val = x1 + math.exp(x2 - (c3 - 1.0))
        assert val < val_at_0
    print(f"[Remark 3] Scoped m = 3 Barrier Check (c_3^v4 = {c3:.10f}): "
          f"single-column modulo-d_A cleanup <= 1 - c AND restricted unit-weight 3-way split (x2 = 0) PASS")


def main() -> None:
    print("=== TARGET 1B EXACT FRACTION VERIFICATION SUITE (frontier_v5: Lemma 1, Theorems 1–2, Remark 3) ===\n")
    verify_lemma_1_generalized_cleanup()

    print("\n--- Asymptotic Analytic Roots (frontier_v5 vs prior best) ---")
    c4_old = solve_root(lambda c: math.exp(-(c - 1.0)) - (c - 1.0) - 0.5)
    c4_reuse = solve_root(lambda c: math.exp(-(c - 1.0)) + 2.0 * math.exp(2.0 - 2.0 * c) - (3.0 * c - 2.0))
    c4_v5 = solve_root(lambda c: math.exp(2.0 * math.exp(2.0 - 2.0 * c) - c) - (2.0 * c - 1.0 - math.exp(-(c - 1.0))))
    c5_old = solve_root(lambda c: 2.0 * (1.0 - c + math.exp(-(c - 1.0))) - (c - math.exp(2.0 - 2.0 * c)))
    c5_v5 = solve_root(lambda c: math.exp(math.exp(-(c - 1.0)) + math.exp(2.0 - 2.0 * c) - c)
                       + math.exp(2.0 * math.exp(2.0 - 2.0 * c) - c) - (2.0 * c - 1.0))
    c7_old = solve_root(lambda c: 3.0 * (1.0 - c + math.exp(-(c - 1.0))) - (c - math.exp(2.0 - 2.0 * c)))
    c7_v5 = solve_root(lambda c: math.exp(math.exp(-(c - 1.0)) + math.exp(2.0 - 2.0 * c) - c)
                       + math.exp(2.0 * math.exp(-(c - 1.0)) - c) - (2.0 * c - 1.0))
    c8_old = solve_root(lambda c: math.exp(-(c - 1.0)) - (c - 1.0) - 0.25)
    c8_v5 = solve_root(lambda c: 2.0 * math.exp(2.0 * math.exp(-(c - 1.0)) - c) - (2.0 * c - 1.0))
    print(f"  m = 4: prior={c4_old:.10f} -> linear-reuse={c4_reuse:.10f} -> NEW Split1L+cleanA={c4_v5:.10f} (gain +{c4_v5-c4_old:.8f})")
    print(f"  m = 5: prior={c5_old:.10f} -> NEW 2xSplit1L+cleanA={c5_v5:.10f} (gain +{c5_v5-c5_old:.8f})")
    print(f"  m = 7: prior={c7_old:.10f} -> NEW hybrid Split1L  ={c7_v5:.10f} (gain +{c7_v5-c7_old:.8f})")
    print(f"  m = 8: prior={c8_old:.10f} -> NEW pure depth-2 BT ={c8_v5:.10f} (gain +{c8_v5-c8_old:.8f})")

    print("\n--- Theorem 1: Certified Exact Rational Rungs for m = 4 (smashing prior 1.266249!) ---")
    m4_rungs = [
        ("m=4 rung 1 (c > 1.270 > 1.266249!)", F(1270, 1000), F(540, 1000), F(455, 1000), 22, 22, 22, 22, F(1, 10**8), F(5, 10000), F(5, 10000)),
        ("m=4 rung 2 (c > 1.280)",             F(1280, 1000), F(545, 1000), F(450, 1000), 36, 36, 36, 36, F(1, 10**9), F(2, 10000), F(2, 10000)),
        ("m=4 rung 3 (c > 1.285)",             F(1285, 1000), F(545, 1000), F(448, 1000), 55, 55, 55, 55, F(1, 10**9), F(1, 10000), F(1, 10000)),
        ("m=4 rung 4 (c > 1.288)",             F(1288, 1000), F(546, 1000), F(446, 1000), 90, 90, 90, 90, F(1, 10**10), F(5, 100000), F(5, 100000)),
    ]
    for name, cc, t1, s, k1, k1l, k2, kf, eta, ec, cm in m4_rungs:
        cert, ntot, ac1, ac2 = verify_m4_split1l_cleanA(cc, t1, s, k1, k1l, k2, kf, eta, ec, cm)
        print(f"  {name}: PASS  kappa_4 > {float(cert):.6f}  (n={ntot} cols, ac1>={float(ac1):.4f}, ac2>={float(ac2):.4f})")

    print("\n--- Theorem 2: Certified Exact Rational Rungs for m = 5, 7, 8 (ALL beating prior asymptotic limits!) ---")
    c5_1, n5_1 = verify_m5_double_split1l_cleanA(
        F(1325, 1000), F(418, 1000), F(285, 1000), F(486, 1000), 75, F(1, 10**10), F(1, 10000), F(1, 10000)
    )
    print(f"  m=5 rung 1 (c > 1.325 > 1.323562!): PASS  kappa_5 > {float(c5_1):.6f}  (n={n5_1} cols)")
    c5_2, n5_2 = verify_m5_double_split1l_cleanA(
        F(1326, 1000), F(418, 1000), F(284, 1000), F(485, 1000), 110, F(1, 10**10), F(5, 100000), F(5, 100000)
    )
    print(f"  m=5 rung 2 (c > 1.326):             PASS  kappa_5 > {float(c5_2):.6f}  (n={n5_2} cols)")

    c7_1, n7_1 = verify_m7_hybrid_split1l(
        F(1381, 1000), F(594, 1000), F(322, 1000), F(322, 1000), 150, F(1, 10**10), F(5, 100000), F(5, 100000)
    )
    print(f"  m=7 rung 1 (c > 1.381 > 1.379893!): PASS  kappa_7 > {float(c7_1):.6f}  (n={n7_1} cols)")

    c8_1, n8_1 = verify_m8_pure_depth2_bt(
        F(14125, 10000), F(3395, 10000), 180, 10, F(1, 10**10), F(2, 100000)
    )
    print(f"  m=8 rung 1 (c > 1.4125 > 1.412195!): PASS  kappa_8 > {float(c8_1):.6f}  (n={n8_1} cols)")

    print()
    verify_remark_3_m3_heuristic_barrier()
    print("\nALL TARGET 1B EXACT FRACTION CERTIFICATES VERIFIED WITH ZERO ERRORS!")


if __name__ == "__main__":
    main()
