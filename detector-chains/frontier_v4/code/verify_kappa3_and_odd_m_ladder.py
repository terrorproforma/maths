#!/usr/bin/env python3
"""Exact rational (fractions.Fraction) verification suite for Target 1B:

  - Theorem 1 (New kappa_3 Lower Bound via Weight-1-Preserving PP1 + Modulo-1 Cleanup Z_1):
      * Asymptotic bound: kappa_3 >= c_3^new approx 1.2216035722, the unique root of
            2c - 1 = exp(-(c - 1)) + exp(2 - 2c),
        improving on frontier_v2's 1.1017206620 by +0.11988 (more than doubling kappa_3 - 1!).
      * Mechanism: in Block 1 on {H, A}, odd levels (H -> A) use geometric chains with d_A = 1,
        while even levels (A -> H) use a SINGLE weight-(1, 1) column copying A's exact height onto H!
        This preserves the EXACT same ping-pong threshold p_1 < 1 - c + exp(-(c - 1)) with ZERO loss,
        while keeping d_A = 1 on EVERY Block-1 column so A == const (mod 1) on ALL assignments
        (including off-support!). One optional shift column Z_shift + cleanup column Z_1 then
        lifts A to >= 1 - c - eps (instead of -c!) on EVERY surviving schedule.
      * Exact certified rungs for m = 3:
            kappa_3 > 1.120, 1.150, 1.180, 1.200, 1.215.

  - Theorem 2 (Odd-m Cleaned-Helper Ladder for every odd m = 2q + 1 >= 3):
      * kappa_{2q+1} >= c_{2q+1}^new, unique root of
            q * (1 - c + exp(-(c - 1))) = c - exp(2 - 2c):
          m = 3 (q = 1): c_3^new approx 1.2216035722  (up from 1.1017206620)
          m = 5 (q = 2): c_5^new approx 1.3235615508  (up from 1.2662486082 via kappa_4)
          m = 7 (q = 3): c_7^new approx 1.3798927534  (up from 1.3625595433 via kappa_6)
          m = 9 (q = 4): c_9^new approx 1.4152831499  (up from 1.4121950815 via kappa_8)
      * Exact certified rungs for m = 5 (up to > 1.315) and m = 7 (up to > 1.375).

All inequalities are verified from scratch in exact fractions.Fraction arithmetic
(Python standard library only), accounting explicitly for ALL off-support assignments.
"""

from __future__ import annotations

import math
from fractions import Fraction as F


def build_and_verify_level(alpha_in: F, c: F, k: int, r: F) -> tuple[list[F], list[F], F, F]:
    """Build geometric chain level of depth k (k-1 cols), ratio r, verifying every dev_j == c."""
    assert k >= 3 and F(0) < r < F(1)
    dws = [r ** (k - j) for j in range(2, k)] + [F(1)]
    x2 = (c - alpha_in) / dws[0]
    assert F(0) <= x2 <= F(1), f"x2={float(x2):.6f} out of [0,1]"
    xs = [x2] + [r] * (k - 2)
    drain = F(0)
    for dj, xj in zip(dws, xs):
        assert F(0) < dj <= F(1) and F(0) <= xj <= F(1)
        assert alpha_in - drain + dj * xj == c
        drain += dj * (F(1) - xj)
    gain = sum(F(1) - xj for xj in xs)
    assert alpha_in - drain == c - F(1)
    return dws, xs, drain, gain


def choose_r(gap: F, k: int, denom: int = 2000) -> F:
    """Choose rational r = num/denom in (0, 1) with r^(k-2) >= gap."""
    m = k - 2
    assert F(0) < gap < F(1)
    approx = float(gap) ** (1.0 / m)
    while True:
        num = max(1, int(math.floor(approx * denom)))
        while num < denom and F(num, denom) ** m < gap:
            num += 1
        if num < denom:
            return F(num, denom)
        denom *= 4
        assert denom <= 10**10


def build_w1_pp1(h0: F, c_des: F, k_odd: int, max_lev: int = 250):
    """Build Weight-1-on-A ping-pong on {H, A} starting from (H=h0, A=0).

    Odd levels (H -> A): k_odd - 1 columns with d_H = r^(k-j), d_A = 1, x_H = xj, x_A = 1 - xj.
      On EVERY assignment (H, A, or off-support), Delta_A == +(1 - xj) (mod 1).
    Even levels (A -> H): 1 column with d_A = 1, d_H = 1, x_A = c_des - A, x_H = 1 - x_A.
      On EVERY assignment (A, H, or off-support), Delta_A == +x_A (mod 1).
    """
    h_c, a_c = h0, F(0)
    levs = []
    tot_a_mod1 = F(0)
    for _ in range(max_lev):
        gap = c_des - h_c
        assert gap > 0
        r = choose_r(gap, k_odd)
        dws, xs, drain, gain = build_and_verify_level(h_c, c_des, k_odd, r)
        h_c -= drain
        a_c += gain
        tot_a_mod1 += gain
        levs.append(("odd", dws, xs, gain))
        if a_c >= c_des:
            return levs, tot_a_mod1
        # Even level: single weight-(1, 1) column A -> H
        x_A = c_des - a_c
        assert F(0) < x_A < F(1), f"x_A={float(x_A):.6f} out of (0,1)"
        assert a_c + x_A == c_des
        a_c = a_c - (F(1) - x_A)  # == c_des - 1
        assert a_c == c_des - F(1)
        h_c = h_c + (F(1) - x_A)  # copies pre-even a_c onto h_c!
        tot_a_mod1 += x_A
        levs.append(("even", [F(1)], [x_A], F(1) - x_A))
        if h_c >= c_des:
            return levs, tot_a_mod1
    raise AssertionError("Weight-1-preserving PP1 failed to explode")


def verify_w1_pp1_adversarial(levs, h_start: F, a_start: F, c_cert: F) -> None:
    """Verify every deviation and terminal height in w1_pp1 strictly exceeds c_cert."""
    h_r, a_r = h_start, a_start
    for kind, dws, xs, gain in levs:
        if kind == "odd":
            drain = F(0)
            for dj, xj in zip(dws, xs):
                assert h_r - drain + dj * xj > c_cert
                drain += dj * (F(1) - xj)
            h_r -= drain
            a_r += gain
        else:
            x_A = xs[0]
            assert a_r + x_A > c_cert
            a_r -= (F(1) - x_A)
            h_r += (F(1) - x_A)
    assert max(h_r, a_r) > c_cert


def build_pp(a0: F, h0: F, c_des: F, k_first: int, k_rest: int, max_lev: int = 300):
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
    for act, dws, xs, gain in levs:
        drain = F(0)
        if act == "A":
            for dj, xj in zip(dws, xs):
                assert a_r - drain + dj * xj > c_cert
                drain += dj * (F(1) - xj)
            a_r -= drain
            h_r += gain
        else:
            for dj, xj in zip(dws, xs):
                assert h_r - drain + dj * xj > c_cert
                drain += dj * (F(1) - xj)
            h_r -= drain
            a_r += gain
    assert max(a_r, h_r) > c_cert


def verify_odd_m_cleaned_ladder(
    m: int,
    c_cert: F,
    u: F,
    p1: F,
    k_clean: int,
    k_w1: int,
    k_fin: int,
    eta: F,
    eps_clean: F = F(1, 2000),
    c_margin: F = F(1, 5000),
) -> tuple[F, int, int, int, F]:
    """Certify an odd-m (m = 2q + 1 >= 3) instance from Theorems 1 & 2 in exact Fraction.

    Rows: B=0, (A_1, H_1), ..., (A_{q-1}, H_{q-1}), plus final cleaned pair (H_q, A_q).
      1. J_0 on {B, A_q}: x_B = u, x_{A_q} = 1 - u, d_B = 1, all other weights = eta.
      2. Blocks r = 1..q-1 (if q >= 2): J_r on {B, A_r} (x_B = p1, x_{A_r} = 1 - p1, d=1)
         + standard clean ping-pong on {A_r, H_r}.
      3. Block q: J_q on {B, H_q} (x_B = p1, x_{H_q} = 1 - p1, d_B = d_{H_q} = 1, d_{A_q} = eta)
         + Weight-1-on-A_q ping-pong on {H_q, A_q}
         + optional shift column Z_shift on {H_q, A_q} (d_{A_q} = 1, d_{H_q} = eta)
         + modulo-1 cleanup column Z_1 on {H_q, A_q} (d_{A_q} = 1, d_{H_q} = eta).
      4. Final Block: Cleaned-helper ping-pong directly on {B, A_q} from A_q >= a_after_clean!
    """
    assert m >= 3 and m % 2 == 1
    assert F(1) < c_cert < F(3, 2)
    q = (m - 1) // 2
    c_des = c_cert + c_margin

    # Build q-1 clean blocks (if q >= 2)
    pp_clean = build_pp(F(1) - p1, F(0), c_des, k_first=k_clean, k_rest=k_clean) if q >= 2 else []
    n_clean_blk = (1 + sum(len(dws) for _, dws, _, _ in pp_clean)) if q >= 2 else 0

    # Build Block q: w1_pp1 on {H_q, A_q}
    w1_levs, tot_a_mod1 = build_w1_pp1(F(1) - p1, c_des, k_odd=k_w1)
    n_w1_cols = sum(len(dws) for _, dws, _, _ in w1_levs)

    # Shift A_q mod 1 to delta = 1/2 if needed, so delta lies strictly in (c_cert - 1, 2 - c_cert)
    delta = tot_a_mod1 - F(math.floor(tot_a_mod1))
    use_shift = False
    margin_mod = F(1, 50)
    if not (c_cert - F(1) + margin_mod <= delta <= F(2) - c_cert - margin_mod):
        use_shift = True
        s_shift = (F(1, 2) - delta) % F(1)
        tot_a_mod1 += s_shift
        delta = F(1, 2)

    # Cleanup column Z_1: x_{H_q} = xc, x_{A_q} = 1 - xc, d_{A_q} = 1, d_{H_q} = eta
    xc = c_cert + delta - F(1) + eps_clean
    assert F(0) < xc < F(1), f"xc={float(xc):.6f} out of (0,1)"
    a_clean_ideal = delta - xc  # == 1 - c_cert - eps_clean

    # Build Final Block: PP2 on {B, A_q}
    b_fin_ideal = u + q * p1 - F(1)
    pp_fin = build_pp(b_fin_ideal, a_clean_ideal, c_des, k_first=k_fin, k_rest=k_fin)
    n_fin_cols = sum(len(dws) for _, dws, _, _ in pp_fin)

    n_pre_w1 = 1 + (q - 1) * n_clean_blk
    n_blk_q = 1 + n_w1_cols + (1 if use_shift else 0) + 1
    n_total = n_pre_w1 + n_blk_q + n_fin_cols

    # --- EXACT ADVERSARIAL VERIFICATION (ALL OFF-SUPPORT ASSIGNMENTS INCLUDED!) ---

    # Step A: Blocks 1..q-1 force J_r -> A_r on ALL branches of J_0
    if q >= 2:
        verify_pp_adversarial(pp_clean, F(1) - p1 - n_total * eta, -n_total * eta, c_cert)

    # Step B: Block q forces J_q -> H_q on ALL branches of J_0!
    # Prior to w1_pp1, H_q and A_q experienced at most n_pre_w1 + 1 columns of weight eta:
    h_q_lo = F(1) - p1 - (n_pre_w1 + 1) * eta
    a_q_lo = -(n_pre_w1 + 1) * eta
    verify_w1_pp1_adversarial(w1_levs, h_q_lo, a_q_lo, c_cert)

    # Step C: Every J_0 != B branch (including off-support J_0 -> other!) dies immediately!
    # B gained +u on J_0, +p1 on each J_1..J_q, and lost at most eta on every other col before Block q+1:
    b_non_B = u + q * p1 - (n_pre_w1 + n_blk_q - 1 - q) * eta
    assert b_non_B > c_cert, f"Non-(J_0->B) branch survived: {float(b_non_B)} <= {float(c_cert)}"

    # Step D: Only J_0 -> B (with J_1 -> A_1, ..., J_q -> H_q) survives!
    # Check exact modulo-1 cleanup on A_q across ALL possible integer residues M in Z
    # AND ALL possible off-support errors err_A in [-n_pre_w1*eta - eta, (1 - u)*eta]!
    # Note: on EVERY column of w1_pp1 and Z_shift, d_{A_q} = 1, so ALL assignments (including off-support!)
    # preserve A_q == tot_a_mod1 + err_A (mod 1) EXACTLY!
    err_lo = -(n_pre_w1 + 1) * eta  # worst-case off-support on J_0..J_q
    err_hi = (F(1) - u) * eta       # positive share from J_0 -> B
    post_lows = []
    for M in range(-10, int(tot_a_mod1) + 10):
        lo = tot_a_mod1 - M + err_lo
        hi = tot_a_mod1 - M + err_hi
        if lo <= c_cert and hi >= -c_cert:
            # Z_1 -> A_q shifts A_q by -xc
            if lo - xc <= c_cert and hi - xc >= -c_cert:
                post_lows.append(lo - xc)
            # Z_1 -> H_q or off-support shifts A_q by +(1 - xc)
            if lo + (F(1) - xc) <= c_cert and hi + (F(1) - xc) >= -c_cert:
                post_lows.append(lo + (F(1) - xc))
    assert post_lows, "Cleanup killed all residues (unexpected)"
    a_after_clean = min(post_lows)
    # Must stay strictly above a_clean_ideal - 2*n_total*eta (actually close to 1 - c_cert - eps_clean!)
    assert a_after_clean > -c_cert + F(1, 2), f"Cleanup failed: a_after_clean={float(a_after_clean)}"

    # Step E: Final Block PP2 on {B, A_q} kills the surviving branch!
    b_entry = -(F(1) - u) + q * p1 - (n_pre_w1 + n_blk_q - 1 - q) * eta
    verify_pp_adversarial(pp_fin, b_entry, a_after_clean, c_cert)

    return c_cert, len(w1_levs), len(pp_fin), n_total, a_after_clean


def solve_root(fn, lo: float = 1.0, hi: float = 1.6) -> float:
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if fn(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo


def main() -> None:
    print("=== TARGET 1B EXACT FRACTION VERIFICATION SUITE (Theorems 1 & 2) ===\n")

    # Asymptotic limits of the Odd-m Cleaned-Helper Ladder
    print("--- Asymptotic Limits: q*(1 - c + exp(-(c-1))) = c - exp(2 - 2c) ---")
    for m_val in [3, 5, 7, 9]:
        q = (m_val - 1) // 2
        cm = solve_root(lambda c, q=q: q * (1.0 - c + math.exp(-(c - 1.0))) - (c - math.exp(2.0 - 2.0 * c)))
        print(f"  m = {m_val} (q = {q}): c_{m_val}^new = {cm:.10f}")

    print("\n--- Theorem 1: Certified Exact Rational Rungs for m = 3 (prior limit: 1.10172066) ---")
    m3_rungs = [
        ("m=3 rung 1 (c > 1.120)", F(112, 100),   F(998, 1000),   F(60, 100),   12, 12, F(1, 10**7), F(2, 1000), F(2, 1000)),
        ("m=3 rung 2 (c > 1.150)", F(115, 100),   F(998, 1000),   F(58, 100),   14, 14, F(1, 10**7), F(2, 1000), F(2, 1000)),
        ("m=3 rung 3 (c > 1.180)", F(118, 100),   F(999, 1000),   F(58, 100),   18, 18, F(1, 10**8), F(1, 1000), F(1, 1000)),
        ("m=3 rung 4 (c > 1.200)", F(120, 100),   F(9995, 10000), F(58, 100),   28, 28, F(1, 10**8), F(5, 10000), F(5, 10000)),
        ("m=3 rung 5 (c > 1.215)", F(1215, 1000), F(9998, 10000), F(583, 1000), 65, 65, F(1, 10**9), F(2, 10000), F(2, 10000)),
    ]
    for name, c_cert, u, p1, kw, kf, eta, ec, cm in m3_rungs:
        cert, lw, lf, ntot, ac = verify_odd_m_cleaned_ladder(
            3, c_cert, u, p1, k_clean=kw, k_w1=kw, k_fin=kf, eta=eta, eps_clean=ec, c_margin=cm
        )
        print(f"  {name}: PASS  kappa_3 > {float(cert):.6f}  "
              f"(w1_lvls={lw}, pp2_lvls={lf}, n={ntot} cols, a_clean>={float(ac):.4f})")

    print("\n--- Theorem 2: Certified Exact Rational Rungs for Odd m = 5, 7 ---")
    odd_rungs = [
        ("m=5 rung 1 (c > 1.280 > c_4*!)", 5, F(128, 100),   F(999, 1000),   F(40, 100),   16, 16, 16, F(1, 10**8), F(1, 1000), F(1, 1000)),
        ("m=5 rung 2 (c > 1.300)",         5, F(130, 100),   F(9995, 10000), F(405, 1000), 22, 22, 22, F(1, 10**8), F(5, 10000), F(5, 10000)),
        ("m=5 rung 3 (c > 1.315)",         5, F(1315, 1000), F(9998, 10000), F(400, 1000), 48, 48, 48, F(1, 10**9), F(2, 10000), F(2, 10000)),
        ("m=7 rung 1 (c > 1.370 > c_6*!)", 7, F(137, 100),   F(9995, 10000), F(308, 1000), 28, 28, 28, F(1, 10**8), F(5, 10000), F(5, 10000)),
        ("m=7 rung 2 (c > 1.375)",         7, F(1375, 1000), F(9998, 10000), F(305, 1000), 60, 60, 60, F(1, 10**9), F(2, 10000), F(2, 10000)),
    ]
    for name, mv, c_cert, u, p1, kc, kw, kf, eta, ec, cm in odd_rungs:
        cert, lw, lf, ntot, ac = verify_odd_m_cleaned_ladder(
            mv, c_cert, u, p1, k_clean=kc, k_w1=kw, k_fin=kf, eta=eta, eps_clean=ec, c_margin=cm
        )
        print(f"  {name}: PASS  kappa_{mv} > {float(cert):.6f}  "
              f"(w1_lvls={lw}, pp2_lvls={lf}, n={ntot} cols, a_clean>={float(ac):.4f})")

    print("\nALL TARGET 1B EXACT FRACTION CERTIFICATES VERIFIED WITH ZERO ERRORS!")


if __name__ == "__main__":
    main()
