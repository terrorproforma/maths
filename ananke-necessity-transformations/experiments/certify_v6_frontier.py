"""ANANKE v6 Reproducible Frontier Certification Suite.

Produces ``results/certify_v6_frontier.json`` containing exact-Decimal zero-float64-TCB
certificates across all three ANANKE v6 targets:

  - Target 2A:
      1. Pairwise mu-independent integer separations of pattern-restricted certifiers on a 3-state
         classical HMM: on W_1 = (eps, x, y, yx), Static (ALL mu) <= 2 vs Thm 5 >= 3; on
         W_2 = (eps, x, y, yxx), Thm 5 (ALL mu) <= 2 vs Composition Thm 6 >= 3 (without latent yx).
      2. Single-qubit short-depth breakthroughs replayed in exact 32-digit Decimal:
         3-symbol {x, y, z} single qubit at L=6 (N >= 9 > 7), L=7 (N >= 9 > 8, 1/UB > 8.90),
         and L=8 (N >= 10 > 9 = L + 1, 1/UB > 9.17 — strictly breaking L + 1 and reaching
         within 2 of the proved continuum S^2 static ceiling 12!).
  - Target 2B:
      1. Theorem 7a (L_rebit = 3 EXACTLY, closing [3, pi]) & Theorem 7b
         (3 <= L_qubit <= 12/pi ~ 3.8197186342 < 4, beating 3D Kochen--Specker 4).
      2. Tight 36-digit exact Decimal Theorem 2' continuum enclosures on S^2 and S^1.
  - Target 2C:
      1. Exact 32-digit Decimal Chernoff--KL binomial confidence intervals on edge cases
         (k=0, k=n, delta=1e-20, 1e-100).
      2. End-to-end zero-float64-TCB finite-shot staircase certification of 3-symbol
         single qubit at L=6 (2e6 shots/word, 99% confidence, certifying N >= 9 > 7 = L + 1).
      3. Zero-float64-TCB exact Decimal verification of ANANKE v3 Mode A B-spline
         Fourier cap on the golden-angle single qubit (L=4000, 50 shots/word,
         99% confidence, certifying N >= 8 with zero float64 in the TCB).
"""

from __future__ import annotations

from decimal import Decimal
import json
import math
from pathlib import Path
import time

import numpy as np

from ananke import (
    build_staircase_envelope_noiseless,
    certify_composition_support_envelope_exact_interval,
    certify_continuum_sphere_support_envelope_tight,
    certify_staircase_finite_shot_exact_decimal,
    certify_three_tier_mu_independent_separation,
    certify_universal_linear_witness_constants,
    kl_binomial_confidence_interval_exact_decimal,
    noble_phase_turns,
    optimize_support_envelope_weights,
    qubit_rotation_process,
    qubit_three_symbol_process,
    ray_words,
    simulate_shot_dataset,
    verify_bspline_fourier_cap_exact_decimal,
)


def _bloch_suffix_points(proc, suffixes) -> np.ndarray:
    pts = []
    for v in suffixes:
        vec = proc.final.copy()
        for ch in reversed(v):
            vec = proc.transitions[ch] @ vec
        pts.append(2.0 * vec[1:])
    return np.asarray(pts, dtype=float)


def main() -> None:
    t_all = time.perf_counter()
    results: dict[str, object] = {}

    # ------------------------------------------------------------------
    # Target 2A-1: Strict 3-Tier mu-Independent Hierarchy (Exact Decimal)
    # ------------------------------------------------------------------
    print("[1/6] Certifying Target 2A-1: 3-tier mu-independent hierarchy (exact 32-digit Decimal)...", flush=True)
    t0 = time.perf_counter()
    tier3_rep = certify_three_tier_mu_independent_separation(prec=32)
    results["target_2a_three_tier_mu_independent_hierarchy"] = tier3_rep
    print(
        f"      DONE in {time.perf_counter() - t0:.2f}s | "
        f"W1: Static(ALL mu)<=2 vs Thm5 LB>={tier3_rep['tier1_vs_tier2_W1']['dynamical_thm5_exact_decimal']['certified_classical_state_lower_bound']} | "
        f"W2: Thm5(ALL mu)<=2 vs Thm6 LB>={tier3_rep['tier2_vs_tier3_W2']['composition_thm6_exact_decimal']['certified_classical_state_lower_bound']}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # Target 2A-2: 3-Symbol Single-Qubit Short-Depth Frontier (L=6, 7, 8)
    # ------------------------------------------------------------------
    print("[2/6] Certifying Target 2A-2: 3-symbol single qubit L=6 (N>=9), L=7 (N>=9), L=8 (N>=10)...", flush=True)
    tx, ty, tz = 1.86108716, 2.46806044, 2.02681321
    r0 = np.array([0.10846883913415695, 0.4878015172525947, -0.8661894658231275], dtype=float)
    m0 = np.array([-0.7446769658380438, 0.6619025719089964, -0.08568081378290429], dtype=float)
    proc3 = qubit_three_symbol_process(tx, ty, tz, r0, m0)

    qubit_frontier: dict[str, object] = {
        "parameters": {
            "alphabet": ["x", "y", "z"],
            "theta_x": tx,
            "theta_y": ty,
            "theta_z": tz,
            "bloch_state_r0": r0.tolist(),
            "bloch_effect_m0": m0.tolist(),
        },
        "depths": {},
    }
    for depth_L, kp, ks, max_nodes in ((6, 3, 4, 8000), (7, 3, 5, 22000), (8, 3, 5, 26000)):
        td = time.perf_counter()
        prefs, suffs, u0, v0, val0 = build_staircase_envelope_noiseless(proc3, depth_L, kp, max_suffix_length=ks)
        mu = optimize_support_envelope_weights(u0, v0, val0, _bloch_suffix_points(proc3, suffs), num_directions=500)
        cert_dec = certify_composition_support_envelope_exact_interval(
            u0,
            v0,
            mu.tolist(),
            prefixes=prefs,
            suffixes=suffs,
            shift_words=("x", "y", "z"),
            use_dynamical=False,
            use_composition=False,
            max_total_nodes=max_nodes,
            tol=2e-3,
            prec=32,
            max_length=depth_L,
        )
        qubit_frontier["depths"][f"L={depth_L}"] = {
            "max_length": depth_L,
            "max_prefix_length": kp,
            "max_suffix_length": ks,
            "L_plus_1_shift_register_ceiling": depth_L + 1,
            "strictly_breaks_L_plus_1": cert_dec.certified_classical_state_lower_bound > depth_L + 1,
            "exact_decimal_certificate": cert_dec.to_dict(),
        }
        print(
            f"      L={depth_L} (L+1={depth_L + 1}) DONE in {time.perf_counter() - td:.1f}s: "
            f"exact-Decimal 1/UB={cert_dec.continuous_state_lower_bound:.4f}, "
            f"LB>={cert_dec.certified_classical_state_lower_bound} "
            f"(leaves={cert_dec.verified_leaf_count}, pruned={cert_dec.verified_pruned_count})",
            flush=True,
        )
    results["target_2a_single_qubit_noiseless_frontier"] = qubit_frontier

    # ------------------------------------------------------------------
    # Target 2B-1: Theorems 7a (L_rebit = 3) & 7b (L_qubit <= 12/pi < 4)
    # ------------------------------------------------------------------
    print("[3/6] Certifying Target 2B-1: Theorems 7a (L_rebit=3) & 7b (L_qubit<=12/pi)...", flush=True)
    t0 = time.perf_counter()
    lw_cert = certify_universal_linear_witness_constants(max_harmonic=300, prec=36)
    results["target_2b_universal_linear_witness_constants"] = lw_cert.to_dict()
    print(
        f"      DONE in {time.perf_counter() - t0:.2f}s | L_rebit={lw_cert.l_rebit_exact} EXACT | "
        f"L_qubit in [3, {lw_cert.l_qubit_upper_bound_float_hi:.8f}] (12/pi < 4)",
        flush=True,
    )

    # ------------------------------------------------------------------
    # Target 2B-2: Tight 36-Digit Exact Decimal Continuum S^2 and S^1 Bounds
    # ------------------------------------------------------------------
    print("[4/6] Certifying Target 2B-2: 36-digit exact Decimal continuum S^2 & S^1 bounds...", flush=True)
    t0 = time.perf_counter()
    s2_tight = certify_continuum_sphere_support_envelope_tight(
        "S2", k_lb=640, k_ub_fine=480, target_gap=1.0e-4, max_evals=100, prec=36
    )
    print(
        f"      S^2 DONE in {time.perf_counter() - t0:.1f}s: "
        f"1/sup in [{s2_tight.inv_lower_bound:.6f}, {s2_tight.inv_upper_bound:.6f}] (width={s2_tight.inv_width:.5f})",
        flush=True,
    )
    t1 = time.perf_counter()
    s1_tight = certify_continuum_sphere_support_envelope_tight(
        "S1", k_lb=640, k_ub_fine=480, target_gap=1.5e-4, max_evals=100, prec=36
    )
    print(
        f"      S^1 DONE in {time.perf_counter() - t1:.1f}s: "
        f"1/sup in [{s1_tight.inv_lower_bound:.6f}, {s1_tight.inv_upper_bound:.6f}] (width={s1_tight.inv_width:.5f})",
        flush=True,
    )
    results["target_2b_tight_continuum_enclosures"] = {
        "S2": s2_tight.to_dict(),
        "S1": s1_tight.to_dict(),
    }

    # ------------------------------------------------------------------
    # Target 2C-1 & 2C-2: Zero-Float64-TCB Finite-Shot Staircase (L=6, N>=9)
    # ------------------------------------------------------------------
    print("[5/6] Certifying Target 2C-1 & 2C-2: exact Decimal KL & zero-float64 finite-shot L=6 (N>=9)...", flush=True)
    t0 = time.perf_counter()
    kl_checks = {}
    for label, k, n, d_str in (
        ("k0_delta1e-20", 0, 10000, "1e-20"),
        ("k0_delta1e-100", 0, 10000, "1e-100"),
        ("kn_delta1e-100", 10000, 10000, "1e-100"),
        ("half_delta1e-20", 5000, 10000, "1e-20"),
    ):
        lo_d, hi_d = kl_binomial_confidence_interval_exact_decimal(k, n, d_str, prec=32)
        kl_checks[label] = {"k": k, "n": n, "delta": d_str, "lo_decimal": str(lo_d), "hi_decimal": str(hi_d)}

    prefs6, suffs6, u6_0, v6_0, val6_0 = build_staircase_envelope_noiseless(proc3, 6, 3, max_suffix_length=4)
    words6 = sorted({u + v for u in prefs6 for v in suffs6 if len(u) + len(v) <= 6})
    mu6 = optimize_support_envelope_weights(u6_0, v6_0, val6_0, _bloch_suffix_points(proc3, suffs6), num_directions=400)
    ds6 = simulate_shot_dataset(proc3, words=words6, shots_per_word=2_000_000, rng=np.random.default_rng(2026061))
    fs_cert6 = certify_staircase_finite_shot_exact_decimal(
        ds6,
        max_length=6,
        max_prefix_length=3,
        weights=mu6.tolist(),
        max_suffix_length=4,
        use_dynamical=False,
        use_composition=False,
        alpha="0.01",
        max_total_nodes=10000,
        tol=2e-3,
        prec=32,
    )
    results["target_2c_zero_tcb_finite_shot_staircase"] = {
        "kl_extreme_edge_checks": kl_checks,
        "three_symbol_qubit_L6_99pct": {
            "shots_per_word": 2_000_000,
            "strictly_breaks_L_plus_1": fs_cert6.certified_classical_state_lower_bound > 7,
            "certificate": fs_cert6.to_dict(),
        },
    }
    print(
        f"      DONE in {time.perf_counter() - t0:.1f}s | L=6 99% zero-float64-TCB: "
        f"1/UB={fs_cert6.continuous_state_lower_bound:.4f}, LB>={fs_cert6.certified_classical_state_lower_bound} (> 7=L+1!)",
        flush=True,
    )

    # ------------------------------------------------------------------
    # Target 2C-3: Zero-Float64-TCB Exact Decimal Replay of v3 Mode A (N>=8)
    # ------------------------------------------------------------------
    print("[6/6] Certifying Target 2C-3: zero-float64-TCB exact Decimal v3 Mode A B-spline (L=4000, 50 shots/word, N>=8)...", flush=True)
    t0 = time.perf_counter()
    theta_gold = 2.40
    q_gold = qubit_rotation_process(
        theta_x=theta_gold,
        theta_z=1.11,
        initial_bloch=np.array([0.0, 0.0, 1.0], dtype=float),
        measurement_axis=np.array([0.0, 0.0, 1.0], dtype=float),
    )
    words_ray = ray_words("x", 4000)
    ds_ray = simulate_shot_dataset(q_gold, words=words_ray, shots_per_word=50, rng=np.random.default_rng(2026062))
    bspline_rep = verify_bspline_fourier_cap_exact_decimal(
        ds_ray,
        symbol="x",
        max_ray_power=4000,
        theta_radians=theta_gold,
        orders=(2, 3, 4, 5, 6, 7, 8, 9),
        alpha="0.01",
        num_moments=10,
        cert_tol=2e-3,
        prec=32,
        early_stop=True,
    )
    results["target_2c_zero_tcb_v3_bspline_mode_a"] = bspline_rep.to_dict()
    print(
        f"      DONE in {time.perf_counter() - t0:.1f}s | v3 Mode A zero-float64-TCB: "
        f"certified LB>={bspline_rep.certified_classical_state_lower_bound} (L=4000, 50 shots/word, total={bspline_rep.total_shots}, 99% conf)",
        flush=True,
    )

    out_path = Path(__file__).resolve().parent.parent / "results" / "certify_v6_frontier.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nALL 6 ANANKE v6 FRONTIER SUITES COMPLETED in {time.perf_counter() - t_all:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
