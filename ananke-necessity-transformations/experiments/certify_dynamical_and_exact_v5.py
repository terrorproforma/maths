"""Reproducible ANANKE v5 experiment: dynamical rank-unrestricted obstructions,
sharp linear-witness bounds, exact continuum S^2/S^1 enclosures, and exact Decimal
interval verification of v4/v5 certificates.

Saves full structured JSON output to:
    results/certify_dynamical_and_exact_v5.json
"""

from __future__ import annotations

import json
from math import pi, sqrt
from pathlib import Path
import time

import numpy as np

from ananke import (
    ClassicalRealization,
    build_hankel,
    build_staircase_envelope_finite_shot,
    build_staircase_envelope_noiseless,
    certify_continuum_sphere_support_envelope,
    certify_dynamical_staircase_finite_shot,
    certify_dynamical_staircase_noiseless,
    certify_dynamical_support_envelope_lower_bound,
    certify_support_envelope_lower_bound_exact_interval,
    certify_unconditional_hankel_rank_exact_interval_finite_shot,
    certify_unconditional_hankel_rank_exact_interval_noiseless,
    exact_symmetry_reduced_linear_witness_supremum,
    hexagon_single_qubit_linear_witness,
    optimize_support_envelope_weights,
    qubit_rotation_process,
    qubit_three_symbol_process,
    qubit_three_symbol_quantum_realization,
    qudit_two_symbol_quantum_realization,
    simulate_words_upto,
    verify_support_envelope_proof_tree_exact_interval,
    words_upto,
)

RESULTS_PATH = Path(__file__).resolve().parents[1] / "results" / "certify_dynamical_and_exact_v5.json"


def _bloch_suffix_points(proc, suffixes):
    pts = []
    for v in suffixes:
        vec = proc.final.copy()
        for ch in reversed(v):
            vec = proc.transitions[ch] @ vec
        pts.append(2.0 * vec[1:])
    return np.asarray(pts, dtype=float)


def run_target_2a_dynamical_and_qubit_breaking() -> dict[str, object]:
    """Target 2A: Theorem 5 dynamical integer jump, 2-symbol L=7/8 upgrade, and 3-symbol single qubit breaking L+1."""
    print("\n=== Target 2A: Dynamical Self-Transition Locking & Single-Qubit Breaking of L+1 ===", flush=True)

    # 1. Exact Dynamical-vs-Static Integer Jump on 2-symbol pure single qubit at L = 5 (exact Decimal verified!)
    r0_j = np.array([0.836432, -0.506859, 0.208509], dtype=float)
    r0_j /= np.linalg.norm(r0_j)
    m0_j = np.array([-0.126605, -0.312931, 0.9413], dtype=float)
    m0_j /= np.linalg.norm(m0_j)
    proc_jump = qubit_rotation_process(theta_x=1.164526, theta_z=1.781875, initial_bloch=r0_j, measurement_axis=m0_j)
    prefs_j, suffs_j, u_j, v_j, _ = build_staircase_envelope_noiseless(proc_jump, 5, 3)
    mu_j = np.full(len(prefs_j), 1.0 / len(prefs_j), dtype=float)
    c_stat_j = certify_support_envelope_lower_bound_exact_interval(
        u_j, v_j, mu_j, prefixes=prefs_j, suffixes=suffs_j, use_dynamical=False,
        max_total_nodes=1200, prec=32, max_length=5, unique_word_count=63
    )
    c_dyn_j = certify_support_envelope_lower_bound_exact_interval(
        u_j, v_j, mu_j, prefixes=prefs_j, suffixes=suffs_j, use_dynamical=True,
        max_total_nodes=1200, prec=32, max_length=5, unique_word_count=63
    )
    print(
        f"  Dynamical jump (2-sym pure qubit L=5, Exact Decimal): "
        f"STATIC 1/UB={c_stat_j.continuous_state_lower_bound:.4f} (LB>={c_stat_j.certified_classical_state_lower_bound}) "
        f"-> DYN 1/UB={c_dyn_j.continuous_state_lower_bound:.4f} (LB>={c_dyn_j.certified_classical_state_lower_bound})",
        flush=True,
    )

    # 2. Upgraded 2-symbol pure single qubit {x, z} at L = 7 (LB >= 8) and L = 8 (LB >= 9, Exact Decimal verified!)
    tx2, tz2 = 1.04960590, 2.48667350
    r0_2 = np.array([0.4871648323765423, -0.013737497244843192, -0.8732019853762263], dtype=float)
    r0_2 /= np.linalg.norm(r0_2)
    m0_2 = np.array([-0.8568280008823818, -0.36493389483409405, -0.36423760007050265], dtype=float)
    m0_2 /= np.linalg.norm(m0_2)
    proc2 = qubit_rotation_process(theta_x=tx2, theta_z=tz2, initial_bloch=r0_2, measurement_axis=m0_2)

    two_sym_rows = []
    for ml, kp, budget in [(7, 4, 1800), (8, 4, 2600)]:
        prefs, suffs, u0, v0, val0 = build_staircase_envelope_noiseless(proc2, ml, kp, max_suffix_length=min(ml, 6))
        mu = optimize_support_envelope_weights(u0, v0, val0, _bloch_suffix_points(proc2, suffs), num_directions=200)
        # Keep top 22 active prefixes if larger for sharp convergence
        if np.count_nonzero(mu > 0) > 22:
            idx_top = np.argsort(mu)[::-1][:22]
            mu2 = np.zeros_like(mu)
            mu2[idx_top] = mu[idx_top]
            mu = mu2 / float(np.sum(mu2))
        uw = len({u + v for u in prefs for v in suffs if len(u) + len(v) <= ml})
        cert_ex = certify_support_envelope_lower_bound_exact_interval(
            u0, v0, mu, prefixes=prefs, suffixes=suffs, use_dynamical=True,
            max_total_nodes=budget, prec=32, max_length=ml, unique_word_count=uw
        )
        two_sym_rows.append({"max_length": ml, "unary_ceiling": ml + 1, "max_prefix_length": kp, **cert_ex.to_dict()})
        print(
            f"  2-sym Qubit L={ml} (unary<={ml+1}, Exact Decimal): "
            f"1/UB={cert_ex.continuous_state_lower_bound:.4f}, LB>={cert_ex.certified_classical_state_lower_bound}, "
            f"leaves={cert_ex.verified_leaf_count}, fallbacks={cert_ex.unverified_prune_fallbacks}",
            flush=True,
        )

    # 3. BREAKING L + 1 ON A SINGLE QUBIT (d = 2, C_quantum = 2): 3-symbol {x, y, z} at L = 5 & L = 6!
    tx3, ty3, tz3 = 1.75914457, 2.29487795, 1.29453942
    r0_3 = np.array([-0.04075796987067361, 0.5245481052920089, 0.8504046525781623], dtype=float)
    r0_3 /= np.linalg.norm(r0_3)
    m0_3 = np.array([-0.9162164224486367, -0.09681334484308433, 0.38881183559109334], dtype=float)
    m0_3 /= np.linalg.norm(m0_3)
    qreal3 = qubit_three_symbol_quantum_realization(tx3, ty3, tz3, r0_3, m0_3)
    proc3 = qubit_three_symbol_process(tx3, ty3, tz3, r0_3, m0_3)
    max_q_err = max(abs(qreal3.behavior(w) - proc3.behavior(w)) for w in words_upto(("x", "y", "z"), 4))
    assert max_q_err < 1e-13

    three_sym_noiseless = []
    cached_mu3: dict[tuple[int, int], np.ndarray] = {}
    for ml, kp, budget in [(5, 2, 500), (6, 2, 800), (6, 3, 3500)]:
        prefs, suffs, u0, v0, val0 = build_staircase_envelope_noiseless(proc3, ml, kp, max_suffix_length=min(ml, 4))
        mu = optimize_support_envelope_weights(u0, v0, val0, _bloch_suffix_points(proc3, suffs), num_directions=200)
        if np.count_nonzero(mu > 0) > 22:
            idx_top = np.argsort(mu)[::-1][:22]
            mu2 = np.zeros_like(mu)
            mu2[idx_top] = mu[idx_top]
            mu = mu2 / float(np.sum(mu2))
        cached_mu3[(ml, kp)] = mu
        uw = len({u + v for u in prefs for v in suffs if len(u) + len(v) <= ml})
        for eps in (0.0, 0.002):
            _, _, u_e, v_e, _ = build_staircase_envelope_noiseless(
                proc3, ml, kp, max_suffix_length=min(ml, 4), target_epsilon=eps
            )
            cert_ex = certify_support_envelope_lower_bound_exact_interval(
                u_e, v_e, mu, prefixes=prefs, suffixes=suffs,
                shift_words=("x", "y", "z"), use_dynamical=True,
                max_total_nodes=budget, prec=32, max_length=ml,
                target_epsilon=eps, unique_word_count=uw,
            )
            three_sym_noiseless.append(
                {
                    "max_length": ml,
                    "unary_ceiling": ml + 1,
                    "max_prefix_length": kp,
                    "breaks_unary_ceiling": cert_ex.certified_classical_state_lower_bound > ml + 1,
                    **cert_ex.to_dict(),
                }
            )
            print(
                f"  3-sym Qubit L={ml} (L+1={ml+1}), kp={kp}, eps={eps:.3f} (Exact Decimal): "
                f"1/UB={cert_ex.continuous_state_lower_bound:.4f}, LB>={cert_ex.certified_classical_state_lower_bound} "
                f"{'*** BREAKS L+1! ***' if cert_ex.certified_classical_state_lower_bound > ml + 1 else ''}",
                flush=True,
            )

    # 4. 99% Finite-Shot Chernoff--KL on 3-symbol single qubit at L = 6, kp = 3 (breaking L + 1 = 7!)
    three_sym_finite_shot = []
    mu_6_3 = cached_mu3[(6, 3)]
    for shots_per_word in (30_000, 100_000):
        ds3 = simulate_words_upto(proc3, 6, shots_per_word=shots_per_word, rng=np.random.default_rng(7000 + shots_per_word))
        prefs, suffs, uf, vf, _, uw, ts = build_staircase_envelope_finite_shot(
            ds3, 6, 3, max_suffix_length=4, target_epsilon=0.0, alpha=0.01
        )
        cert_fs = certify_support_envelope_lower_bound_exact_interval(
            uf, vf, mu_6_3, prefixes=prefs, suffixes=suffs,
            shift_words=("x", "y", "z"), use_dynamical=True,
            max_total_nodes=3500, prec=32, max_length=6,
            target_epsilon=0.0, alpha=0.01, total_shots=ts, unique_word_count=uw,
        )
        three_sym_finite_shot.append(
            {
                "shots_per_word": shots_per_word,
                "unary_ceiling": 7,
                "breaks_unary_ceiling": cert_fs.certified_classical_state_lower_bound > 7,
                **cert_fs.to_dict(),
            }
        )
        print(
            f"  3-sym Qubit L=6 Finite-Shot (M={shots_per_word:,}/w, 99%, Exact Decimal): "
            f"1/UB={cert_fs.continuous_state_lower_bound:.4f}, LB>={cert_fs.certified_classical_state_lower_bound} "
            f"{'*** BREAKS L+1=7! ***' if cert_fs.certified_classical_state_lower_bound > 7 else ''}",
            flush=True,
        )

    # 5. Hostile Soundness Audit (15-trial finite-shot MC on sharp 4-state permutation automaton!)
    p_perm = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
    mx_perm = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]], dtype=float)
    mz_perm = np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=float)
    e_perm = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
    perm4 = ClassicalRealization(("x", "z"), p_perm, {"x": mx_perm, "z": mz_perm}, e_perm).to_linear_process()
    prefs_p, suffs_p, u_p0, v_p0, val_p0 = build_staircase_envelope_noiseless(perm4, 6, 3)
    mu_p = np.full(len(prefs_p), 1.0 / len(prefs_p), dtype=float)
    mc_lbs = []
    for trial in range(15):
        ds_p = simulate_words_upto(perm4, 6, shots_per_word=5_000, rng=np.random.default_rng(15000 + trial))
        c_p = certify_dynamical_staircase_finite_shot(
            ds_p, 6, 3, mu_p, use_dynamical=True, alpha=0.01, max_total_nodes=400
        )
        mc_lbs.append(int(c_p.certified_classical_state_lower_bound))
    false_excl = sum(1 for lb in mc_lbs if lb > 4)
    print(f"  Soundness MC (4-state perm, 15 trials, 99%): lbs={set(mc_lbs)}, false_exclusions={false_excl}/15", flush=True)

    return {
        "dynamical_vs_static_jump_L5": {
            "params": {"theta_x": 1.164526, "theta_z": 1.781875, "r0": r0_j.tolist(), "m0": m0_j.tolist()},
            "static_exact_decimal": c_stat_j.to_dict(),
            "dynamical_exact_decimal": c_dyn_j.to_dict(),
        },
        "two_symbol_pure_qubit_upgraded": {
            "params": {"theta_x": tx2, "theta_z": tz2, "r0": r0_2.tolist(), "m0": m0_2.tolist()},
            "exact_decimal_results": two_sym_rows,
        },
        "three_symbol_single_qubit_breaking_L_plus_1": {
            "hilbert_dimension": qreal3.hilbert_dimension,
            "quantum_vs_bloch_max_error_L4": float(max_q_err),
            "params": {
                "theta_x": tx3, "theta_y": ty3, "theta_z": tz3,
                "r0": r0_3.tolist(), "m0": m0_3.tolist(),
            },
            "noiseless_exact_decimal": three_sym_noiseless,
            "finite_shot_99_exact_decimal": three_sym_finite_shot,
        },
        "hostile_mc_calibration_4state_perm": {
            "trials": 15,
            "shots_per_word": 5_000,
            "alpha": 0.01,
            "certified_lbs": mc_lbs,
            "false_exclusions": false_excl,
        },
    }


def run_target_2b_linear_witness_and_continuum() -> dict[str, object]:
    """Target 2B: Sharp single-qubit linear-witness constant & exact Decimal continuum S^2/S^1 enclosures."""
    print("\n=== Target 2B: Sharp Linear-Witness Bounds & Exact Continuum S^2 / S^1 Enclosures ===", flush=True)

    # 1. Exact 6x6 Hexagon witness (= 3.00000000 exact rational!)
    hex_w = hexagon_single_qubit_linear_witness(antipodal_penalty=3)
    print(
        f"  Exact 6x6 Hexagon witness: <W,H>={hex_w['inner_product_exact']}, "
        f"gamma_+={hex_w['gamma_plus_exact']}, exact ratio={hex_w['linear_lower_bound_ratio_exact']}",
        flush=True,
    )

    # 2. Exact symmetry-reduced linear-witness audit across S^1 polygons & S^2 Platonic/Archimedean blocks
    s1_rows = []
    for n_gon in (3, 4, 5, 6, 8, 10, 12, 18):
        ang = 2.0 * pi * np.arange(n_gon) / float(n_gon)
        pts = np.column_stack([np.cos(ang), np.sin(ang)])
        h = 0.5 * (1.0 + pts @ pts.T)
        keys = np.array([[min((i - j) % n_gon, (j - i) % n_gon) for j in range(n_gon)] for i in range(n_gon)])
        res = exact_symmetry_reduced_linear_witness_supremum(h, keys, vertex_transitive=True, max_iters=60)
        s1_rows.append({"block": f"S1_{n_gon}gon", "shape": [n_gon, n_gon], **res})
        print(f"  S^1 {n_gon:2d}-gon: exact ratio = {res['exact_ratio']:.8f} (conv={res['converged']})", flush=True)

    # S^2 polyhedra
    phi = 0.5 * (1.0 + sqrt(5.0))
    octa = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=float)
    cube = np.array([[s1, s2, s3] for s1 in (-1, 1) for s2 in (-1, 1) for s3 in (-1, 1)], dtype=float) / sqrt(3.0)
    cubocta = np.array(
        [[s1, s2, 0] for s1 in (-1, 1) for s2 in (-1, 1)]
        + [[s1, 0, s2] for s1 in (-1, 1) for s2 in (-1, 1)]
        + [[0, s1, s2] for s1 in (-1, 1) for s2 in (-1, 1)],
        dtype=float,
    ) / sqrt(2.0)
    ico = np.array(
        [(0, s1, s2 * phi) for s1 in (-1, 1) for s2 in (-1, 1)]
        + [(s1, s2 * phi, 0) for s1 in (-1, 1) for s2 in (-1, 1)]
        + [(s2 * phi, 0, s1) for s1 in (-1, 1) for s2 in (-1, 1)],
        dtype=float,
    )
    ico /= np.linalg.norm(ico, axis=1, keepdims=True)
    dodec = [[s1, s2, s3] for s1 in (-1, 1) for s2 in (-1, 1) for s3 in (-1, 1)]
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            dodec.extend([[0, s1 / phi, s2 * phi], [s1 / phi, s2 * phi, 0], [s2 * phi, 0, s1 / phi]])
    dodec = np.array(dodec, dtype=float)
    dodec /= np.linalg.norm(dodec, axis=1, keepdims=True)

    s2_blocks = [
        ("12x12_icosahedron", ico, ico, True),
        ("12x12_cuboctahedron", cubocta, cubocta, True),
        ("20x20_dodecahedron", dodec, dodec, True),
        ("20x32_dodec_x_ico_dodec", dodec, np.vstack([ico, dodec]), False),
    ]
    s2_rows = []
    for name, p_pts, q_pts, vt in s2_blocks:
        g_mat = p_pts @ q_pts.T
        h_mat = 0.5 * (1.0 + g_mat)
        if q_pts.shape[0] == 32:
            orb_q = [0] * 12 + [1] * 20
            keys = np.empty(g_mat.shape, dtype=object)
            for i in range(g_mat.shape[0]):
                for j in range(g_mat.shape[1]):
                    keys[i, j] = (orb_q[j], round(float(g_mat[i, j]), 4))
        else:
            keys = np.round(g_mat, 5)
        res = exact_symmetry_reduced_linear_witness_supremum(h_mat, keys, vertex_transitive=vt, max_iters=120)
        s2_rows.append({"block": name, "shape": list(h_mat.shape), **res})
        print(f"  S^2 {name:24s}: exact ratio = {res['exact_ratio']:.8f} (conv={res['converged']})", flush=True)

    # 3. Exact 36-digit Decimal continuum support-envelope enclosures for S^2 and S^1!
    enc_s2 = certify_continuum_sphere_support_envelope("S2", num_lb_cells=64, num_ub_cells=56, prec=36)
    enc_s1 = certify_continuum_sphere_support_envelope("S1", num_lb_cells=64, num_ub_cells=48, prec=36)
    print(
        f"  Exact Continuum S^2: sup in [{enc_s2.sup_integral_lo:.8f}, {enc_s2.sup_integral_hi:.8f}], "
        f"1/sup in [{enc_s2.inv_sup_lo:.6f}, {enc_s2.inv_sup_hi:.6f}], "
        f"EXACT int = [{enc_s2.proved_integer_ceiling_min}, {enc_s2.proved_integer_ceiling_max}]",
        flush=True,
    )
    print(
        f"  Exact Continuum S^1: sup in [{enc_s1.sup_integral_lo:.8f}, {enc_s1.sup_integral_hi:.8f}], "
        f"1/sup in [{enc_s1.inv_sup_lo:.6f}, {enc_s1.inv_sup_hi:.6f}], "
        f"EXACT int = [{enc_s1.proved_integer_ceiling_min}, {enc_s1.proved_integer_ceiling_max}]",
        flush=True,
    )

    return {
        "hexagon_exact_witness": {
            "inner_product_exact": hex_w["inner_product_exact"],
            "gamma_plus_exact": hex_w["gamma_plus_exact"],
            "linear_lower_bound_ratio_exact": hex_w["linear_lower_bound_ratio_exact"],
            "rebit_proved_bracket": [3.0, float(pi)],
            "qubit_proved_bracket": [3.0, 4.0],
        },
        "s1_polygon_exact_suprema": s1_rows,
        "s2_polyhedron_exact_suprema": s2_rows,
        "continuum_s2_exact_decimal": enc_s2.to_dict(),
        "continuum_s1_exact_decimal": enc_s1.to_dict(),
    }


def run_target_2c_exact_svd_theorem4_upgrade() -> dict[str, object]:
    """Target 2C: Exact Weyl--Polar--Frobenius Decimal SVD upgrade of Theorem 4 across d = 3, 4, 5."""
    print("\n=== Target 2C: Exact Decimal Weyl--Polar--Frobenius SVD Upgrade of Theorem 4 ===", flush=True)
    rows = []
    specs = [
        ("Qutrit (d=3)", 3, 5, 3, 3, 0.01, 500),
        ("Two-Qubit (d=4)", 4, 9, 4, 4, 0.01, 600),
        ("Ququint (d=5)", 5, 11, 5, 5, 0.005, 600),
    ]
    for label, dim, seed, lp, ls, eps_target, shots in specs:
        qreal = qudit_two_symbol_quantum_realization(dim, seed=seed)
        proc = qreal.to_linear_process()
        h = build_hankel(proc.behavior, ("x", "z"), lp, ls).matrix
        rep_nl = certify_unconditional_hankel_rank_exact_interval_noiseless(
            h, lp, ls, target_epsilon=eps_target, prec=32
        )
        ds = simulate_words_upto(proc, lp + ls, shots_per_word=shots, rng=np.random.default_rng(5000 + dim))
        rep_fs = certify_unconditional_hankel_rank_exact_interval_finite_shot(
            ds, lp, ls, target_epsilon=0.0, alpha=0.01, prec=32
        )
        print(
            f"  {label:16s} L={lp+ls:2d} (L+1={lp+ls+1:2d}): "
            f"Noiseless(eps={eps_target}) LB>={rep_nl.certified_classical_state_lower_bound} "
            f"(eta_svd={float(rep_nl.svd_certified_perturbation_decimal):.2e}), "
            f"99% Finite-Shot({rep_fs.total_shots:,} shots) LB>={rep_fs.certified_classical_state_lower_bound} "
            f"(eta_svd={float(rep_fs.svd_certified_perturbation_decimal):.2e})",
            flush=True,
        )
        rows.append(
            {
                "label": label,
                "hilbert_dimension": dim,
                "seed": seed,
                "noiseless_exact_decimal": rep_nl.to_dict(),
                "finite_shot_99_exact_decimal": rep_fs.to_dict(),
            }
        )
    return {"qudit_exact_decimal_theorem4": rows}


def main() -> None:
    t0 = time.perf_counter()
    results = {
        "target_2a": run_target_2a_dynamical_and_qubit_breaking(),
        "target_2b": run_target_2b_linear_witness_and_continuum(),
        "target_2c": run_target_2c_exact_svd_theorem4_upgrade(),
        "elapsed_seconds": 0.0,
    }
    results["elapsed_seconds"] = time.perf_counter() - t0
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved ANANKE v5 results to {RESULTS_PATH} in {results['elapsed_seconds']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
