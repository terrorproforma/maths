"""Unit and hostile soundness tests for ANANKE v5 (Targets 2A, 2B, 2C)."""

from __future__ import annotations

from decimal import Decimal
from math import pi, sqrt
import unittest

import numpy as np

from ananke import (
    ClassicalRealization,
    ProofNode,
    SupportEnvelopeProofTree,
    build_hankel,
    build_staircase_envelope_noiseless,
    certify_continuum_sphere_support_envelope,
    certify_dynamical_staircase_finite_shot,
    certify_dynamical_staircase_noiseless,
    certify_dynamical_support_envelope_lower_bound,
    certify_singular_values_exact_interval,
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
    simplex_box_linear_ratio,
    simulate_words_upto,
    verify_support_envelope_proof_tree_exact_interval,
    words_upto,
)


class AnankeV5Tests(unittest.TestCase):
    def test_three_symbol_qubit_quantum_vs_bloch_exact_match(self) -> None:
        """Verified d=2 three-symbol QuantumRealization matches 4D Bloch LinearProcess to <1e-14."""
        tx, ty, tz = 1.75914457, 2.29487795, 1.29453942
        r0 = np.array([-0.04075797, 0.52454811, 0.85040465], dtype=float)
        r0 /= np.linalg.norm(r0)
        m0 = np.array([-0.91621642, -0.09681334, 0.38881184], dtype=float)
        m0 /= np.linalg.norm(m0)

        qreal = qubit_three_symbol_quantum_realization(tx, ty, tz, r0, m0)
        self.assertEqual(qreal.hilbert_dimension, 2)
        self.assertEqual(qreal.liouville_dimension, 4)

        proc_bloch = qubit_three_symbol_process(tx, ty, tz, r0, m0)
        proc_liouv = qreal.to_linear_process()
        for w in words_upto(("x", "y", "z"), 4):
            p_q = qreal.behavior(w)
            p_b = proc_bloch.behavior(w)
            p_l = proc_liouv.behavior(w)
            self.assertAlmostEqual(p_q, p_b, places=13)
            self.assertAlmostEqual(p_q, p_l, places=13)

    def test_theorem5_hostile_soundness_on_classical_hmms_permutations_and_shift_registers(self) -> None:
        """CRITICAL SOUNDNESS: Theorem 5 + Exact Decimal verifier NEVER falsely exclude any K-state HMM."""
        rng = np.random.default_rng(2026)

        # 1. Random 2-symbol K-state HMMs (K = 2, 3, 4, 5)
        for k in (2, 3, 4, 5):
            p = rng.dirichlet(np.ones(k))
            mx = rng.dirichlet(np.ones(k) * 0.4, size=k)
            mz = rng.dirichlet(np.ones(k) * 0.4, size=k)
            e = rng.uniform(0.0, 1.0, size=k)
            proc = ClassicalRealization(("x", "z"), p, {"x": mx, "z": mz}, e).to_linear_process()
            prefs, suffs, u0, v0, _ = build_staircase_envelope_noiseless(proc, 5, 2)
            mu = np.full(len(prefs), 1.0 / len(prefs))
            cert_exact = certify_support_envelope_lower_bound_exact_interval(
                u0,
                v0,
                mu,
                prefixes=prefs,
                suffixes=suffs,
                shift_words=("x", "z", "xx", "xz"),
                use_dynamical=True,
                max_total_nodes=300,
                prec=32,
            )
            self.assertLessEqual(cert_exact.certified_classical_state_lower_bound, k)

        # 2. Deterministic K-state 2-symbol permutation automata (K = 2, 3, 4, 5)
        for k in (2, 3, 4, 5):
            mx_p = np.roll(np.eye(k, dtype=float), 1, axis=1)
            mz_p = np.eye(k, dtype=float)
            mz_p[0, 0] = 0.0
            mz_p[1, 1] = 0.0
            mz_p[0, 1] = 1.0
            mz_p[1, 0] = 1.0
            p_p = np.zeros(k, dtype=float)
            p_p[0] = 1.0
            e_p = np.zeros(k, dtype=float)
            e_p[0] = 1.0
            proc_p = ClassicalRealization(("x", "z"), p_p, {"x": mx_p, "z": mz_p}, e_p).to_linear_process()
            prefs, suffs, u0, v0, _ = build_staircase_envelope_noiseless(proc_p, 6, 3)
            mu = np.full(len(prefs), 1.0 / len(prefs))
            cert_p = certify_support_envelope_lower_bound_exact_interval(
                u0,
                v0,
                mu,
                prefixes=prefs,
                suffixes=suffs,
                shift_words=("x", "z", "xx", "xz", "zx", "zz"),
                use_dynamical=True,
                max_total_nodes=400,
                prec=32,
            )
            self.assertLessEqual(cert_p.certified_classical_state_lower_bound, k)

        # 3. Deterministic 4-state shift register with sink on 2 symbols
        mx_sr = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 1]], dtype=float)
        mz_sr = np.array([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 0, 0, 1]], dtype=float)
        p_sr = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
        e_sr = np.array([1.0, 0.0, 1.0, 0.0], dtype=float)
        proc_sr = ClassicalRealization(("x", "z"), p_sr, {"x": mx_sr, "z": mz_sr}, e_sr).to_linear_process()
        prefs, suffs, u0, v0, _ = build_staircase_envelope_noiseless(proc_sr, 6, 3)
        mu = np.full(len(prefs), 1.0 / len(prefs))
        cert_sr = certify_support_envelope_lower_bound_exact_interval(
            u0, v0, mu, prefixes=prefs, suffixes=suffs, use_dynamical=True, max_total_nodes=400, prec=32
        )
        self.assertLessEqual(cert_sr.certified_classical_state_lower_bound, 4)

        # 4. Random 3-symbol 3-state classical HMM
        p3 = rng.dirichlet(np.ones(3))
        m3 = {sym: rng.dirichlet(np.ones(3) * 0.5, size=3) for sym in ("x", "y", "z")}
        e3 = rng.uniform(0.0, 1.0, size=3)
        proc3 = ClassicalRealization(("x", "y", "z"), p3, m3, e3).to_linear_process()
        prefs, suffs, u0, v0, _ = build_staircase_envelope_noiseless(proc3, 4, 2)
        mu = np.full(len(prefs), 1.0 / len(prefs))
        cert3 = certify_support_envelope_lower_bound_exact_interval(
            u0, v0, mu, prefixes=prefs, suffixes=suffs, shift_words=("x", "y", "z"),
            use_dynamical=True, max_total_nodes=300, prec=32
        )
        self.assertLessEqual(cert3.certified_classical_state_lower_bound, 3)

    def test_theorem5_dynamical_integer_jump_over_static_verified_exact_decimal(self) -> None:
        """Theorem 5 strictly jumps from static LB >= 4 to dynamical LB >= 5 on a pure qubit at L=5."""
        r0 = np.array([0.836432, -0.506859, 0.208509], dtype=float)
        r0 /= np.linalg.norm(r0)
        m0 = np.array([-0.126605, -0.312931, 0.9413], dtype=float)
        m0 /= np.linalg.norm(m0)
        proc = qubit_rotation_process(theta_x=1.164526, theta_z=1.781875, initial_bloch=r0, measurement_axis=m0)
        prefs, suffs, u0, v0, _ = build_staircase_envelope_noiseless(proc, 5, 3)
        mu = np.full(len(prefs), 1.0 / len(prefs))

        cert_static = certify_support_envelope_lower_bound_exact_interval(
            u0, v0, mu, prefixes=prefs, suffixes=suffs, use_dynamical=False, max_total_nodes=900, prec=32
        )
        cert_dyn = certify_support_envelope_lower_bound_exact_interval(
            u0, v0, mu, prefixes=prefs, suffixes=suffs, use_dynamical=True, max_total_nodes=900, prec=32
        )
        self.assertEqual(cert_static.certified_classical_state_lower_bound, 4)
        self.assertGreaterEqual(cert_dyn.certified_classical_state_lower_bound, 5)
        self.assertGreater(
            Decimal(cert_dyn.continuous_state_lower_bound_decimal),
            Decimal(cert_static.continuous_state_lower_bound_decimal),
        )
        self.assertEqual(cert_dyn.unverified_prune_fallbacks, 0)

    def test_single_qubit_breaks_L_plus_1_at_L5_exact_decimal(self) -> None:
        """3-symbol single qubit (C_quantum = 2) breaks L+1 = 6 at L=5 (N >= 7) in exact Decimal intervals."""
        tx, ty, tz = 1.75914457, 2.29487795, 1.29453942
        r0 = np.array([-0.04075796987067361, 0.5245481052920089, 0.8504046525781623], dtype=float)
        m0 = np.array([-0.9162164224486367, -0.09681334484308433, 0.38881183559109334], dtype=float)
        proc = qubit_three_symbol_process(tx, ty, tz, r0, m0)
        prefs, suffs, u0, v0, val0 = build_staircase_envelope_noiseless(proc, 5, 2, max_suffix_length=4)
        pts_q = []
        for v in suffs:
            vec = proc.final.copy()
            for ch in reversed(v):
                vec = proc.transitions[ch] @ vec
            pts_q.append(2.0 * vec[1:])
        mu = optimize_support_envelope_weights(u0, v0, val0, np.asarray(pts_q, dtype=float), num_directions=180)
        cert_exact = certify_support_envelope_lower_bound_exact_interval(
            u0,
            v0,
            mu,
            prefixes=prefs,
            suffixes=suffs,
            shift_words=("x", "y", "z"),
            use_dynamical=True,
            max_total_nodes=400,
            prec=32,
            max_length=5,
        )
        self.assertGreaterEqual(cert_exact.certified_classical_state_lower_bound, 7)  # Strictly > L + 1 = 6!
        self.assertEqual(cert_exact.unverified_prune_fallbacks, 0)

    def test_exact_decimal_verifier_adversarial_tampering_and_regressions(self) -> None:
        """Adversarial proof-tree tampering, Sterbenz cancellation, and 1e308 weights are 100% sound."""
        # 1. Sterbenz-cancellation regression (feasible a = (0.72, 0.5))
        u_cancel = np.array([[0.7199999999999898], [1.0]], dtype=float)
        v_cancel = np.array([[1.0], [7.093091546216278e-15]], dtype=float)
        c_cancel = certify_support_envelope_lower_bound_exact_interval(
            u_cancel, v_cancel, weights=[0.5, 0.5], prec=36
        )
        self.assertGreaterEqual(Decimal(c_cancel.certified_sup_upper_bound_decimal), Decimal("0.61"))

        # 2. Huge weights [1e308, 1e308] never overflow in exact Decimal
        u_const = np.full((2, 2), 0.5, dtype=float)
        c_big = certify_support_envelope_lower_bound_exact_interval(
            u_const, u_const, weights=[1e308, 1e308], prec=32
        )
        self.assertEqual(c_big.certified_classical_state_lower_bound, 1)

        # 3. Adversarial fake "pruned" node CANNOT fool exact Decimal verifier!
        raw = certify_dynamical_support_envelope_lower_bound(
            u_const, u_const, weights=[0.5, 0.5], use_dynamical=False, record_proof_tree=True
        )
        assert raw.proof_tree is not None
        fake_nodes = {
            nid: ProofNode(node_id=nid, kind="pruned", i_star=node.i_star)
            for nid, node in raw.proof_tree.nodes.items()
        }
        fake_tree = SupportEnvelopeProofTree(
            active_indices=raw.proof_tree.active_indices,
            alphas=raw.proof_tree.alphas,
            shift_words=(),
            use_dynamical=False,
            root_nodes=raw.proof_tree.root_nodes,
            nodes=fake_nodes,
        )
        c_tampered = verify_support_envelope_proof_tree_exact_interval(fake_tree, u_const, u_const, [0.5, 0.5])
        self.assertGreater(c_tampered.unverified_prune_fallbacks, 0)
        self.assertEqual(c_tampered.certified_classical_state_lower_bound, 1)

        # 4. Omitting a strictly positive weight in active_indices is rejected
        bad_tree = SupportEnvelopeProofTree(
            active_indices=(0,),
            alphas=raw.proof_tree.alphas,
            shift_words=(),
            use_dynamical=False,
            root_nodes=tuple(r for r in raw.proof_tree.root_nodes if r[0] == 0),
            nodes=raw.proof_tree.nodes,
        )
        with self.assertRaises(ValueError):
            verify_support_envelope_proof_tree_exact_interval(bad_tree, u_const, u_const, [1.0, 1e-12])

    def test_theorem1_prime_exact_hexagon_ratio_3_and_cuboctahedron(self) -> None:
        """Theorem 1': Exact 6x6 hexagon single-qubit witness reaches exact 3 (> 8/3), cubocta = 3."""
        hex_res = hexagon_single_qubit_linear_witness()
        self.assertEqual(hex_res["inner_product_exact"], "6")
        self.assertEqual(hex_res["gamma_plus_exact"], 2)
        self.assertEqual(hex_res["linear_lower_bound_ratio_exact"], "3")
        self.assertAlmostEqual(float(hex_res["linear_lower_bound_ratio"]), 3.0, places=12)

        # Cross-check with v4's simplex_box_linear_ratio
        v4_check = simplex_box_linear_ratio(hex_res["hankel_matrix"], hex_res["witness_matrix"])
        self.assertAlmostEqual(v4_check["linear_lower_bound_ratio"], 3.0, places=12)

        # Cross-check exact 6-cycle qubit realization (R_z(pi/3) on equator!)
        proc_hex = qubit_rotation_process(
            theta_x=0.0,
            theta_z=pi / 3.0,
            initial_bloch=np.array([1.0, 0.0, 0.0]),
            measurement_axis=np.array([1.0, 0.0, 0.0]),
        )
        h_from_proc = np.array(
            [[proc_hex.behavior("z" * ((i - j) % 6)) for j in range(6)] for i in range(6)],
            dtype=float,
        )
        self.assertLess(float(np.max(np.abs(h_from_proc - hex_res["hankel_matrix"]))), 1e-12)

        # Symmetry-reduced exact cutting-plane on 12x12 cuboctahedron (S^2!) gives exact 3.0
        cubocta = np.array(
            [[s1, s2, 0] for s1 in (-1, 1) for s2 in (-1, 1)]
            + [[s1, 0, s2] for s1 in (-1, 1) for s2 in (-1, 1)]
            + [[0, s1, s2] for s1 in (-1, 1) for s2 in (-1, 1)],
            dtype=float,
        ) / sqrt(2.0)
        g_cub = cubocta @ cubocta.T
        res_cub = exact_symmetry_reduced_linear_witness_supremum(
            0.5 * (1.0 + g_cub), np.round(g_cub, 5), vertex_transitive=True, max_iters=30
        )
        self.assertTrue(res_cub["converged"])
        self.assertAlmostEqual(float(res_cub["exact_ratio"]), 3.0, places=6)

    def test_theorem2_prime_exact_continuum_s2_and_s1_enclosures(self) -> None:
        """Theorem 2': Exact Decimal enclosure proves exact ceiling 12 on S^2 and 7 on S^1."""
        s2 = certify_continuum_sphere_support_envelope("S2", num_lb_cells=48, num_ub_cells=48, prec=36)
        self.assertGreater(Decimal(s2.sup_integral_lo_decimal), Decimal(1) / Decimal(12))
        self.assertLess(Decimal(s2.sup_integral_hi_decimal), Decimal(1) / Decimal(11))
        self.assertEqual(s2.proved_integer_ceiling_min, 12)
        self.assertEqual(s2.proved_integer_ceiling_max, 12)

        s1 = certify_continuum_sphere_support_envelope("S1", num_lb_cells=48, num_ub_cells=36, prec=36)
        self.assertGreater(Decimal(s1.sup_integral_lo_decimal), Decimal(1) / Decimal(7))
        self.assertLess(Decimal(s1.sup_integral_hi_decimal), Decimal(1) / Decimal(6))
        self.assertEqual(s1.proved_integer_ceiling_min, 7)
        self.assertEqual(s1.proved_integer_ceiling_max, 7)

    def test_exact_decimal_svd_residual_and_theorem4_upgrade(self) -> None:
        """Target 2C: Exact Weyl--Polar--Frobenius SVD bound replaces heuristic _svd_numerical_guard."""
        # 1. Exact rank-3 matrix: 4th singular value lower bound MUST be 0!
        rng = np.random.default_rng(7)
        a = rng.normal(size=(8, 3))
        b = rng.normal(size=(3, 8))
        mat = a @ b
        svd_cert = certify_singular_values_exact_interval(mat, prec=32)
        self.assertLess(svd_cert.eta_svd_cert, 1e-11)
        self.assertGreater(svd_cert.certified_lower_bounds[2], 0.1)
        self.assertEqual(Decimal(svd_cert.certified_lower_bounds_decimal[3]), Decimal(0))

        # 2. Adversarial corrupted SVD factors MUST NOT certify inflated singular values!
        fake_u = np.eye(8, dtype=float)
        fake_s = np.full(8, 10.0, dtype=float)
        fake_vt = np.eye(8, dtype=float)
        svd_bad = certify_singular_values_exact_interval(mat, prec=32, approx_svd=(fake_u, fake_s, fake_vt))
        self.assertGreater(svd_bad.eta_svd_cert, 10.0)
        for lo_str in svd_bad.certified_lower_bounds_decimal:
            self.assertEqual(Decimal(lo_str), Decimal(0))

        # 3. Exact Decimal Theorem 4 on qutrit (d=3, L=6): certifies N >= 9 > 7 = L + 1!
        qutrit = qudit_two_symbol_quantum_realization(3, seed=5).to_linear_process()
        h3 = build_hankel(qutrit.behavior, ("x", "z"), 3, 3).matrix
        rep_exact = certify_unconditional_hankel_rank_exact_interval_noiseless(
            h3, 3, 3, target_epsilon=0.005, prec=32
        )
        self.assertEqual(rep_exact.certified_classical_state_lower_bound, 9)
        self.assertTrue(rep_exact.breaks_unary_ceiling)
        self.assertLess(Decimal(rep_exact.svd_certified_perturbation_decimal), Decimal("1e-11"))

        ds3 = simulate_words_upto(qutrit, 6, shots_per_word=1500, rng=np.random.default_rng(42))
        rep_shot = certify_unconditional_hankel_rank_exact_interval_finite_shot(ds3, 3, 3, alpha=0.01, prec=32)
        self.assertEqual(rep_shot.certified_classical_state_lower_bound, 9)
        self.assertTrue(rep_shot.breaks_unary_ceiling)

        # 4. Soundness on 4-state classical HMM (never exceeds 4!)
        p4 = rng.dirichlet(np.ones(4))
        mx4 = rng.dirichlet(np.ones(4), size=4)
        mz4 = rng.dirichlet(np.ones(4), size=4)
        e4 = rng.uniform(0.0, 1.0, size=4)
        cl4 = ClassicalRealization(("x", "z"), p4, {"x": mx4, "z": mz4}, e4).to_linear_process()
        h_cl4 = build_hankel(cl4.behavior, ("x", "z"), 3, 3).matrix
        rep_cl4 = certify_unconditional_hankel_rank_exact_interval_noiseless(h_cl4, 3, 3, prec=32)
        self.assertLessEqual(rep_cl4.certified_classical_state_lower_bound, 4)

    def test_dynamical_staircase_wrappers_and_rectangular_linear_witness(self) -> None:
        """Exercise certify_dynamical_staircase_noiseless/finite_shot wrappers and m > n transpose."""
        r0 = np.array([0.836432, -0.506859, 0.208509], dtype=float)
        r0 /= np.linalg.norm(r0)
        m0 = np.array([-0.126605, -0.312931, 0.9413], dtype=float)
        m0 /= np.linalg.norm(m0)
        proc = qubit_rotation_process(theta_x=1.164526, theta_z=1.781875, initial_bloch=r0, measurement_axis=m0)
        c_nl = certify_dynamical_staircase_noiseless(proc, max_length=5, max_prefix_length=2, max_total_nodes=250)
        self.assertGreaterEqual(c_nl.certified_classical_state_lower_bound, 3)

        ds = simulate_words_upto(proc, 5, shots_per_word=4000, rng=np.random.default_rng(19))
        mu_u = np.full(7, 1.0 / 7.0, dtype=float)
        c_fs = certify_dynamical_staircase_finite_shot(
            ds, max_length=5, max_prefix_length=2, weights=mu_u, alpha=0.01, max_total_nodes=250
        )
        self.assertGreaterEqual(c_fs.certified_classical_state_lower_bound, 2)
        self.assertEqual(c_fs.alpha, 0.01)

        # Rectangular m > n (12x6) S^1 block exercises transpose path of exact_symmetry_reduced_linear_witness_supremum
        ang12 = 2.0 * pi * np.arange(12) / 12.0
        ang6 = 2.0 * pi * np.arange(6) / 6.0
        p12 = np.column_stack([np.cos(ang12), np.sin(ang12)])
        q6 = np.column_stack([np.cos(ang6), np.sin(ang6)])
        g_rect = p12 @ q6.T
        res_rect = exact_symmetry_reduced_linear_witness_supremum(
            0.5 * (1.0 + g_rect), np.round(g_rect, 5), vertex_transitive=True, max_iters=30
        )
        self.assertTrue(res_rect["converged"])
        self.assertAlmostEqual(float(res_rect["exact_ratio"]), 3.0, places=6)

    def test_v5_referee_regressions(self) -> None:
        """Codex GPT-6.2 & Claude Fable 5.2 v5 referee regression checks."""
        # (a) One-state HMM with e = 0.3 must have exact Decimal U + V >= 1 and NEVER certify N >= 2
        from decimal import Decimal as D, localcontext
        from ananke import ClassicalRealization, build_staircase_envelope_noiseless
        from ananke.exact_interval_certificates import certify_singular_values_exact_interval
        from ananke.interval import pi_interval

        hmm1 = ClassicalRealization(("x",), np.array([1.0]), {"x": np.array([[1.0]])}, np.array([0.3])).to_linear_process()
        _, _, u1, v1, _ = build_staircase_envelope_noiseless(hmm1, max_length=1, max_prefix_length=0)
        self.assertGreaterEqual(D.from_float(float(u1[0, 0])) + D.from_float(float(v1[0, 0])), D(1))

        # (b) Exact Decimal SVD float64 export must round UPWARD (>= sqrt(3) on H=[1,1,1])
        #     and negative U entries must also round acc_hi UPWARD (Fable S1 regression)
        h_row = np.array([[1.0, 1.0, 1.0]], dtype=float)
        svd_res = certify_singular_values_exact_interval(
            h_row,
            approx_svd=(
                np.array([[1.0]], dtype=float),
                np.array([0.0], dtype=float),
                np.array([[1.0, 0.0, 0.0]], dtype=float),
            ),
            prec=32,
        )
        self.assertGreaterEqual(D.from_float(svd_res.certified_upper_bounds[0]), D(3).sqrt())
        svd_neg = certify_singular_values_exact_interval(
            h_row,
            approx_svd=(
                np.array([[-1.0]], dtype=float),
                np.array([1.7320508075688772], dtype=float),
                np.array([[-1.0 / sqrt(3.0), -1.0 / sqrt(3.0), -1.0 / sqrt(3.0)]], dtype=float),
            ),
            prec=32,
        )
        self.assertGreaterEqual(D.from_float(svd_neg.certified_upper_bounds[0]), D(3).sqrt())
        self.assertLessEqual(D.from_float(svd_neg.certified_lower_bounds[0]), D(3).sqrt())

        # (c) pi_interval(36) under tight ambient localcontext (prec=2, Emin=-4, Emax=4) must succeed
        with localcontext() as ctx:
            ctx.prec = 2
            ctx.Emin = -4
            ctx.Emax = 4
            pi_enc = pi_interval(36)
            self.assertLess(pi_enc.lo, pi_enc.hi)

        # (d) Non-vertex-transitive linear witness oracle must constrain rows without row 0
        h_non_vt = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=float)
        keys_non_vt = np.array([[0, 1], [2, 3]], dtype=int)
        res_non_vt = exact_symmetry_reduced_linear_witness_supremum(
            h_non_vt, keys_non_vt, vertex_transitive=False, max_iters=30
        )
        self.assertTrue(res_non_vt["converged"])
        self.assertAlmostEqual(float(res_non_vt["exact_ratio"]), 1.0, places=6)

        # (e) Codex Round-2 regression: catastrophic float64 cancellation in LinearProcess
        #     ((2^53, 0.3, -2^53) cyclic shift has exact constant behavior 0.3 -> 1 state suffices!)
        from ananke.process import LinearProcess
        import sys

        lp_cancel = LinearProcess(
            alphabet=("x",),
            initial=np.array([float(1 << 53), 0.3, -float(1 << 53)], dtype=float),
            transitions={"x": np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=float)},
            final=np.array([1.0, 1.0, 1.0], dtype=float),
        )
        c_cancel_st = certify_dynamical_staircase_noiseless(
            lp_cancel, max_length=2, max_prefix_length=2, use_dynamical=False, max_total_nodes=200
        )
        c_cancel_dyn = certify_dynamical_staircase_noiseless(
            lp_cancel, max_length=2, max_prefix_length=2, use_dynamical=True, max_total_nodes=200
        )
        self.assertEqual(c_cancel_st.certified_classical_state_lower_bound, 1)
        self.assertEqual(c_cancel_dyn.certified_classical_state_lower_bound, 1)

        # (f) Codex Round-2 regression: [[float_max, float_max]] default SVD must not overflow
        fmax = sys.float_info.max
        svd_big = certify_singular_values_exact_interval(np.array([[fmax, fmax]], dtype=float), prec=32)
        target_big = D.from_float(fmax) * D(2).sqrt()
        self.assertLessEqual(D(svd_big.certified_lower_bounds_decimal[0]), target_big)
        self.assertGreaterEqual(D(svd_big.certified_upper_bounds_decimal[0]), target_big)


if __name__ == "__main__":
    unittest.main()
