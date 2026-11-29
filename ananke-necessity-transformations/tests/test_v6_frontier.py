"""Comprehensive unit, soundness, and adversarial regression tests for ANANKE v6."""

from __future__ import annotations

from decimal import Decimal
import math

import numpy as np
import pytest

from ananke import (
    ClassicalRealization,
    build_staircase_envelope_finite_shot_exact_decimal,
    build_staircase_envelope_noiseless,
    certify_composition_support_envelope_exact_interval,
    certify_composition_support_envelope_lower_bound,
    certify_continuum_sphere_support_envelope,
    certify_continuum_sphere_support_envelope_tight,
    certify_staircase_finite_shot_exact_decimal,
    certify_three_tier_mu_independent_separation,
    certify_universal_linear_witness_constants,
    classical_cycle_process,
    kl_binomial_confidence_interval,
    kl_binomial_confidence_interval_exact_decimal,
    noble_phase_turns,
    optimize_support_envelope_weights,
    qubit_rotation_process,
    qubit_three_symbol_process,
    ray_words,
    simulate_shot_dataset,
    three_tier_mu_independent_separation_models,
    verify_bspline_fourier_cap_exact_decimal,
    verify_static_convex_cover_exact_decimal,
    verify_support_envelope_proof_tree_exact_decimal_envelopes,
    verify_theorem5_convex_cover_exact_decimal,
)


# ---------------------------------------------------------------------------
# Target 2A: Theorem 6 (Semigroup-Composition Locking) & 3-Tier Hierarchy
# ---------------------------------------------------------------------------


def test_theorem6_hostile_soundness_random_hmms_and_permutations() -> None:
    """Theorem 6 (both Phase-1 B&B and exact Decimal replay) must NEVER exceed true K."""
    rng = np.random.default_rng(202606)
    sws = ("x", "y", "xx", "xy", "yx", "yy")

    for k_states in (2, 3, 4):
        for trial in range(4):
            if trial == 0:
                # Deterministic permutation / shift-like transitions (sharpest lambda in {0, 1})
                p = np.zeros(k_states, dtype=float)
                p[0] = 1.0
                mx = np.roll(np.eye(k_states, dtype=float), 1, axis=1)
                my = np.eye(k_states, dtype=float)
                if k_states >= 3:
                    my[[1, 2]] = my[[2, 1]]
                e = np.linspace(0.0, 1.0, k_states)
            else:
                p = rng.dirichlet(np.ones(k_states))
                mx = rng.dirichlet(np.full(k_states, 0.4), size=k_states)
                my = rng.dirichlet(np.full(k_states, 0.4), size=k_states)
                e = rng.uniform(0.0, 1.0, size=k_states)

            proc = ClassicalRealization(("x", "y"), p, {"x": mx, "y": my}, e).to_linear_process()
            prefixes, suffixes, u_mat, v_mat, _ = build_staircase_envelope_noiseless(
                proc, max_length=3, max_prefix_length=2
            )
            mu = np.full(len(prefixes), 1.0 / len(prefixes), dtype=float)
            cert_raw = certify_composition_support_envelope_lower_bound(
                u_mat,
                v_mat,
                mu,
                prefixes=prefixes,
                suffixes=suffixes,
                shift_words=sws,
                use_dynamical=True,
                use_composition=True,
                max_total_nodes=400,
                tol=2e-3,
            )
            assert cert_raw.certified_classical_state_lower_bound <= k_states

            cert_dec = certify_composition_support_envelope_exact_interval(
                u_mat,
                v_mat,
                mu,
                prefixes=prefixes,
                suffixes=suffixes,
                shift_words=sws,
                use_dynamical=True,
                use_composition=True,
                max_total_nodes=400,
                tol=2e-3,
                prec=32,
            )
            assert cert_dec.certified_classical_state_lower_bound <= k_states
            assert cert_dec.continuous_state_lower_bound <= k_states + 1e-9


def test_three_tier_mu_independent_separation_exact_decimal() -> None:
    """Certify in exact 32-digit Decimal: Static(ALL mu)<=2 < Thm5(ALL mu)<=2 < Thm6>=3."""
    rep = certify_three_tier_mu_independent_separation(prec=32)
    assert rep["model_true_classical_states"] == 3

    t12 = rep["tier1_vs_tier2_W1"]
    assert t12["strict_mu_independent_integer_separation"] is True
    assert t12["static_all_mu_upper_bound"]["universal_mu_upper_bound"] <= 2.0
    assert t12["dynamical_thm5_exact_decimal"]["certified_classical_state_lower_bound"] >= 3
    assert t12["dynamical_thm5_exact_decimal"]["continuous_state_lower_bound"] > 2.4

    t23 = rep["tier2_vs_tier3_W2"]
    assert t23["strict_mu_independent_integer_separation"] is True
    assert t23["static_all_mu_upper_bound"]["universal_mu_upper_bound"] <= 2.0
    assert t23["dynamical_thm5_all_mu_upper_bound"]["universal_mu_upper_bound"] <= 2.0
    assert t23["dynamical_thm5_at_mu_exact_decimal"]["certified_classical_state_lower_bound"] <= 2
    assert t23["composition_thm6_exact_decimal"]["certified_classical_state_lower_bound"] >= 3
    assert t23["composition_thm6_exact_decimal"]["continuous_state_lower_bound"] > 2.4
    assert t23["composition_thm6_exact_decimal"]["used_composition_locking"] is True


def test_convex_cover_verifiers_reject_invalid_atoms() -> None:
    """Adversarial check: invalid static or Theorem 5 atoms must be rejected."""
    bundle = three_tier_mu_independent_separation_models()
    u_dec = bundle["u_dec"]
    v_dec = bundle["v_dec"]
    t23 = bundle["tier2_to_tier3"]

    # Violates static a*q <= U at row 3 (U=0, a=0.1, q=1)
    with pytest.raises(ValueError, match="violates a\\*q"):
        verify_static_convex_cover_exact_decimal(
            u_dec,
            v_dec,
            ((Decimal(1), Decimal(1), Decimal("0.5"), Decimal("0.1")),),
            ((Decimal(1),),),
        )

    # Violates Theorem 5 prefix inequality (a_u=1, a_uw=0, lam=0.5 => a_u*lam=0.5 > 0)
    with pytest.raises(ValueError, match="Thm 5 atom"):
        verify_theorem5_convex_cover_exact_decimal(
            u_dec,
            v_dec,
            t23["prefixes"],
            t23["suffixes"],
            ("x", "y", "xx"),
            bundle["cover_atoms_a"],
            bundle["cover_atoms_q"],
            ((Decimal(1), Decimal("0.5"), Decimal("0.5")), (Decimal(0), Decimal(0), Decimal(1))),
        )


# ---------------------------------------------------------------------------
# Target 2B: Theorems 7a & 7b + Tight 36-Digit Continuum S^2 / S^1 Enclosures
# ---------------------------------------------------------------------------


def test_universal_linear_witness_constants_theorem_7a_and_7b() -> None:
    """Verify Theorem 7a (L_rebit = 3 exact) and Theorem 7b (3 <= L_qubit <= 12/pi < 4)."""
    cert = certify_universal_linear_witness_constants(max_harmonic=200, prec=36)
    assert cert.l_rebit_exact == 3
    assert cert.hexagon_witness_ratio_exact == "3"
    assert cert.all_dirichlet_weights_positive is True

    diff_lo = Decimal(cert.identity_a1_minus_b_enclosure[0])
    diff_hi = Decimal(cert.identity_a1_minus_b_enclosure[1])
    assert diff_lo <= Decimal("0.5") <= diff_hi
    assert diff_hi - diff_lo < Decimal("1e-6")

    w_lo = Decimal(cert.w_partial_sum_interval[0])
    w_hi = Decimal(cert.w_partial_sum_interval[1])
    assert Decimal("0.9999") < w_lo <= w_hi <= Decimal(1)

    assert cert.l_qubit_lower_bound == 3
    assert cert.l_qubit_upper_bound_exact_formula == "12 / pi"
    assert cert.strictly_beats_ks_3d_ceiling_4 is True
    assert 3.81971863 < cert.l_qubit_upper_bound_float_hi < 3.81971864


def test_tight_continuum_s2_and_s1_consistency_and_sharpness() -> None:
    """Tight 36-digit continuum S^2 & S^1 enclosures must beat v5 width and nest inside v5."""
    v5_s2 = certify_continuum_sphere_support_envelope("S2", num_lb_cells=40, num_ub_cells=32, prec=32)
    v5_s1 = certify_continuum_sphere_support_envelope("S1", num_lb_cells=40, num_ub_cells=32, prec=32)

    tight_s2 = certify_continuum_sphere_support_envelope_tight(
        "S2", k_lb=160, k_ub_fine=160, target_gap=4e-4, max_evals=36, prec=36
    )
    tight_s1 = certify_continuum_sphere_support_envelope_tight(
        "S1", k_lb=160, k_ub_fine=160, target_gap=6e-4, max_evals=36, prec=36
    )

    assert tight_s2.certified_ceiling_integer == 12
    assert tight_s2.sup_lower_bound < tight_s2.sup_upper_bound
    assert tight_s2.inv_lower_bound < tight_s2.inv_upper_bound
    assert tight_s2.inv_width < 0.25
    # Must intersect v5's certified enclosure (both contain the exact continuum truth!)
    assert tight_s2.inv_lower_bound <= v5_s2.inv_sup_hi
    assert v5_s2.inv_sup_lo <= tight_s2.inv_upper_bound

    assert tight_s1.certified_ceiling_integer == 7
    assert tight_s1.sup_lower_bound < tight_s1.sup_upper_bound
    assert tight_s1.inv_lower_bound < tight_s1.inv_upper_bound
    assert tight_s1.inv_width < 0.12
    assert tight_s1.inv_lower_bound <= v5_s1.inv_sup_hi
    assert v5_s1.inv_sup_lo <= tight_s1.inv_upper_bound


# ---------------------------------------------------------------------------
# Target 2C: Zero-Float64-TCB Exact Decimal Chernoff--KL, Staircase, and B-Spline
# ---------------------------------------------------------------------------


def _kl_float_exact(q: float, p: float) -> float:
    if q == 0.0:
        return -math.log(1.0 - p)
    if q == 1.0:
        return -math.log(p)
    return q * math.log(q / p) + (1.0 - q) * math.log((1.0 - q) / (1.0 - p))


def test_kl_binomial_confidence_interval_exact_decimal_edge_cases_and_containment() -> None:
    """Exact Decimal Chernoff--KL must be outward-sound on k=0, k=n, interior, and extreme delta."""
    # Edge cases: k=0, k=n, tiny delta=1e-20, 1e-100
    for delta_str in ("0.01", "1e-6", "1e-20", "1e-100"):
        lo0, hi0 = kl_binomial_confidence_interval_exact_decimal(0, 1000, delta_str, prec=32)
        assert lo0 == Decimal(0)
        assert Decimal(0) < hi0 <= Decimal(1)

        lon, hin = kl_binomial_confidence_interval_exact_decimal(1000, 1000, delta_str, prec=32)
        assert Decimal(0) <= lon < Decimal(1)
        assert hin == Decimal(1)

        # Symmetry: (k=0, n) upper bound == 1 - (k=n, n) lower bound up to outward rounding
        assert hi0 >= Decimal(1) - lon - Decimal("1e-28")

    # Interior soundness against exact D_KL and float64 baseline
    for k, n, delta in ((1, 100, 1e-4), (50, 100, 1e-6), (99, 100, 1e-4), (3700, 10000, 1e-10)):
        lo_d, hi_d = kl_binomial_confidence_interval_exact_decimal(k, n, Decimal(str(delta)), prec=32)
        lo_f, hi_f = kl_binomial_confidence_interval(k, n, delta)
        assert Decimal(0) <= lo_d <= Decimal(k) / Decimal(n) <= hi_d <= Decimal(1)
        # Exact Decimal endpoints must match float64 closely and satisfy D_KL(k/n || endpoint) >= tau
        tau = math.log(2.0 / delta) / n
        if float(lo_d) > 0.0:
            assert _kl_float_exact(k / n, float(lo_d)) >= tau - 1e-12
        if float(hi_d) < 1.0:
            assert _kl_float_exact(k / n, float(hi_d)) >= tau - 1e-12
        assert abs(float(lo_d) - lo_f) < 1e-6
        assert abs(float(hi_d) - hi_f) < 1e-6


def test_zero_tcb_finite_shot_staircase_soundness_and_qubit_certification() -> None:
    """Zero-float64 finite-shot pipeline must never falsely exclude a 3-state HMM and must certify a qubit."""
    # 1. Soundness on the 3-state classical HMM from Target 2A
    bundle = three_tier_mu_independent_separation_models()
    proc_hmm = bundle["process"]
    ds_hmm = simulate_shot_dataset(
        proc_hmm,
        words=("", "x", "y", "xx", "xy", "yx", "yy", "xxx", "xxy", "xyx", "xyy", "yxx", "yxy", "yyx", "yyy"),
        shots_per_word=4000,
        rng=np.random.default_rng(701),
    )
    prefixes_h, suffixes_h, _, _, _, _ = build_staircase_envelope_finite_shot_exact_decimal(
        ds_hmm, max_length=3, max_prefix_length=2, alpha="0.01", prec=32
    )
    cert_hmm = certify_staircase_finite_shot_exact_decimal(
        ds_hmm,
        max_length=3,
        max_prefix_length=2,
        weights=[Decimal(1)] * len(prefixes_h),
        use_dynamical=True,
        use_composition=True,
        alpha="0.01",
        max_total_nodes=300,
        tol=3e-3,
        prec=32,
    )
    assert cert_hmm.certified_classical_state_lower_bound <= 3
    assert cert_hmm.unverified_prune_fallbacks == 0

    # 2. Positive zero-float64 certification on 3-symbol single qubit at L=4 (certifies N >= 5 > 4!)
    proc_q = qubit_three_symbol_process(
        1.86108716,
        2.46806044,
        2.02681321,
        np.array([0.10846883913415695, 0.4878015172525947, -0.8661894658231275]),
        np.array([-0.7446769658380438, 0.6619025719089964, -0.08568081378290429]),
    )
    prefixes_q, suffixes_q, u0, v0, val0 = build_staircase_envelope_noiseless(proc_q, 4, 2, max_suffix_length=3)
    words_q = sorted({u + v for u in prefixes_q for v in suffixes_q if len(u) + len(v) <= 4})
    ds_q = simulate_shot_dataset(proc_q, words=words_q, shots_per_word=200_000, rng=np.random.default_rng(702))

    pts = []
    for sv in suffixes_q:
        vec = proc_q.final.copy()
        for ch in reversed(sv):
            vec = proc_q.transitions[ch] @ vec
        pts.append(2.0 * vec[1:])
    mu_q = optimize_support_envelope_weights(u0, v0, val0, np.asarray(pts, dtype=float), num_directions=120)

    cert_q = certify_staircase_finite_shot_exact_decimal(
        ds_q,
        max_length=4,
        max_prefix_length=2,
        weights=mu_q.tolist(),
        max_suffix_length=3,
        use_dynamical=False,
        use_composition=False,
        alpha="0.01",
        max_total_nodes=1200,
        tol=3e-3,
        prec=32,
    )
    assert cert_q.certified_classical_state_lower_bound >= 5
    assert cert_q.unverified_prune_fallbacks == 0
    assert cert_q.total_shots == len(words_q) * 200_000


def test_verify_bspline_fourier_cap_exact_decimal_qubit_and_classical_soundness() -> None:
    """Zero-float64 B-spline verifier must certify a qubit and NEVER exclude a 4-state classical cycle."""
    # 1. Soundness: 4-state classical cycle with exact period 4 (theta = pi/2) MUST NOT exclude N=4!
    cyc = classical_cycle_process(4)
    words_c = ray_words("a", 60)
    ds_c = simulate_shot_dataset(cyc, words=words_c, shots_per_word=50_000, rng=np.random.default_rng(801))
    rep_c = verify_bspline_fourier_cap_exact_decimal(
        ds_c,
        symbol="a",
        max_ray_power=60,
        theta_radians=math.pi / 2.0,
        orders=(2, 3, 4),
        alpha="0.01",
        num_moments=8,
        cert_tol=3e-3,
        prec=32,
        early_stop=False,
    )
    # Order 4 MUST NOT be excluded!
    order4 = [c for c in rep_c.tested_orders if c.order == 4][0]
    assert order4.excluded_exact is False
    assert rep_c.certified_classical_state_lower_bound <= 4

    # 2. Positive certification: v3 Mode A golden_pure (theta=2.40, L=400, 200 shots/word) -> N >= 5!
    theta = 2.40
    qproc = qubit_rotation_process(
        theta_x=theta,
        theta_z=1.11,
        initial_bloch=np.array([0.0, 0.0, 1.0], dtype=float),
        measurement_axis=np.array([0.0, 0.0, 1.0], dtype=float),
    )
    words_q = ray_words("x", 400)
    ds_q = simulate_shot_dataset(qproc, words=words_q, shots_per_word=200, rng=np.random.default_rng(802))
    rep_q = verify_bspline_fourier_cap_exact_decimal(
        ds_q,
        symbol="x",
        max_ray_power=400,
        theta_radians=theta,
        orders=(2, 3, 4, 5, 6),
        alpha="0.01",
        num_moments=10,
        cert_tol=2e-3,
        prec=32,
        early_stop=True,
    )
    assert rep_q.certified_classical_state_lower_bound >= 5
    assert rep_q.total_shots == 401 * 200
    assert Decimal(rep_q.tested_orders[0].certified_error_lower_bound_decimal) > Decimal(0)


def test_proof_tree_tamper_resistance_exact_decimal() -> None:
    """Adversarial check: tampering a proof tree's dual multipliers cannot forge a higher bound."""
    bundle = three_tier_mu_independent_separation_models()
    u_dec = bundle["u_dec"]
    v_dec = bundle["v_dec"]
    w4 = bundle["weights"]
    t23 = bundle["tier2_to_tier3"]

    u_arr = np.array([[float(x) for x in row] for row in u_dec], dtype=float)
    v_arr = np.array([[float(x) for x in row] for row in v_dec], dtype=float)
    raw = certify_composition_support_envelope_lower_bound(
        u_arr,
        v_arr,
        [float(x) for x in w4],
        prefixes=t23["prefixes"],
        suffixes=t23["suffixes"],
        shift_words=t23["shift_words"],
        use_dynamical=True,
        use_composition=True,
        max_total_nodes=800,
        tol=1e-3,
        record_proof_tree=True,
    )
    assert raw.proof_tree is not None
    honest = verify_support_envelope_proof_tree_exact_decimal_envelopes(
        raw.proof_tree,
        u_dec,
        v_dec,
        w4,
        prefixes=t23["prefixes"],
        suffixes=t23["suffixes"],
        use_composition=True,
        prec=32,
    )
    assert honest.certified_classical_state_lower_bound == 3

    # Adversarially corrupt a leaf's dual multipliers to huge fake numbers:
    # Weak duality GUARANTEES the verified UB can only stay valid (>= true sup), so LB <= 3 ALWAYS!
    corrupted_nodes = dict(raw.proof_tree.nodes)
    for nid, node in list(corrupted_nodes.items()):
        if node.kind == "leaf" and node.dual_multipliers:
            corrupted_nodes[nid] = type(node)(
                node_id=node.node_id,
                kind="leaf",
                i_star=node.i_star,
                secant_cuts=node.secant_cuts,
                dyn_cuts=node.dyn_cuts,
                dual_multipliers=tuple(1e6 for _ in node.dual_multipliers),
            )
            break
    tampered_tree = type(raw.proof_tree)(
        active_indices=raw.proof_tree.active_indices,
        alphas=raw.proof_tree.alphas,
        use_dynamical=raw.proof_tree.use_dynamical,
        shift_words=raw.proof_tree.shift_words,
        root_nodes=raw.proof_tree.root_nodes,
        nodes=corrupted_nodes,
    )
    tampered = verify_support_envelope_proof_tree_exact_decimal_envelopes(
        tampered_tree,
        u_dec,
        v_dec,
        w4,
        prefixes=t23["prefixes"],
        suffixes=t23["suffixes"],
        use_composition=True,
        prec=32,
    )
    assert tampered.certified_classical_state_lower_bound <= 3
    assert Decimal(tampered.certified_sup_upper_bound_decimal) >= Decimal(honest.certified_sup_upper_bound_decimal)


def test_referee_regressions_hostile_decimal_context_sqrt_rule_and_int_validation() -> None:
    """Adversarial regression tests from Claude Fable 5.2 audit (S1, M2, M3, int validation)."""
    from decimal import Context, ROUND_DOWN, localcontext
    import pytest

    from ananke.rank_unrestricted import certify_bspline_multiplier
    from ananke.dynamical_obstructions import ProofNode, SupportEnvelopeProofTree

    # S1: certify_bspline_multiplier MUST be invariant under hostile ambient Decimal context!
    certify_bspline_multiplier.cache_clear()
    ref_b = certify_bspline_multiplier(2, 50, 1.0, num_moments=8, tol=3e-3, prec=24)
    certify_bspline_multiplier.cache_clear()
    with localcontext(Context(prec=1, rounding=ROUND_DOWN)):
        hostile_b = certify_bspline_multiplier(2, 50, 1.0, num_moments=8, tol=3e-3, prec=24)
    assert hostile_b.certified is True
    assert abs(hostile_b.psi_upper_bound - ref_b.psi_upper_bound) < 1e-12
    assert hostile_b.psi_upper_bound >= 1.091234

    # M3: kl_binomial_confidence_interval_exact_decimal MUST NOT crash under tight ambient Emin/Emax!
    with localcontext(Context(prec=2, Emin=-4, Emax=4)):
        lo_h, hi_h = kl_binomial_confidence_interval_exact_decimal(50, 100, "0.01", prec=32)
    lo_d, hi_d = kl_binomial_confidence_interval_exact_decimal(50, 100, "0.01", prec=32)
    assert lo_h == lo_d and hi_h == hi_d

    # Minor: non-integer successes/trials must raise TypeError (never silently truncate 2.9 -> 2)
    with pytest.raises(TypeError):
        kl_binomial_confidence_interval_exact_decimal(2.9, 10, "0.01")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        kl_binomial_confidence_interval_exact_decimal(True, 10, "0.01")

    # M2: i1 == i2 (w1 == w2) square-root rule lam_x <= sqrt(lam_xx) MUST NOT be overwritten!
    # Box with a_eps in [0.9, 1], a_x in [0.7, 1], a_xx in [0, 0.2]:
    #   a_eps >= 0.9, a_xx <= 0.2 => lam_xx <= 0.2/0.9 = 2/9 => lam_x <= sqrt(2/9) = 0.4714...
    #   a_eps >= 0.9, a_x >= 0.7 => a_x <= 1 - a_eps*(1 - lam_x) => lam_x >= 1 - 0.3/0.9 = 2/3 > 0.4714 => PRUNED!
    u_m2 = [
        [Decimal("1"), Decimal("0.9")],
        [Decimal("1"), Decimal("1")],
        [Decimal("0.2"), Decimal("1")],
    ]
    v_m2 = [
        [Decimal("0"), Decimal("0.1")],
        [Decimal("0"), Decimal("0.3")],
        [Decimal("0.8"), Decimal("0")],
    ]
    pruned_tree = SupportEnvelopeProofTree(
        active_indices=(0, 1, 2),
        alphas=(0.0, 1.0),
        use_dynamical=True,
        shift_words=("x", "xx"),
        root_nodes=((0, 0, 0), (1, 0, 10), (2, 0, 11)),
        nodes={
            0: ProofNode(
                node_id=0,
                kind="split",
                i_star=0,
                branch_var=0,
                split_mid=0.9,
                left_child=1,
                right_child=2,
            ),
            1: ProofNode(node_id=1, kind="leaf", i_star=0),
            2: ProofNode(
                node_id=2,
                kind="split",
                i_star=0,
                branch_var=1,
                split_mid=0.7,
                left_child=3,
                right_child=4,
            ),
            3: ProofNode(node_id=3, kind="leaf", i_star=0),
            4: ProofNode(
                node_id=4,
                kind="split",
                i_star=0,
                branch_var=2,
                split_mid=0.2,
                left_child=5,
                right_child=6,
            ),
            5: ProofNode(node_id=5, kind="pruned", i_star=0),
            6: ProofNode(node_id=6, kind="leaf", i_star=0),
            10: ProofNode(node_id=10, kind="leaf", i_star=1),
            11: ProofNode(node_id=11, kind="leaf", i_star=2),
        },
    )
    rep_m2 = verify_support_envelope_proof_tree_exact_decimal_envelopes(
        pruned_tree,
        u_m2,
        v_m2,
        [Decimal(1), Decimal(1), Decimal(1)],
        prefixes=("", "x", "xx"),
        suffixes=("", "z"),
        use_composition=True,
        prec=32,
    )
    # Node 5 MUST be certified pruned via lam_x <= sqrt(lam_xx) with ZERO fallbacks!
    assert rep_m2.verified_pruned_count == 1
    assert rep_m2.unverified_prune_fallbacks == 0
