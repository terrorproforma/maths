"""Comprehensive unit, soundness, tamper-resistance, and hostile Decimal context tests for ANANKE v7."""

from __future__ import annotations

from decimal import Context, Decimal, ROUND_DOWN, localcontext
from fractions import Fraction

import numpy as np
import pytest

from ananke import (
    ClassicalRealization,
    Theorem8ProofNode,
    Theorem8ProofTree,
    audit_s2_linear_witness_lower_bounds,
    build_staircase_envelope_noiseless,
    build_theorem8_proof_tree_phase1,
    certify_direct_spherical_qubit_linear_witness_upper_bound,
    certify_half_mass_barrier_breakthrough,
    certify_theorem8_tv_overlap_exact_decimal,
    compute_shift_tv_lower_bounds_exact_decimal,
    fuzz_test_theorem8_classical_hmms,
    kl_binomial_confidence_interval_exact_decimal,
    verify_linear_witness_ratio_exact_fraction,
    verify_theorem6_convex_cover_exact_decimal,
    verify_theorem8_proof_tree_exact_decimal,
)


# ---------------------------------------------------------------------------
# Target 2B: Theorem 7c (Direct 3D Spherical Upper Bound on L_qubit < 3.75 < 12/pi)
# ---------------------------------------------------------------------------


def test_theorem_7c_direct_spherical_upper_bound_and_hostile_decimal_contexts() -> None:
    """Theorem 7c must certify L_qubit < 3.75 < 12/pi identically under hostile ambient Decimal contexts."""
    ref = certify_direct_spherical_qubit_linear_witness_upper_bound(max_harmonic=251, prec=36)
    assert ref.strictly_beats_v6_12_over_pi is True
    ub_dec = Decimal(ref.l_qubit_upper_bound_decimal)
    v6_lo = Decimal(ref.v6_twelve_over_pi_lower_decimal)
    assert ub_dec < Decimal("3.75")
    assert ub_dec < v6_lo
    assert Decimal(ref.min_F1_prime_on_0_01_lower_decimal) > Decimal(0)
    assert Decimal(ref.min_F1_on_01_1_lower_decimal) > Decimal(0)
    assert Decimal(ref.value_tail_upper_decimal) < Decimal("1e-3")

    # Hostile ambient Decimal contexts (Fable 5.2 audit standard!)
    with localcontext(Context(prec=1, rounding=ROUND_DOWN)):
        h1 = certify_direct_spherical_qubit_linear_witness_upper_bound(max_harmonic=251, prec=36)
    with localcontext(Context(prec=2, Emin=-4, Emax=4)):
        h2 = certify_direct_spherical_qubit_linear_witness_upper_bound(max_harmonic=251, prec=36)
    assert h1.l_qubit_upper_bound_decimal == ref.l_qubit_upper_bound_decimal
    assert h2.l_qubit_upper_bound_decimal == ref.l_qubit_upper_bound_decimal
    assert h1.M1_upper_decimal == ref.M1_upper_decimal
    assert h2.M2_upper_decimal == ref.M2_upper_decimal


def test_theorem_7c_strict_int_validation() -> None:
    """Reject booleans and floats in integer parameters."""
    with pytest.raises(TypeError):
        certify_direct_spherical_qubit_linear_witness_upper_bound(max_harmonic=True)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        certify_direct_spherical_qubit_linear_witness_upper_bound(prec=36.0)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        certify_direct_spherical_qubit_linear_witness_upper_bound(max_harmonic=200)  # even harmonic


def test_exact_fraction_linear_witness_verifier_and_s2_audit() -> None:
    """Exact Fraction verifier confirms regular hexagon = 3; S^2 audit checks geometries."""
    # Exact 6x6 hexagon table H_{ij} = (1 + cos(pi*(i-j)/3)) / 2 in {1, 3/4, 1/4, 0}
    cos_hex = [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)]
    h_hex = [[(Fraction(1) + cos_hex[(i - j) % 6]) / 2 for j in range(6)] for i in range(6)]
    w_row0 = [Fraction(0), Fraction(1), Fraction(-1), Fraction(-3), Fraction(-1), Fraction(1)]
    w_hex = [[w_row0[(i - j) % 6] for j in range(6)] for i in range(6)]
    rep = verify_linear_witness_ratio_exact_fraction(h_hex, w_hex)
    assert rep["ratio_exact"] == "3"
    assert rep["strictly_exceeds_3"] is False

    audit = audit_s2_linear_witness_lower_bounds(seed=202607, max_iters=220)
    assert audit["geometries_audited"] >= 10
    assert audit["max_exact_ratio_observed"] >= 2.9999
    assert audit["any_witness_exceeding_3"] is False
    by_name = {entry["name"]: entry for entry in audit["entries"]}
    assert by_name["cube_8x8"]["converged"] is True
    assert abs(by_name["cube_8x8"]["exact_ratio"] - 2.0) < 1e-4
    assert by_name["cuboctahedron_12x12"]["converged"] is True
    assert abs(by_name["cuboctahedron_12x12"]["exact_ratio"] - 3.0) < 1e-4


# ---------------------------------------------------------------------------
# Target 2A: Theorem 8 (Multi-State TV-Overlap Coupling & Half-Mass Barrier)
# ---------------------------------------------------------------------------


def test_theorem8_exact_rational_hmm_fuzzing_1000_plus_models() -> None:
    """Hostile exact-rational fuzzing across 1,200 random classical HMMs: 0 violations allowed."""
    fz = fuzz_test_theorem8_classical_hmms(num_hmms=1200, seed=20260708)
    assert fz["num_hmms_tested"] == 1200
    assert fz["tv_overlap_violations"] == 0
    assert fz["ratio_false_exclusions"] == 0
    assert fz["all_exact_rational_checks_passed"] is True


def test_theorem8_half_mass_barrier_breakthrough_and_hostile_contexts() -> None:
    """Theorem 8 must provably break Static/Thm5/Thm6 <= 2 across ALL mu on 4 models,
    including fixed-(mu, eta) Shift-TV lift on Model 1, invariant under hostile Decimal contexts.
    """
    rep = certify_half_mass_barrier_breakthrough(prec=32)

    m1 = rep["model1_masked_6state_shift_tv_separation"]
    assert m1["static_thm2_thm5_thm6_all_mu_upper_bound"]["universal_mu_upper_bound"] <= 2.0
    assert m1["theorem8_without_shift_tv"]["certified_classical_state_lower_bound"] <= 2
    assert m1["theorem8_with_shift_tv"]["certified_classical_state_lower_bound"] >= 3
    assert m1["breaks_half_mass_barrier"] is True
    assert m1["shift_tv_beats_static_tv_at_fixed_mu_eta"] is True
    assert m1["theorem8_with_shift_tv"]["unverified_prune_fallbacks"] == 0

    m2 = rep["model2_4state_cyclic_half_mass"]
    assert m2["static_thm2_thm5_thm6_all_mu_upper_bound"]["universal_mu_upper_bound"] <= 2.0
    assert m2["theorem8_exact_decimal"]["certified_classical_state_lower_bound"] >= 3
    assert m2["theorem8_exact_decimal"]["continuous_state_lower_bound"] > 2.2
    assert m2["breaks_half_mass_barrier"] is True

    m3 = rep["model3_6state_cyclic_half_mass"]
    assert m3["static_thm2_thm5_thm6_all_mu_upper_bound"]["universal_mu_upper_bound"] <= 2.0
    assert m3["theorem8_exact_decimal"]["certified_classical_state_lower_bound"] >= 3
    assert m3["theorem8_exact_decimal"]["continuous_state_lower_bound"] > 2.7
    assert m3["breaks_half_mass_barrier"] is True

    m4 = rep["model4_50pct_depolarized_rebit_8gon"]
    assert m4["hankel_rank"] == 3
    assert m4["static_thm2_thm5_thm6_all_mu_upper_bound"]["universal_mu_upper_bound"] <= 2.0
    assert m4["theorem8_exact_decimal"]["certified_classical_state_lower_bound"] >= 3
    assert m4["breaks_half_mass_barrier"] is True

    # Hostile ambient Decimal contexts on Theorem 8 exact Decimal verifier & Theorem 6 cover verifier!
    q14, q34 = Decimal("0.25"), Decimal("0.75")
    u4 = [[q34 if (i + j) % 4 == 0 else q14 for j in range(4)] for i in range(4)]
    v4 = [[q14 if (i + j) % 4 == 0 else q34 for j in range(4)] for i in range(4)]
    prefs4 = ("", "x", "xx", "xxx")
    edges4 = [(i, j, Decimal("0.082")) for i in range(4) for j in range(i + 1, 4)]

    u4_f = np.array([[float(x) for x in r] for r in u4], dtype=float)
    v4_f = np.array([[float(x) for x in r] for r in v4], dtype=float)
    tree4 = build_theorem8_proof_tree_phase1(u4_f, v4_f, [1.0] * 4, edges4, shift_words=("x",), max_total_nodes=800)

    ref_t8 = verify_theorem8_proof_tree_exact_decimal(tree4, u4, v4, [Decimal(1)] * 4, prefixes=prefs4, prec=32)
    with localcontext(Context(prec=1, rounding=ROUND_DOWN)):
        h1_t8 = verify_theorem8_proof_tree_exact_decimal(tree4, u4, v4, [Decimal(1)] * 4, prefixes=prefs4, prec=32)
        h1_tv = compute_shift_tv_lower_bounds_exact_decimal(u4, v4, prefixes=prefs4, shift_words=("x",), prec=32)
        h1_c6 = verify_theorem6_convex_cover_exact_decimal(
            u4, v4, prefs4, prefs4, ("x", "xx"),
            ((Decimal("0.5"),) * 4,), ((Decimal("0.5"),) * 4,), ((Decimal(0), Decimal(0)),), prec=32,
        )
    with localcontext(Context(prec=2, Emin=-4, Emax=4)):
        h2_t8 = verify_theorem8_proof_tree_exact_decimal(tree4, u4, v4, [Decimal(1)] * 4, prefixes=prefs4, prec=32)
        h2_tv = compute_shift_tv_lower_bounds_exact_decimal(u4, v4, prefixes=prefs4, shift_words=("x",), prec=32)
        h2_c6 = verify_theorem6_convex_cover_exact_decimal(
            u4, v4, prefs4, prefs4, ("x", "xx"),
            ((Decimal("0.5"),) * 4,), ((Decimal("0.5"),) * 4,), ((Decimal(0), Decimal(0)),), prec=32,
        )
    assert ref_t8.continuous_state_lower_bound_decimal == h1_t8.continuous_state_lower_bound_decimal
    assert ref_t8.continuous_state_lower_bound_decimal == h2_t8.continuous_state_lower_bound_decimal
    assert h1_tv == h2_tv
    assert h1_c6.universal_mu_upper_bound_decimal == h2_c6.universal_mu_upper_bound_decimal == "2"


def test_theorem8_tamper_resistance_and_soundness_on_random_hmms() -> None:
    """Adversarially tampering edge slopes or dual multipliers in a Theorem 8 proof tree
    must NEVER forge a higher bound, and Theorem 8 must never exceed true K on random HMMs.
    """
    q14, q34 = Decimal("0.25"), Decimal("0.75")
    u4 = [[q34 if (i + j) % 4 == 0 else q14 for j in range(4)] for i in range(4)]
    v4 = [[q14 if (i + j) % 4 == 0 else q34 for j in range(4)] for i in range(4)]
    prefs4 = ("", "x", "xx", "xxx")
    edges4 = [(i, j, Decimal("0.082")) for i in range(4) for j in range(i + 1, 4)]
    u4_f = np.array([[float(x) for x in r] for r in u4], dtype=float)
    v4_f = np.array([[float(x) for x in r] for r in v4], dtype=float)
    tree4 = build_theorem8_proof_tree_phase1(u4_f, v4_f, [1.0] * 4, edges4, shift_words=("x",), max_total_nodes=800)

    honest = verify_theorem8_proof_tree_exact_decimal(tree4, u4, v4, [Decimal(1)] * 4, prefixes=prefs4, prec=32)
    assert honest.certified_classical_state_lower_bound == 3

    # Corrupt edge_slopes to wild adversarial values (-50, +99) and dual_multipliers to 1e5!
    bad_nodes = dict(tree4.nodes)
    for nid, node in list(bad_nodes.items()):
        if node.kind == "leaf":
            bad_nodes[nid] = Theorem8ProofNode(
                node_id=node.node_id,
                kind="leaf",
                secant_cuts=node.secant_cuts,
                dual_multipliers=tuple(1e5 for _ in node.dual_multipliers),
                edge_slopes=tuple((-50.0, 99.0) for _ in node.edge_slopes),
            )
            break
    tampered_tree = Theorem8ProofTree(
        active_indices=tree4.active_indices,
        eta_edges=tree4.eta_edges,
        shift_words=tree4.shift_words,
        root_node_id=tree4.root_node_id,
        nodes=bad_nodes,
    )
    tampered = verify_theorem8_proof_tree_exact_decimal(tampered_tree, u4, v4, [Decimal(1)] * 4, prefixes=prefs4, prec=32)
    assert Decimal(tampered.denominator_upper_bound_decimal) >= Decimal(honest.denominator_upper_bound_decimal)
    assert tampered.certified_classical_state_lower_bound <= honest.certified_classical_state_lower_bound

    # End-to-end exact Decimal B&B soundness on random 2-state and 3-state classical HMMs
    rng = np.random.default_rng(20260799)
    for k_states in (2, 3):
        for _ in range(3):
            p = rng.dirichlet(np.ones(k_states))
            mx = rng.dirichlet(np.full(k_states, 0.5), size=k_states)
            my = rng.dirichlet(np.full(k_states, 0.5), size=k_states)
            e = rng.uniform(0.0, 1.0, size=k_states)
            proc = ClassicalRealization(("x", "y"), p, {"x": mx, "y": my}, e).to_linear_process()
            prefs, suffs, u_m, v_m, _ = build_staircase_envelope_noiseless(proc, max_length=3, max_prefix_length=2)
            m = len(prefs)
            edges = [(i, j, Decimal("0.04")) for i in range(m) for j in range(i + 1, m)]
            cert = certify_theorem8_tv_overlap_exact_decimal(
                u_m, v_m, [Decimal(1)] * m, edges, prefixes=prefs, shift_words=("x", "y"), max_total_nodes=300, prec=32
            )
            assert cert.certified_classical_state_lower_bound <= k_states


def test_theorem6_convex_cover_rejects_composition_violation() -> None:
    """Theorem 6 convex-cover verifier must reject atoms violating lam_{w1}*lam_{w2} <= lam_{w1 w2}."""
    u_dec = [[Decimal(1)], [Decimal(1)], [Decimal("0.5")], [Decimal(0)]]
    v_dec = [[Decimal(0)], [Decimal(0)], [Decimal("0.5")], [Decimal(1)]]
    prefs = ("", "x", "y", "yxx")
    suffs = ("",)
    sws = ("x", "y", "xx")
    atoms_a = ((Decimal(1), Decimal(1), Decimal("0.5"), Decimal(0)), (Decimal(0), Decimal(0), Decimal("0.5"), Decimal(1)))
    atoms_q = ((Decimal(1),), (Decimal(0),))
    # Atom 0 has lam_x = 1, lam_xx = 0 -> satisfies Thm 5 on W2, VIOLATES Thm 6 (1*1 <= 0)!
    atoms_lam = ((Decimal(1), Decimal("0.5"), Decimal(0)), (Decimal(0), Decimal(0), Decimal(1)))
    with pytest.raises(ValueError, match="Thm 6 atom"):
        verify_theorem6_convex_cover_exact_decimal(u_dec, v_dec, prefs, suffs, sws, atoms_a, atoms_q, atoms_lam, prec=32)


def test_accelerated_kl_exact_decimal_hostile_contexts() -> None:
    """Newton-accelerated exact-verified Decimal Chernoff-KL must be bit-for-bit invariant under
    both hostile ambient Decimal contexts (including interior k/n and extreme delta = 1e-100)."""
    cases = [
        (0, 10_000, Decimal("1e-100")),
        (10_000, 10_000, Decimal("1e-100")),
        (1, 10_000, Decimal("1e-20")),
        (5_000, 10_000, Decimal("1e-100")),
        (2_500_000, 5_000_000, Decimal("1e-6")),
    ]
    for k, n, delta in cases:
        ref = kl_binomial_confidence_interval_exact_decimal(k, n, delta, prec=32)
        with localcontext(Context(prec=1, rounding=ROUND_DOWN)):
            h1 = kl_binomial_confidence_interval_exact_decimal(k, n, delta, prec=32)
        with localcontext(Context(prec=2, Emin=-4, Emax=4)):
            h2 = kl_binomial_confidence_interval_exact_decimal(k, n, delta, prec=32)
        assert ref == h1 == h2
        assert Decimal(0) <= ref[0] <= Decimal(k) / Decimal(n) <= ref[1] <= Decimal(1)


def test_theorem8_verifier_rejects_malformed_inputs() -> None:
    """Theorem 8 exact Decimal verifier must reject cycles, omitted weights, duplicate indices, and invalid edges."""
    q14, q34 = Decimal("0.25"), Decimal("0.75")
    u = [[q34, q14], [q14, q34]]
    v = [[q14, q34], [q34, q14]]

    # Cycle in proof tree
    cyc_nodes = {
        0: Theorem8ProofNode(node_id=0, kind="split", branch_var=0, split_mid=0.5, left_child=0, right_child=1),
        1: Theorem8ProofNode(node_id=1, kind="leaf"),
    }
    cyc_tree = Theorem8ProofTree(active_indices=(0, 1), eta_edges=((0, 1, "0.1"),), shift_words=(), root_node_id=0, nodes=cyc_nodes)
    with pytest.raises(ValueError, match="cycle"):
        verify_theorem8_proof_tree_exact_decimal(cyc_tree, u, v, [Decimal(1), Decimal(1)], prec=32)

    # Omitted positive weight row
    leaf_only = {0: Theorem8ProofNode(node_id=0, kind="leaf")}
    omit_tree = Theorem8ProofTree(active_indices=(0,), eta_edges=(), shift_words=(), root_node_id=0, nodes=leaf_only)
    with pytest.raises(ValueError, match="omitted strictly positive weight"):
        verify_theorem8_proof_tree_exact_decimal(omit_tree, u, v, [Decimal(1), Decimal(1)], prec=32)

    # Duplicate active indices
    dup_tree = Theorem8ProofTree(active_indices=(0, 0), eta_edges=(), shift_words=(), root_node_id=0, nodes=leaf_only)
    with pytest.raises(ValueError, match="duplicates"):
        verify_theorem8_proof_tree_exact_decimal(dup_tree, u, v, [Decimal(1), Decimal(0)], prec=32)

    # Non-positive edge multiplier eta
    bad_eta_tree = Theorem8ProofTree(active_indices=(0, 1), eta_edges=((0, 1, "-0.1"),), shift_words=(), root_node_id=0, nodes=leaf_only)
    with pytest.raises(ValueError, match="strictly positive"):
        verify_theorem8_proof_tree_exact_decimal(bad_eta_tree, u, v, [Decimal(1), Decimal(1)], prec=32)

    # Invalid V = -1 in an inactive (zero-weight) shift row must be rejected (Fable 5.2 Minor 11)
    u3 = [[q34, q14], [q14, q34], [q34, None]]
    v3_bad = [[q14, q34], [q34, q14], [Decimal(-1), None]]
    with pytest.raises(ValueError, match="must lie in"):
        compute_shift_tv_lower_bounds_exact_decimal(u3, v3_bad, prefixes=("", "x", "xx"), shift_words=("x",), prec=32)
