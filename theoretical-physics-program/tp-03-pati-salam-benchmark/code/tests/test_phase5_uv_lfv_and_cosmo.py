import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))

from verify_phase3_ew_matching import standard_unitary_3x3  # noqa: E402
from verify_phase4_ew_closure import ETA_B_OBS, ETA_B_SIGMA, GF_GEV_M2  # noqa: E402
from verify_phase5_uv_lfv_and_cosmo import (  # noqa: E402
    ALPHA_EM_0,
    HBAR_GEV_S,
    LFV_BOUNDS,
    _G_gamma_IP,
    _cho_misiak_F7_F8_LR,
    _deltaL1_scattering_ratios_tabulated,
    build_phase5_results,
    compute_b_to_s_gamma_LR,
    compute_leptoquark_and_lfv_observables,
    kl_mue_mixing_sq,
    run_machacek_vaughn_coupled_uv_rge,
)


class Phase5UVLFVCosmoTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = build_phase5_results()
        cls.checks = cls.result["checks"]
        cls.t3a = cls.result["target_3a_uv_rge_and_188d_cw"]
        cls.t3b = cls.result["target_3b_leptoquark_and_1loop_lfv_dipoles"]
        cls.t3c = cls.result["target_3c_quantum_leptogenesis_bbn_dm"]

    def test_all_phase5_master_checks_pass(self):
        failed = [k for k, v in self.checks.items() if not v]
        self.assertEqual(failed, [], f"Failed Phase 5 checks: {failed}")
        self.assertTrue(self.result["all_pass"])

    def test_t3a_projected_10q_closure_nonclosure_and_fR1p3_counterexample(self):
        # FATAL #1 regression: Delta_R 5-inv subsector closes (<2e-13), while directional g_{2L}^2 g_{2R}^2
        # bidoublet invariants exit the 10-quartic basis (0.75 vs 2.25; +-1.5 mixed).
        mv = self.t3a["projected_10q_group_theory_verification"]
        self.assertLess(mv["casimirs"]["casimir_max_err"], 1.0e-12)
        self.assertEqual(mv["casimirs"]["Phi1"]["real_dof"], 8)
        self.assertEqual(mv["casimirs"]["Phi15"]["real_dof"], 120)
        self.assertEqual(mv["casimirs"]["DeltaR"]["real_dof"], 60)
        self.assertAlmostEqual(mv["casimirs"]["DeltaR"]["C2_4"], 4.5, places=12)
        self.assertAlmostEqual(mv["casimirs"]["DeltaR"]["C2_2R"], 2.0, places=12)
        self.assertAlmostEqual(mv["casimirs"]["Phi15"]["C2_4"], 4.0, places=12)

        comb = mv["combinatorial_self_coeffs"]
        self.assertAlmostEqual(comb["beta_lam1_lam1sq"], 32.0, places=12)
        self.assertAlmostEqual(comb["beta_lam15_lam15sq"], 256.0, places=12)
        self.assertAlmostEqual(comb["beta_lamD_lamDsq"], 136.0, places=12)
        self.assertAlmostEqual(comb["beta_lamD_lamD_kap4"], -36.0, places=12)
        self.assertAlmostEqual(comb["beta_lamD_lamD_kapR"], -16.0, places=12)
        self.assertAlmostEqual(comb["beta_kap4_lamD_kap4"], 24.0, places=12)
        self.assertAlmostEqual(comb["beta_kapR_lamD_kapR"], 24.0, places=12)

        self.assertLess(mv["euler_theorem_max_err"], 1.0e-12)
        self.assertLess(mv["scalar_5inv_closure_max_err"], 1.0e-11)
        self.assertLess(mv["gauge_5inv_closure_max_err"], 1.0e-12)
        self.assertLess(mv["highest_weight_gauge_trace_err"], 1.0e-12)
        self.assertLess(mv["fR4_5inv_closure_max_err"], 1.0e-12)
        self.assertLess(mv["A_terms_verified"]["max_casimir_vs_direct_err"], 1.0e-12)

        # Explicit directional bidoublet non-closure check (Codex FATAL #1)
        nc = mv["bidoublet_non_closure_diagnostic"]
        self.assertAlmostEqual(nc["Phi1_rank1_diag01_g2L2_g2R2"], 0.75, places=12)
        self.assertAlmostEqual(nc["Phi1_rank2_I_over_sqrt2_g2L2_g2R2"], 2.25, places=12)
        self.assertAlmostEqual(nc["mixed_Phi1_Phi15_diag_g2L2_g2R2"], 1.5, places=12)
        self.assertAlmostEqual(nc["mixed_Phi1_Phi15_offdiag_g2L2_g2R2"], -1.5, places=12)
        self.assertTrue(nc["exits_10_quartic_basis"])

        # f_R = 0 benchmark vs Codex's f_R = 1.3 counterexample at v_R = 1.10e12 GeV (FATAL #1)
        bench = self.t3a["projected_10q_fR0_zero_quartic_gauge_benchmark"]
        self.assertTrue(bench["fR0_benchmark_above_central_vR_max"])
        self.assertTrue(bench["minus2sigma_window_above_fR0_benchmark"])
        self.assertGreater(bench["vR_Pl_min_fR0_zero_quartic_benchmark_GeV"], 5.0e11)
        self.assertLess(bench["vR_Pl_min_fR0_zero_quartic_benchmark_GeV"], 5.0e12)

        ce = bench["non_universality_counterexample_fR_1p3_at_1p10e12"]
        self.assertAlmostEqual(ce["v_R_GeV"], 1.10e12, delta=1.0)
        self.assertTrue(ce["solver_success"])
        self.assertTrue(ce["reached_M_Pl_below_4pi"])
        self.assertAlmostEqual(ce["max_abs_quartic_at_M_Pl"], 2.0414, delta=0.05)

        for name in ("BM-LOW", "BM-GUT"):
            bm = self.t3a["benchmarks"][name]
            self.assertFalse(bm["projected_10q_rge_phase4_benchmark"]["projected_10q_below_4pi_to_target"])
            self.assertFalse(bm["projected_10q_rge_fR0_zero_quartic_benchmark"]["projected_10q_below_4pi_to_target"])

        # Round-2 regression: starting ALREADY above 4*pi (e.g. lam1_0 = 13.0) MUST return below_4pi = False!
        rge_over = run_machacek_vaughn_coupled_uv_rge(
            1.0e14, 0.55, 0.55, 0.55, 0.45, 0.01, 0.01, 0.0,
            13.0, 0.01, 0.01, 0.01, 0.01, 0.03, 0.006, 0.0045,
        )
        self.assertFalse(rge_over["projected_10q_below_4pi_to_target"])
        self.assertFalse(rge_over["reached_mu_target"])
        self.assertAlmostEqual(rge_over["perturbativity_cutoff_4pi_GeV"], 1.0e14, places=2)
        self.assertGreaterEqual(rge_over["max_abs_quartic_at_end"], 4.0 * math.pi)

    def test_t3a_BM_LR_small_quartic_witness_r0_safe(self):
        # FATAL #2 regression: BM-LR (-2sigma) small-quartic witness MUST satisfy V_r0_min > V_vac across ALL 128 modes!
        pl = self.t3a["BM_LR_small_quartic_r0_safe_witness_minus2sigma"]
        self.assertTrue(pl["proven_188d_quartic_bounded_below"])
        self.assertGreater(pl["c_min_188d_analytic_lower_bound"], 0.0)
        self.assertTrue(pl["two_field_tree_global_min_minus2sigma"])
        self.assertTrue(pl["no_deeper_r0_minimum"])
        self.assertGreater(pl["V_r0_min_all_128_over_vR4"], pl["V_vac_over_vR4"])
        self.assertGreater(pl["r0_margin_V_r0_minus_V_vac"], 1.0e-5)
        self.assertTrue(pl["no_deeper_minimum_in_188d_ray_bank"])
        rge = pl["projected_10q_rge_to_MPl"]
        self.assertTrue(rge["solver_success"])
        self.assertTrue(rge["projected_10q_below_4pi_to_target"])
        self.assertLess(rge["max_abs_quartic_at_end"], 1.0)
        self.assertGreater(rge["min_lam_eff_along_run"], 0.0)
        self.assertGreater(rge["min_lam1_along_run"], 0.0)
        self.assertGreater(rge["min_lam15_along_run"], 0.0)

    def test_t3a_cw_ray_diagnostic_and_valley_threshold_matching(self):
        # FATAL #3 & MAJOR #5 regression: valley-matched 1-loop threshold flips sign vs invalid fixed-r,
        # subtracts EFT light modes cleanly (<1e-6), separates scalar vs vector scales, and retracts 2.93e8 GeV!
        self.assertNotIn("vR_max_1loop_threshold_shift", self.t3a)
        expected_rays = {
            "radial_DeltaR",
            "pure_Higgs_h",
            "diagonal_h_DeltaR_45deg",
            "adversarial_Phi15_DeltaR_45deg",
            "adversarial_tilted_e27_01e0_45deg",
            "color_octet_Omega_DeltaR_45deg",
        }
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            cw = self.t3a["benchmarks"][name]["full_188d_coleman_weinberg_and_threshold"]
            self.assertIn("simplified-fermion", cw["cw_diagnostic_scope"])
            self.assertLess(cw["general_188_hessian_checks"]["vacuum_vs_phase3_max_err"], 1.0e-12)
            self.assertLess(cw["general_188_hessian_checks"]["random_188d_point_vs_finite_diff_max_rel_err"], 1.0e-6)
            self.assertEqual(set(cw["full_188d_ray_scans"].keys()), expected_rays)
            self.assertTrue(cw["all_6_rays_positive_at_10vR_fixed_and_RG_mu"])

            th = cw["one_loop_valley_threshold_matching"]
            self.assertLess(th["stencil_convergence_rel_err"], 1.0e-4)
            self.assertLess(th["full_stationary_max_heavy_tree_grad_at_4e_4"], 1.0e-12)
            self.assertGreater(th["restricted_2field_max_heavy_tree_grad_at_4e_4"], 1.0e-9)
            self.assertGreater(th["mu_geom_heavy_vector_over_vR"], 3.0 * th["mu_geom_heavy_scalar_over_vR"])
            val_vR = th["valley_at_mu_eq_vR"]
            self.assertLess(abs(val_vR["uv_minus_eft_light_scalar_residual"]), 1.0e-6)
            self.assertIn("delta Z_H", th["matching_scope_note"])

        # Explicit BM-GUT check: full heavy-field stationary valley +0.03171 vs restricted 2-field +0.02693 vs fixed-r -0.01772
        gut_th = self.t3a["benchmarks"]["BM-GUT"]["full_188d_coleman_weinberg_and_threshold"]["one_loop_valley_threshold_matching"]
        self.assertAlmostEqual(gut_th["valley_at_mu_eq_vR"]["heavy_modes_total"], +0.03171, delta=5.0e-4)
        self.assertAlmostEqual(gut_th["diagnostic_restricted_2field_at_mu_eq_vR"]["heavy_modes_total"], +0.02693, delta=5.0e-4)
        self.assertAlmostEqual(gut_th["retracted_invalid_fixed_r_at_mu_eq_vR"]["heavy_modes_total"], -0.01772, delta=5.0e-4)

    def test_t3b_codex_fixes_Ggamma_KL_rephasing_KKO_mu3e_bsg_and_running_vw(self):
        # MAJOR #7: Smooth G_gamma(x) at x = 1 (G_gamma(1) = 1/8, slope = 3/40, continuous across x = 1 +- 0.02)
        self.assertAlmostEqual(_G_gamma_IP(1.0e-8) / 1.0e-8, 0.25, places=6)
        self.assertAlmostEqual(_G_gamma_IP(1.0), 0.125, places=12)
        slope_1 = (_G_gamma_IP(1.0 + 1.0e-6) - _G_gamma_IP(1.0 - 1.0e-6)) / 2.0e-6
        self.assertAlmostEqual(slope_1, 0.075, places=7)
        self.assertAlmostEqual(_G_gamma_IP(1.019999), _G_gamma_IP(1.020001), delta=1.0e-6)
        self.assertAlmostEqual(_G_gamma_IP(0.980001), _G_gamma_IP(0.979999), delta=1.0e-6)
        self.assertAlmostEqual(_G_gamma_IP(1.0e9), 0.5, places=5)

        f7_lo, f8_lo = _cho_misiak_F7_F8_LR(0.9999)
        f7_hi, f8_hi = _cho_misiak_F7_F8_LR(1.0001)
        self.assertAlmostEqual(f7_lo, f7_hi, delta=1.0e-3)
        self.assertAlmostEqual(f8_lo, f8_hi, delta=1.0e-3)

        # MAJOR #6: K_L -> mu e chiral U(1)_{e_L} x U(1)_{e_R} invariance & CP-conjugate pairing |AL_me| == |AR_em|
        rng = np.random.default_rng(20261203)
        Q1, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        Q2, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        val0, amps0 = kl_mue_mixing_sq(Q1, Q2, 0.05)
        self.assertAlmostEqual(abs(amps0["AL_me"]), abs(amps0["AR_em"]), places=13)
        self.assertAlmostEqual(abs(amps0["AR_me"]), abs(amps0["AL_em"]), places=13)
        # Rephase e_L and e_R independently (m_e -> 0) and mu vectorially (phi_muL = phi_muR)
        D_L = np.diag([np.exp(0.73j), np.exp(-1.19j), 1.0])
        D_R = np.diag([np.exp(-0.41j), np.exp(-1.19j), 1.0])
        val1, _ = kl_mue_mixing_sq(Q1 @ D_L, Q2 @ D_R, 0.05)
        self.assertAlmostEqual(val0, val1, places=13)

        # MAJOR #7: b -> s gamma uses M_WR_GeV (pure-W_R dipole shifts Delta C_7' when M_WR changes)
        V_ckm_ref = standard_unitary_3x3(0.22736, 0.04183, 0.00369, 1.144)
        bsg_low_WR = compute_b_to_s_gamma_LR(1500.0, 0.65, 0.65, 0.0, V_ckm_ref, V_ckm_ref)
        bsg_hi_WR = compute_b_to_s_gamma_LR(15000.0, 0.65, 0.65, 0.0, V_ckm_ref, V_ckm_ref)
        self.assertGreater(bsg_low_WR["abs_Delta_C7_eff_mb"], 50.0 * bsg_hi_WR["abs_Delta_C7_eff_mb"])

        # MAJOR #7: Charged-lepton rephasing invariance of KKO mu-e conversion (dipole + X_mu contact coherent sum)
        # AND coherent mu -> 3e scalar sum:
        # 1) Full weak-basis family phase rotation P_fam (with Ynu_hat = 0 so SVD basis phase is exact):
        Y_a = np.array([[1.0e-5, 2.0e-3 * np.exp(0.5j), 1.0e-3], [3.0e-3, 2.0e-3, 4.0e-3], [1.0e-3, 2.0e-3, 3.0e-2]], dtype=np.complex128)
        Y_b = np.array([[2.0e-5, 1.0e-3, 2.0e-3 * np.exp(-0.4j)], [1.0e-3, 4.0e-3, 1.0e-3], [2.0e-3, 1.0e-3, 5.0e-2]], dtype=np.complex128)
        U_H = np.array(
            [[0.0, 1.0, 0.0, 0.0], [1.0 / math.sqrt(2.0), 0.0, 1.0 / math.sqrt(2.0), 0.0],
             [0.0, 0.0, 0.0, 1.0], [1.0 / math.sqrt(2.0), 0.0, -1.0 / math.sqrt(2.0), 0.0]],
            dtype=np.complex128,
        )
        evals_6 = [1.0e10] * 6
        V6 = np.eye(6, dtype=np.float64)
        f_R_w = np.diag([0.05, 0.10, 0.20]).astype(np.complex128)
        Ynu_zero = np.zeros((3, 3), dtype=np.complex128)
        MR_sv = np.array([1.0e5, 2.0e5, 3.0e5], dtype=np.float64)
        P_fam = np.diag([np.exp(0.83j), np.exp(-0.57j), np.exp(1.21j)])
        res_a = compute_leptoquark_and_lfv_observables(
            "test", 1.0e7, 0.8, 0.6, 0.6, 1.0e-9, 0.0045, U_H, evals_6, V6,
            Y_a, Y_b, Y_b, Y_a, f_R_w, Ynu_zero, MR_sv
        )
        res_b = compute_leptoquark_and_lfv_observables(
            "test", 1.0e7, 0.8, 0.6, 0.6, 1.0e-9, 0.0045, U_H, evals_6, V6,
            P_fam.conj().T @ Y_a @ P_fam, P_fam.conj().T @ Y_b @ P_fam,
            P_fam.conj().T @ Y_b @ P_fam, P_fam.conj().T @ Y_a @ P_fam,
            P_fam.T @ f_R_w @ P_fam, Ynu_zero, MR_sv
        )
        self.assertAlmostEqual(
            res_a["charged_lepton_fv_1loop"]["CR_mu_e_Au"],
            res_b["charged_lepton_fv_1loop"]["CR_mu_e_Au"],
            delta=1.0e-12 * max(res_a["charged_lepton_fv_1loop"]["CR_mu_e_Au"], 1.0e-30),
        )
        self.assertAlmostEqual(
            res_a["charged_lepton_fv_1loop"]["BR_mu_egamma_total_coherent"],
            res_b["charged_lepton_fv_1loop"]["BR_mu_egamma_total_coherent"],
            delta=1.0e-12 * max(res_a["charged_lepton_fv_1loop"]["BR_mu_egamma_total_coherent"], 1.0e-30),
        )
        self.assertAlmostEqual(
            res_a["charged_lepton_fv_1loop"]["BR_mu_3e_heavy_scalars_tree_coherent"],
            res_b["charged_lepton_fv_1loop"]["BR_mu_3e_heavy_scalars_tree_coherent"],
            delta=1.0e-12 * max(res_a["charged_lepton_fv_1loop"]["BR_mu_3e_heavy_scalars_tree_coherent"], 1.0e-30),
        )
        # 2) Direct charged-lepton rephasing (e -> e^{i phi_e} e, mu -> e^{i phi_mu} mu) invariance of
        #    dipole (cR_X) + X_mu contact (g_LS_d, g_LS_s, g_LV_d) coherent sum in KKO amp_L:
        VL_t, VR_t = Q1, Q2
        phi_e, phi_mu = 0.77, -1.13
        P_em = np.diag([np.exp(1j * phi_e), np.exp(1j * phi_mu), 1.0])
        VL_p, VR_p = VL_t @ P_em, VR_t @ P_em
        dip_0 = sum((m_d / 0.10566) * VL_t[k, 0].conjugate() * VR_t[k, 1] for k, m_d in enumerate((0.00467, 0.093, 4.18)))
        dip_p = sum((m_d / 0.10566) * VL_p[k, 0].conjugate() * VR_p[k, 1] for k, m_d in enumerate((0.00467, 0.093, 4.18)))
        con_0 = 4.3 * VR_t[0, 1] * VL_t[0, 0].conjugate() + 2.5 * VR_t[1, 1] * VL_t[1, 0].conjugate()
        con_p = 4.3 * VR_p[0, 1] * VL_p[0, 0].conjugate() + 2.5 * VR_p[1, 1] * VL_p[1, 0].conjugate()
        # Both dipole and contact transform with the SAME phase e^{i(phi_mu - phi_e)}, so |dip + con| is invariant!
        self.assertAlmostEqual(abs(dip_0 + con_0), abs(dip_p + con_p), places=13)
        self.assertAlmostEqual(dip_p / dip_0, np.exp(1j * (phi_mu - phi_e)), places=13)
        self.assertAlmostEqual(con_p / con_0, np.exp(1j * (phi_mu - phi_e)), places=13)

        # MAJOR #6: Running Valencia-Willenbrock floor & benchmark checks
        vw = self.t3b["running_valencia_willenbrock_aligned_floor"]
        self.assertGreater(vw["running_tree_g4_eq_g3_M_X_floor_GeV"], 2.1e6)
        self.assertLess(vw["running_tree_g4_eq_g3_M_X_floor_GeV"], 2.5e6)
        self.assertGreater(vw["running_1loop_PS1EW_matched_M_X_floor_GeV"], 2.2e6)
        self.assertLess(vw["running_1loop_PS1EW_matched_M_X_floor_GeV"], 2.6e6)

        san = self.t3b["textbook_sanity_checks"]
        self.assertTrue(san["manifest_LRSM_xi4e3_exceeds_bsg_bound"])
        self.assertGreater(san["manifest_LRSM_xi4e3_b_to_s_gamma_abs_dC7_mb"], 0.05)
        self.assertAlmostEqual(san["KKO_dipole_dominance_ratio_CR_Au_over_BR_meg"], 0.00391, delta=2.0e-4)

        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            res = self.t3b["benchmarks"][name]["PS1_EW_gen"]
            self.assertLess(res["quark_lepton_misalignment_unitarity_err"], 1.0e-13)
            self.assertGreater(res["eta_S_QCD_1loop_MX_to_2GeV"], 1.8)
            lq = res["vector_leptoquark_X_decays"]
            self.assertTrue(lq["pass_KL_mue_aligned"])
            self.assertTrue(lq["pass_KL_mue_fitted"])
            self.assertGreaterEqual(lq["BR_KL_mue_fitted_quark_phase_max"], lq["BR_KL_mue_fitted"])
            self.assertLess(lq["BR_KL_mue_fitted_quark_phase_max"], LFV_BOUNDS["BR_KL_mue_E871_90CL"])
            self.assertTrue(lq["pass_Kplus_pi_mue"])
            self.assertTrue(lq["pass_Bs_mue"])

            lfv = res["charged_lepton_fv_1loop"]
            self.assertTrue(lfv["KKO_strange_scalar_overlap_included"])
            self.assertLess(lfv["BR_mu_egamma_total_coherent"], LFV_BOUNDS["BR_mu_egamma_MEGII_2024_90CL"])
            self.assertLess(lfv["BR_mu_egamma_total_coherent"], LFV_BOUNDS["BR_mu_egamma_MEG_comb_2025_90CL"])
            self.assertLess(lfv["BR_mu_3e_total"], LFV_BOUNDS["BR_mu_3e_SINDRUM_90CL"])
            self.assertLess(lfv["CR_mu_e_Au"], LFV_BOUNDS["CR_mu_e_Au_SINDRUMII_90CL"])
            self.assertLess(lfv["CR_mu_e_Ti"], LFV_BOUNDS["CR_mu_e_Ti_SINDRUMII_90CL"])
            self.assertTrue(res["b_to_s_gamma_1loop"]["pass_b_to_s_gamma"])

        # Round-2 regression: verify corrected X_mu dipole chirality (cR_X ~ V_L^* V_R interferes coherently with cR_WL!)
        # BM-LOW BR(mu -> e gamma) is 8.0057e-25 (vs 7.9911e-25 before chirality fix).
        low_meg = self.t3b["benchmarks"]["BM-LOW"]["PS1_EW_gen"]["charged_lepton_fv_1loop"]["BR_mu_egamma_total_coherent"]
        self.assertAlmostEqual(low_meg, 8.0057e-25, delta=5.0e-28)

        res_min = self.t3b["benchmarks"]["BM-LR"]["PS1_EW_min"]
        self.assertTrue(res_min["vector_leptoquark_X_decays"]["pass_KL_mue_fitted"])
        self.assertTrue(res_min["charged_lepton_fv_1loop"]["pass_mu_egamma_MEGII_2024"])
        self.assertTrue(res_min["b_to_s_gamma_1loop"]["pass_b_to_s_gamma"])

    def test_t3c_dmpt_eq521_7ode_WR_width_giudice_and_radiative_1024pi4(self):
        # MAJOR #8: Verify corrected Giudice prefactor 3 y_t^2 / (32 pi^2) directly (ratio at z=1 for yt=1 is ~0.04, not ~0.08)
        _, _, zg, rsg, _ = _deltaL1_scattering_ratios_tabulated(1.0, 0.65, 0.35, 0.1)
        rs_z1 = float(np.interp(1.0, zg, rsg))
        self.assertGreater(rs_z1, 0.015)
        self.assertLess(rs_z1, 0.06)

        # MAJOR #8: 3-body W_R decay width dominates at BM-LOW (~1.21e-5 GeV = ~9x Yukawa = ~215x Hubble),
        # while strongly suppressed at BM-GUT!
        gut_wr = self.t3c["upgraded_resonant_leptogenesis"]["BM-GUT"]["WR_gauge_transport_check"]
        low_wr = self.t3c["upgraded_resonant_leptogenesis"]["BM-LOW"]["WR_gauge_transport_check"]
        self.assertFalse(gut_wr["WR_gauge_transport_dominates"])
        self.assertLess(gut_wr["Gamma_WR_over_Gamma_Yukawa"], 0.02)
        self.assertTrue(low_wr["WR_gauge_transport_dominates"])
        self.assertAlmostEqual(low_wr["Gamma_N1_WR_3body_ellR_qq_GeV"], 1.209e-5, delta=5.0e-7)
        self.assertGreater(low_wr["Gamma_WR_over_Gamma_Yukawa"], 5.0)
        self.assertGreater(low_wr["Gamma_WR_over_Hubble_at_M1"], 200.0)

        for name in ("BM-GUT", "BM-LOW"):
            u = self.t3c["upgraded_resonant_leptogenesis"][name]
            self.assertIn("Eq. 5.21", u["kinetic_approximations_scope"])
            th = u["thermal_masses_at_M1"]
            self.assertGreater(th["z_threshold_N_to_lH_open"], 0.4)
            self.assertGreater(th["S_s_over_D_at_z1"], 0.0)
            self.assertGreater(th["S_t_over_D_at_z1"], 0.0)

            at_p4 = u["at_phase4_deltaM"]
            self.assertGreater(at_p4["dmpt_decay_ratio_vs_phase4"], 1.2)
            ref = u["refitted_to_Planck_etaB"]
            self.assertAlmostEqual(ref["eta_B_level2_refit"], ETA_B_OBS, delta=ETA_B_SIGMA)
            self.assertAlmostEqual(ref["eta_B_level3_refit"], ETA_B_OBS, delta=ETA_B_SIGMA)

        # FATAL #4: Direct 7-ODE Majorana density-matrix check exercises nonzero Im(H_{12}^2) and actual BM-GUT Yukawas!
        dm7 = self.t3c["direct_7ode_majorana_quantum_coherence_check"]
        p5 = dm7["pure_oscillation_nonzero_ImH12sq_ratio5"]
        p50 = dm7["pure_oscillation_nonzero_ImH12sq_ratio50"]
        g10 = dm7["BM_GUT_yukawa_mixing_plus_osc_ratio10"]
        g100 = dm7["BM_GUT_yukawa_mixing_plus_osc_ratio100"]
        self.assertGreater(abs(p5["Im_H12_sq_over_H11_H22"]), 0.1)
        self.assertGreater(abs(p5["flavor_summed_eps_osc_N1"]), 1.0e-3)
        self.assertLess(p5["total_N_BL_rel_diff_direct_vs_DMPT"], 0.01)
        self.assertLess(p50["total_N_BL_rel_diff_direct_vs_DMPT"], 1.0e-3)
        self.assertLess(g10["total_N_BL_rel_diff_direct_vs_DMPT"], 1.0e-3)
        self.assertLess(g100["total_N_BL_rel_diff_direct_vs_DMPT"], 1.0e-3)
        self.assertAlmostEqual(
            g100["boost_factor_direct_7ODE_over_mixing"],
            g100["boost_factor_DMPT_Eq5_21_over_mixing"],
            delta=1.0e-3,
        )
        self.assertGreater(g100["boost_factor_direct_7ODE_over_mixing"], 1.95)

        # MAJOR #8: BBN/Delta N_eff and Majorana radiative width denominator 1024 pi^4
        bbn_dm = self.t3c["bbn_neff_and_dark_matter_audit"]
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            b = bbn_dm["bbn_and_Delta_Neff_benchmarks"][name]
            self.assertTrue(b["actual_N1_decays_before_BBN"])
            self.assertEqual(b["actual_Delta_Neff_at_BBN"], 0.0)
            self.assertTrue(b["pass_Planck_BBN_Delta_Neff"])
            self.assertLess(b["hypothetical_Delta_Neff_3_light_nuR"], LFV_BOUNDS["Delta_Neff_Planck_BBN_95CL"])

        dm = bbn_dm["bare_PS1_EW_dark_matter_audit"]
        self.assertEqual(dm["active_benchmarks_stable_BSM_count"], 0)
        for entry in dm["hypothetical_keV_sterile_N1_audit"]:
            self.assertTrue(entry["overcloses_without_entropy_dilution"])
            self.assertGreater(entry["overclosure_factor_vs_0p12"], 40.0)
            self.assertTrue(entry["conflicts_with_m1_0p015eV_benchmark"])
            if abs(entry["m_N1_keV"] - 7.1) < 1.0e-6:
                expected_gam = (9.0 * ALPHA_EM_0 * (GF_GEV_M2**2) / (1024.0 * (math.pi**4))) * 1.0e-10 * ((7.1e-6) ** 5)
                expected_tau = HBAR_GEV_S / expected_gam
                self.assertAlmostEqual(
                    entry["tau_N1_to_nu_gamma_Majorana_at_bound_s"] / expected_tau, 1.0, places=9
                )


if __name__ == "__main__":
    unittest.main()
