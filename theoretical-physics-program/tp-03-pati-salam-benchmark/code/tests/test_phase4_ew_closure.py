import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))

from verify_phase2b_vacuum import REPRESENTATION  # noqa: E402
from verify_phase3_ew_matching import EXP_BOUNDS, PERT_LIMIT, standard_unitary_3x3  # noqa: E402
from verify_phase4_ew_closure import (  # noqa: E402
    ETA_B_OBS,
    ETA_B_SIGMA,
    EWPO_BOUNDS,
    UTFIT_DF2_BOUNDS_GEV_M2,
    UTFIT_SCALE_GEV,
    audit_two_field_global_potential,
    build_phase4_results,
    compute_wl_wr_box_C4_K,
    solve_boltzmann_unflavored,
    verify_quartic_bi_gauge_invariance,
)


class Phase4ClosureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = build_phase4_results()
        cls.checks = cls.result["checks"]
        cls.np02 = cls.result["np02_vacuum_stability"]
        cls.pert01 = cls.result["pert01_ew_broken_vacuum"]
        cls.lab02 = cls.result["lab02_smeft_matching"]
        cls.cos01 = cls.result["cos01_boltzmann_leptogenesis"]

    def test_all_phase4_master_checks_pass(self):
        failed = [k for k, v in self.checks.items() if not v]
        self.assertEqual(failed, [], f"Failed Phase 4 checks: {failed}")
        self.assertTrue(self.result["all_pass"])

    def test_np02_instability_band_boundary_theorem_and_flat_direction(self):
        band = self.np02["sm_2loop_instability_band"]
        vR_max_c = band["central_PDG_2024_2026"]["vR_max_instability_GeV"]
        vR_max_lo = band["minus_1sigma_vRmax_mt_plus_as_minus"]["vR_max_instability_GeV"]
        vR_max_hi = band["plus_1sigma_vRmax_mt_minus_as_plus"]["vR_max_instability_GeV"]
        self.assertGreater(vR_max_c, 1.0e10)
        self.assertLess(vR_max_c, 1.0e11)
        self.assertLess(vR_max_lo, vR_max_c)
        self.assertGreater(vR_max_hi, vR_max_c)

        # Independent analytic check of the exact boundary-minimum theorem
        pos_case = audit_two_field_global_potential(+0.005, +0.08, 0.0165)
        self.assertEqual(pos_case["stability_classification"], "ABSOLUTELY_GLOBALLY_STABLE")
        self.assertTrue(pos_case["physical_vacuum_is_global_minimum"])
        self.assertLess(pos_case["analytic_bdry_theorem_rel_err"], 1.0e-13)

        meta_case = audit_two_field_global_potential(-0.010, +0.08, 0.0165)
        self.assertEqual(meta_case["stability_classification"], "BOUNDED_BELOW_METASTABLE")
        self.assertTrue(meta_case["strictly_copositive"])
        self.assertTrue(meta_case["bdry_is_deeper_local_min"])
        self.assertFalse(meta_case["physical_vacuum_is_global_minimum"])
        self.assertLess(meta_case["analytic_bdry_theorem_rel_err"], 1.0e-13)
        # Retracted invalid critical-point scale-invariant bounce action S_E:
        self.assertNotIn("euclidean_bounce_action_SE", meta_case)
        self.assertIsNotNone(meta_case["tree_level_critical_point_barrier_note"])

        # Codex FATAL #2 regression: bounded flat direction must NOT be mislabelled UNBOUNDED_BELOW!
        flat_case = audit_two_field_global_potential(0.0, -0.06, 0.0165)
        self.assertEqual(flat_case["stability_classification"], "BOUNDED_FLAT_DIRECTION")
        self.assertTrue(flat_case["bounded_below"])
        self.assertFalse(flat_case["strictly_copositive"])

        unb_case = audit_two_field_global_potential(-0.010, -0.50, 0.0165)
        self.assertEqual(unb_case["stability_classification"], "UNBOUNDED_BELOW")
        self.assertFalse(unb_case["bounded_below"])

    def test_codex_regression_np02_188d_phi15_tilted_rays_and_r0_bare_mass(self):
        p_bms = self.np02["positive_portal_benchmarks"]
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            b = p_bms[name]
            self.assertTrue(b["all_17op_portal_couplings_perturbative"])
            f188 = b["full_188_field_global_potential"]
            # Proven 188D Cauchy-Schwarz quartic boundedness across ALL (Phi_1, Phi_15, Delta_R)
            anal = f188["analytic_188d_portal_bounds"]
            self.assertTrue(anal["proven_188d_quartic_bounded_below"])
            self.assertTrue(anal["portal_pointwise_positive_everywhere_188d"])
            self.assertGreater(anal["c_min_analytic_lower_bound"], 0.04)

            # Explicit Codex Phi_15-Delta_R ray and tilted e_27 + 0.1 e_0 ray must have V_portal > 0 & V_4 > 0
            codex_rays = f188["codex_regression_rays"]
            self.assertGreater(codex_rays["phi15_highest_V_portal_unit"], 0.0)
            self.assertGreater(codex_rays["phi15_highest_min_V4_over_x2"], 0.0)
            self.assertGreater(codex_rays["phi15_tilted_e27_01e0_V_portal_unit"], 0.0)
            self.assertGreater(codex_rays["phi15_tilted_e27_01e0_min_V4_over_x2"], 0.0)

            # Dense 188D ray bank respects analytic bound
            bank = f188["adversarial_188d_ray_bank"]
            self.assertGreaterEqual(bank["n_rays_tested"], 500)
            self.assertTrue(bank["analytic_bound_respected"])

            # Honest RGE & CW scope labels
            rge = b["uv_portal_rge_diagnostic"]
            self.assertEqual(rge["rge_truncation_scope"], "TRUNCATED_O4_X_O60_TOY_RGE_FULL_138_PARAM_OPEN")
            self.assertGreater(rge["exact_deltaR_gauge_trace_6trMV4_at_vR"], 5.0)
            self.assertIsNotNone(rge["O128_bidoublet_272_self_coupling_landau_pole_GeV"])
            cw = b["coleman_weinberg_2field_diagnostic"]
            self.assertEqual(cw["scope"], "2_FIELD_DIRECTIONAL_DIAGNOSTIC_NOT_188D_ONE_LOOP_PROOF")
            self.assertEqual(cw["scalar_dof_counted"], 188)
            self.assertEqual(cw["vector_dof_counted"], 21)

        # BM-LOW & BM-GUT: NO deeper r=0 bare-mass minimum & NO deeper 188D ray-bank minimum!
        for name in ("BM-LOW", "BM-GUT"):
            b = p_bms[name]
            self.assertEqual(b["two_field_global_potential"]["stability_classification"], "ABSOLUTELY_GLOBALLY_STABLE")
            self.assertTrue(b["full_188_field_global_potential"]["r0_bare_mass_audit"]["no_deeper_r0_minimum"])
            self.assertTrue(b["full_188_field_global_potential"]["adversarial_188d_ray_bank"]["no_deeper_minimum_found_in_188d_bank"])
            self.assertTrue(b["coleman_weinberg_2field_diagnostic"]["all_rays_positive_at_10vR_fixed_mu"])
            self.assertTrue(b["coleman_weinberg_2field_diagnostic"]["all_rays_positive_at_10vR_RG_improved"])

        # BM-LR central m_t: 188D bounded below, metastable, no bogus S_E
        b_lr = p_bms["BM-LR"]
        self.assertEqual(b_lr["two_field_global_potential"]["stability_classification"], "BOUNDED_BELOW_METASTABLE")
        self.assertNotIn("euclidean_bounce_action_SE", b_lr["two_field_global_potential"])
        self.assertFalse(b_lr["full_188_field_global_potential"]["r0_bare_mass_audit"]["no_deeper_r0_minimum"])

        # Phase 3 negative-portal BM-LR remains confirmed unbounded below & non-perturbative
        neg = self.np02["BM_LR_negative_portal_phase3_audit"]
        self.assertEqual(neg["two_field_global_potential"]["stability_classification"], "UNBOUNDED_BELOW")
        self.assertFalse(neg["two_field_global_potential"]["lambda_H_UV_perturbative_at_vR"])
        self.assertTrue(neg["uv_portal_rge_diagnostic"]["immediately_nonperturbative_at_vR"])

    def test_pert01_consistent_potential_raw_188_and_computed_haynsworth_inertia(self):
        self.assertLess(self.pert01["V_bi4_gauge_invariance_max_rel_err"], 1.0e-13)
        self.assertLess(verify_quartic_bi_gauge_invariance(seed=77777, trials=3), 1.0e-13)

        # Single consistent potential check: PERT-01 lam_bi == NP-02 lam_H_UV_matched at BM-LOW & BM-GUT!
        for name in ("BM-LOW", "BM-GUT"):
            lam_bi_pert = self.pert01["benchmarks"][name]["lambda_bi_UV"]
            lam_uv_np02 = self.np02["positive_portal_benchmarks"][name]["two_field_global_potential"]["lambda_H_UV_matched"]
            self.assertAlmostEqual(lam_bi_pert, lam_uv_np02, places=14)

        # Direct raw unrotated 188x188 verification at Probe-1e5 and BM-LOW
        for entry in (self.pert01["well_conditioned_probe_1e5_GeV"], self.pert01["benchmarks"]["BM-LOW"]):
            raw = entry["raw_188x188_verification"]
            exp_mh = entry["schur_complement_spectrum"]["expected_running_higgs_mass_GeV"]
            self.assertEqual(raw["hessian_shape"], [188, 188])
            self.assertEqual(raw["broken_gauge_orbit_rank"], 12)
            self.assertLess(raw["goldstone_orbit_residual_over_vR2"], 1.0e-13)
            self.assertEqual(raw["goldstone_count_raw"], 12)
            self.assertAlmostEqual(raw["physical_higgs_mass_running_raw_GeV"], exp_mh, delta=0.05)
            self.assertEqual(raw["heavy_positive_mode_count_raw"], 175)
            self.assertTrue(raw["zero_tachyons_raw"])

        # Exact computed Haynsworth inertia (H_HH 175x175 + S_13 13x13) & 21x21 gauge spectrum across all benchmarks
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            bm = self.pert01["benchmarks"][name]
            self.assertLess(bm["stationarity_max_rel_err"], 1.0e-12)
            sc = bm["schur_complement_spectrum"]
            self.assertLess(sc["ward_identity_gd_proj_err"], 1.0e-14)
            self.assertEqual(sc["inertia_H_HH"], {"n_neg": 0, "n_zero": 0, "n_pos": 175})
            self.assertEqual(sc["inertia_S_13"], {"n_neg": 0, "n_zero": 12, "n_pos": 1})
            self.assertEqual(sc["total_188_inertia_computed"], {"n_neg": 0, "n_zero": 12, "n_pos": 176})
            self.assertLess(sc["max_abs_goldstone_S13_GeV2"], 1.0e-9)
            self.assertLess(sc["running_higgs_mass_err_GeV"], 1.0e-3)
            self.assertTrue(sc["zero_tachyons_computed"])
            g21 = bm["gauge_21x21_spectrum"]
            self.assertEqual(g21["massless_count_gluons_plus_photon"], 9)
            self.assertEqual(len(g21["heavy_gauge_masses_GeV"]), 9)
            self.assertLess(g21["xi_LR_rel_err"], 1.0e-10)
            self.assertLess(abs(g21["M_W_GeV"] - g21["M_W_SM_tree_GeV"]) / g21["M_W_SM_tree_GeV"], 1.0e-6)
            self.assertLess(abs(g21["M_Z_GeV"] - g21["M_Z_SM_tree_GeV"]) / g21["M_Z_SM_tree_GeV"], 1.0e-6)

    def test_codex_regression_lab02_wl_wr_box_dimension_mixed_eigvecs_and_rinaldi_nnbar(self):
        # Codex Round-1 & Round-2 regression: exact Blanke et al. (arXiv:1111.5014 Eqs. 3.6 & 3.10-3.14)
        # W_L-W_R box in GeV^-2 verified directly against independent scipy.integrate.quad (real & imag signs!)
        import scipy.integrate as spi
        from verify_phase4_ew_closure import GF_GEV_M2, MT_CENTRAL_GEV, MW_GEV

        V_ckm = standard_unitary_3x3(0.22736, 0.04183, 0.00369, 1.144)
        c4_3T_mu0 = compute_wl_wr_box_C4_K(3000.0, 0.65, 0.65, V_ckm, V_ckm, mu_GeV=0.0)
        c4_3T = compute_wl_wr_box_C4_K(3000.0, 0.65, 0.65, V_ckm, V_ckm)
        c4_6T = compute_wl_wr_box_C4_K(6000.0, 0.65, 0.65, V_ckm, V_ckm)

        # Independent numerical quadrature reference for m_u = 0 at M_WR = 3 TeV:
        beta_ref = (MW_GEV / 3000.0) ** 2
        x_ref = {1: (1.27 / MW_GEV) ** 2, 2: (MT_CENTRAL_GEV / MW_GEV) ** 2}
        pref_ref = ((GF_GEV_M2**2) * (MW_GEV**2) / (2.0 * math.pi**2)) * beta_ref
        c4_quad = 0.0 + 0.0j
        for i_u in (1, 2):
            for j_u in (1, 2):
                lam_LR = V_ckm[i_u, 1].conjugate() * V_ckm[i_u, 0]
                lam_RL = V_ckm[j_u, 1].conjugate() * V_ckm[j_u, 0]
                i1_q, _ = spi.quad(lambda u: -u / ((u + x_ref[i_u]) * (u + x_ref[j_u]) * (u + 1.0) * (beta_ref * u + 1.0)), 0.0, np.inf, epsrel=1e-11)
                i2_q, _ = spi.quad(lambda u: (u * u) / ((u + x_ref[i_u]) * (u + x_ref[j_u]) * (u + 1.0) * (beta_ref * u + 1.0)), 0.0, np.inf, epsrel=1e-11)
                c4_quad += pref_ref * lam_LR * lam_RL * math.sqrt(x_ref[i_u] * x_ref[j_u]) * (
                    (4.0 + beta_ref * x_ref[i_u] * x_ref[j_u]) * i1_q - (1.0 + beta_ref) * i2_q
                )
        self.assertLess(c4_3T_mu0.real, 0.0)
        self.assertGreater(c4_3T_mu0.imag, 0.0)
        self.assertLess(abs(c4_3T_mu0 - c4_quad) / abs(c4_quad), 1.0e-7)
        self.assertGreater(abs(c4_3T), 1.0e-14)
        self.assertLess(abs(c4_3T), 2.0e-14)
        # Doubling M_WR reduces |C4| by roughly 4x (modulo ln(1/beta) shift)
        ratio = abs(c4_3T) / abs(c4_6T)
        self.assertGreater(ratio, 3.0)
        self.assertLess(ratio, 5.0)
        self.assertTrue(self.lab02["wl_wr_box_dimensional_sanity_check"]["dimensional_sanity_pass"])

        bms = self.lab02["benchmarks"]
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            bm = bms[name]
            df2 = bm["DF2_PS1_EW_gen"]
            self.assertEqual(df2["utfit_comparison_scale_GeV"], UTFIT_SCALE_GEV)
            self.assertEqual(len(df2["heavy_neutral_eigenmasses_GeV"]), 6)
            self.assertLess(df2["Z_R_tree_FCNC_GIM_residual"], 1.0e-14)
            self.assertTrue(df2["bounds_pass_at_1TeV_UTfit"]["all_DF2_pass_at_1TeV_UTfit"])
            self.assertIn("Q_4 = Q_2^{LR}", df2["W_L_W_R_box_operator"])
            self.assertLess(df2["W_L_W_R_box_abs_C4_K_at_1TeV_UTfit_GeV_m2"], UTFIT_DF2_BOUNDS_GEV_M2["K_Im_C4"])

            ewpo = bm["WR_ZR_mixing_and_EWPO"]
            self.assertTrue(ewpo["pass_M_WR_LHC"])
            self.assertTrue(ewpo["pass_M_ZR_LHC"])
            self.assertLess(ewpo["xi_LR_exact"], EWPO_BOUNDS["xi_LR_max"])
            self.assertLess(ewpo["zeta_LR_exact"], EWPO_BOUNDS["zeta_LR_max"])
            self.assertLess(abs(ewpo["delta_rho"]), EWPO_BOUNDS["delta_rho_max"])

            nn = bm["nnbar_d9_PS1_EW_gen"]
            self.assertLess(nn["O_Delta4_gauge_invariance_err"], 1.0e-13)
            self.assertEqual(nn["clebsch_uu_dd_dd"], 16.0)
            self.assertEqual(nn["clebsch_ud_ud_dd"], -8.0)
            # Codex FATAL #3 regression: exact Rinaldi Q_1/Q_4 decomposition with -4:1 isospin ratio
            self.assertLess(nn["operator_decomposition_consistency_err"], 1.0e-14)
            self.assertAlmostEqual(nn["isospin_matrix_element_ratio_O1_to_O2"], -4.0, places=12)
            self.assertTrue(nn["lam4_eq_1_violates_deltaR_boundedness"])
            self.assertLess(nn["deltaR_quartic_stability_cap_global"], 0.20)
            self.assertTrue(nn["pass_at_lam4_stab_global"])
            self.assertGreater(nn["tau_nnbar_at_lam4_stab_global_s"], EXP_BOUNDS["tau_nnbar_s_90CL"])

        # PS1-EW-min at BM-LR also passes all 1 TeV DF2 & stability-capped n-nbar bounds
        self.assertTrue(bms["BM-LR"]["DF2_PS1_EW_min"]["bounds_pass_at_1TeV_UTfit"]["all_DF2_pass_at_1TeV_UTfit"])
        self.assertTrue(bms["BM-LR"]["nnbar_d9_PS1_EW_min"]["pass_at_lam4_stab_global"])

    def test_codex_regression_cos01_positive_baryon_sign_z_rh_and_spectator_washout(self):
        # Codex FATAL #4 regression: exact baryon sign!
        # eps1 < 0 (more antileptons than leptons) => Delta(B-L) = -Delta L > 0 => eta_B = +CONV * N_{B-L} > 0!
        weak_neg_eps = solve_boltzmann_unflavored(0.05, -1.0e-6, thermal_init=True)
        self.assertGreater(weak_neg_eps["kappa_f"], 0.95)
        self.assertLess(weak_neg_eps["kappa_f"], 1.01)
        self.assertGreater(weak_neg_eps["N_BL_final"], 0.0)
        self.assertGreater(weak_neg_eps["eta_B"], 0.0)

        weak_pos_eps = solve_boltzmann_unflavored(0.05, +1.0e-6, thermal_init=True)
        self.assertLess(weak_pos_eps["N_BL_final"], 0.0)
        self.assertLess(weak_pos_eps["eta_B"], 0.0)

        strong_th = solve_boltzmann_unflavored(50.0, -1.0e-6, thermal_init=True)
        strong_0 = solve_boltzmann_unflavored(50.0, -1.0e-6, thermal_init=False)
        self.assertGreater(strong_th["eta_B"], 0.0)
        self.assertLess(abs(strong_th["kappa_f"] - strong_0["kappa_f"]) / strong_th["kappa_f"], 1.0e-3)

        # Vanilla hierarchical shortfalls & exact flavored sum rule
        van = self.cos01["vanilla_hierarchical_boltzmann"]
        for _, entry in van.items():
            self.assertLess(entry["flavored_CP_asymmetries"]["sum_rule_rel_err"], 1.0e-12)
        self.assertFalse(van["BM-GUT (PS1-EW-gen)"]["unflavored_reaches_obs_etaB"])
        self.assertFalse(van["BM-LOW (PS1-EW-gen)"]["unflavored_reaches_obs_etaB"])

        # Resonant PS1-EW-gen witnesses: positive +eta_B = +6.12e-10 from actual z_rh = 0.2 with symmetric A_eff!
        for name in ("BM-GUT", "BM-LOW"):
            w = self.cos01["resonant_leptogenesis_witnesses"][name]
            self.assertTrue(w["eta_B_matches_Planck_within_1sigma"])
            self.assertGreater(w["N_BL_final_3flavor_zero_init"], 0.0)
            self.assertGreater(w["eta_B_boltzmann_3flavor_zero_init"], 0.0)
            self.assertAlmostEqual(w["eta_B_boltzmann_3flavor_zero_init"], ETA_B_OBS, delta=ETA_B_SIGMA)
            self.assertAlmostEqual(w["monopole_string_safe_Trh_window"]["z_rh_ODE_start"], 0.2, places=12)
            self.assertTrue(w["monopole_string_safe_Trh_window"]["T_rh_strictly_below_vR"])
            self.assertLess(w["spectator_A_eff_symmetric_err"], 1.0e-15)
            self.assertTrue(w["all_yukawas_perturbative"])
            self.assertLess(max(w["yukawa_spectral_norms"].values()), PERT_LIMIT)
            self.assertLess(w["direct_2x2_contraction_rel_err"], 1.0e-11)
            self.assertLess(w["pmns_roundtrip_max_rel_err"], 1.0e-11)

        # Open cosmology sectors honestly declared
        self.assertIn("OPEN", self.cos01["dark_matter_status"])
        self.assertIn("BBN", self.cos01["open_cosmology_sectors"])


if __name__ == "__main__":
    unittest.main()
