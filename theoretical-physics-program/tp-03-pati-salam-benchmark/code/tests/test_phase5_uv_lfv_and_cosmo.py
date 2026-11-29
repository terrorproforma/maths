import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))

from verify_phase4_ew_closure import ETA_B_OBS, ETA_B_SIGMA  # noqa: E402
from verify_phase5_uv_lfv_and_cosmo import (  # noqa: E402
    LFV_BOUNDS,
    _G_gamma_IP,
    _cho_misiak_F7_F8_LR,
    build_phase5_results,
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

    def test_t3a_machacek_vaughn_invariants_and_landau_pole_nogo(self):
        mv = self.t3a["machacek_vaughn_group_theory_verification"]
        self.assertLess(mv["casimirs"]["casimir_max_err"], 1.0e-12)
        self.assertEqual(mv["casimirs"]["Phi1"]["real_dof"], 8)
        self.assertEqual(mv["casimirs"]["Phi15"]["real_dof"], 120)
        self.assertEqual(mv["casimirs"]["DeltaR"]["real_dof"], 60)
        self.assertAlmostEqual(mv["casimirs"]["DeltaR"]["C2_4"], 4.5, places=12)
        self.assertAlmostEqual(mv["casimirs"]["DeltaR"]["C2_2R"], 2.0, places=12)
        self.assertAlmostEqual(mv["casimirs"]["Phi15"]["C2_4"], 4.0, places=12)

        # Exact combinatorial beta-function coefficients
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

        # Sharp Landau-pole no-go floor vs SM central stability & -2sigma simultaneous window
        nogo = self.t3a["sharp_landau_pole_no_go_theorem"]
        self.assertTrue(nogo["central_stability_vs_planck_perturbativity_incompatible"])
        self.assertTrue(nogo["minus2sigma_simultaneous_window_exists"])
        self.assertGreater(nogo["vR_Pl_min_zero_quartic_gauge_floor_GeV"], 5.0e11)
        self.assertLess(nogo["vR_Pl_min_zero_quartic_gauge_floor_GeV"], 5.0e12)

        # BM-LOW & BM-GUT hit sub-Planckian poles even at zero initial quartics
        for name in ("BM-LOW", "BM-GUT"):
            bm = self.t3a["benchmarks"][name]
            self.assertFalse(bm["machacek_vaughn_rge_phase4_benchmark"]["perturbative_to_MPl"])
            self.assertFalse(bm["machacek_vaughn_rge_zero_quartic_gauge_floor"]["perturbative_to_MPl"])

        # BM-LR (-2sigma) decoupled small-quartic witness is perturbative to M_Pl and 188D bounded below
        pl = self.t3a["BM_LR_perturbative_to_MPl_witness_minus2sigma"]
        self.assertTrue(pl["proven_188d_quartic_bounded_below"])
        self.assertGreater(pl["c_min_188d_analytic_lower_bound"], 0.0)
        self.assertTrue(pl["two_field_globally_stable_minus2sigma"])
        self.assertTrue(pl["rge_to_MPl"]["perturbative_to_MPl"])
        self.assertGreater(pl["rge_to_MPl"]["min_lam_eff_along_run"], 0.0)

    def test_t3a_full_188d_cw_and_1loop_threshold(self):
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
            self.assertLess(cw["general_188_hessian_checks"]["vacuum_vs_phase3_max_err"], 1.0e-12)
            self.assertLess(cw["general_188_hessian_checks"]["random_188d_point_vs_finite_diff_max_rel_err"], 1.0e-6)
            self.assertEqual(set(cw["full_188d_ray_scans"].keys()), expected_rays)
            self.assertTrue(cw["all_6_rays_positive_at_10vR_fixed_and_RG_mu"])
            th = cw["one_loop_threshold_Delta_lambda_H_at_vR"]
            self.assertLess(th["stencil_convergence_rel_err"], 1.0e-4)
            self.assertNotEqual(th["Delta_lamH_direct_at_vR_175_scalars"], 0.0)
            self.assertNotEqual(th["Delta_lamH_direct_at_vR_9_vectors"], 0.0)

    def test_t3b_leptoquark_rare_decays_1loop_lfv_and_bsgamma(self):
        # Independent checks of Cheng-Li/Ilakovac-Pilaftsis G_gamma and Cho-Misiak F7/F8 loop functions
        self.assertAlmostEqual(_G_gamma_IP(1.0e-8) / 1.0e-8, 0.25, places=6)
        self.assertAlmostEqual(_G_gamma_IP(1.0e9), 0.5, places=5)
        f7_lo, f8_lo = _cho_misiak_F7_F8_LR(0.9999)
        f7_hi, f8_hi = _cho_misiak_F7_F8_LR(1.0001)
        self.assertAlmostEqual(f7_lo, f7_hi, delta=1.0e-3)
        self.assertAlmostEqual(f8_lo, f8_hi, delta=1.0e-3)

        san = self.t3b["textbook_sanity_checks"]
        self.assertTrue(san["manifest_LRSM_xi4e3_exceeds_bsg_bound"])
        self.assertGreater(san["manifest_LRSM_xi4e3_b_to_s_gamma_abs_dC7_mb"], 0.05)
        self.assertAlmostEqual(san["KKO_dipole_dominance_ratio_CR_Au_over_BR_meg"], 0.00391, delta=2.0e-4)

        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            res = self.t3b["benchmarks"][name]["PS1_EW_gen"]
            self.assertLess(res["quark_lepton_misalignment_unitarity_err"], 1.0e-13)
            self.assertGreater(res["eta_S_QCD_1loop_MX_to_2GeV"], 1.8)
            lq = res["vector_leptoquark_X_decays"]
            # Valencia-Willenbrock aligned floor M_X >= O(1-3e3 TeV)
            self.assertGreater(lq["M_X_floor_KL_aligned_GeV"], 1.0e6)
            self.assertLess(lq["M_X_floor_KL_aligned_GeV"], 5.0e6)
            self.assertTrue(lq["pass_KL_mue_aligned"])
            self.assertTrue(lq["pass_KL_mue_fitted"])
            self.assertTrue(lq["pass_Kplus_pi_mue"])
            self.assertTrue(lq["pass_Bs_mue"])

            lfv = res["charged_lepton_fv_1loop"]
            self.assertLess(lfv["BR_mu_egamma_total_coherent"], LFV_BOUNDS["BR_mu_egamma_MEGII_2024_90CL"])
            self.assertLess(lfv["BR_mu_egamma_total_coherent"], LFV_BOUNDS["BR_mu_egamma_MEG_comb_2025_90CL"])
            self.assertLess(lfv["BR_mu_3e_total"], LFV_BOUNDS["BR_mu_3e_SINDRUM_90CL"])
            self.assertLess(lfv["CR_mu_e_Au"], LFV_BOUNDS["CR_mu_e_Au_SINDRUMII_90CL"])
            self.assertLess(lfv["CR_mu_e_Ti"], LFV_BOUNDS["CR_mu_e_Ti_SINDRUMII_90CL"])
            self.assertTrue(res["b_to_s_gamma_1loop"]["pass_b_to_s_gamma"])

        # PS1-EW-min at BM-LR also passes all LFV & b->s gamma bounds
        res_min = self.t3b["benchmarks"]["BM-LR"]["PS1_EW_min"]
        self.assertTrue(res_min["vector_leptoquark_X_decays"]["pass_KL_mue_fitted"])
        self.assertTrue(res_min["charged_lepton_fv_1loop"]["pass_mu_egamma_MEGII_2024"])
        self.assertTrue(res_min["b_to_s_gamma_1loop"]["pass_b_to_s_gamma"])

    def test_t3c_upgraded_leptogenesis_dmpt_bbn_and_bare_dm_nogo(self):
        for name in ("BM-GUT", "BM-LOW"):
            u = self.t3c["upgraded_resonant_leptogenesis"][name]
            th = u["thermal_masses_at_M1"]
            self.assertGreater(th["z_threshold_N_to_lH_open"], 0.4)
            self.assertGreater(th["S_s_over_D_at_z1"], 0.0)
            self.assertGreater(th["S_t_over_D_at_z1"], 0.0)

            at_p4 = u["at_phase4_deltaM"]
            self.assertGreater(at_p4["dmpt_decay_ratio_vs_phase4"], 1.2)
            ref = u["refitted_to_Planck_etaB"]
            self.assertAlmostEqual(ref["eta_B_level2_refit"], ETA_B_OBS, delta=ETA_B_SIGMA)
            self.assertAlmostEqual(ref["eta_B_level3_refit"], ETA_B_OBS, delta=ETA_B_SIGMA)

        dm11 = self.t3c["direct_11ode_quantum_coherence_check"]
        self.assertTrue(dm11["flavor0_same_sign"])
        self.assertLess(dm11["flavor0_rel_diff_direct_vs_steady_state"], 0.10)
        self.assertLess(dm11["total_N_BL_rel_diff_direct_vs_steady_state"], 0.10)
        self.assertLess(dm11["oscillation_source_L_conservation_err"], 1.0e-12)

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


if __name__ == "__main__":
    unittest.main()
