import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))

from verify_phase3_ew_matching import EXP_BOUNDS, PERT_LIMIT  # noqa: E402
from verify_phase4_ew_closure import (  # noqa: E402
    ETA_B_OBS,
    ETA_B_SIGMA,
    EWPO_BOUNDS,
    MH_CENTRAL_GEV,
    UTFIT_DF2_BOUNDS_GEV_M2,
    audit_two_field_global_potential,
    build_phase4_results,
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

    def test_np02_instability_band_and_boundary_minimum_theorem(self):
        band = self.np02["sm_2loop_instability_band"]
        vR_max_c = band["central_PDG_2024_2026"]["vR_max_instability_GeV"]
        vR_max_lo = band["minus_1sigma_vRmax_mt_plus_as_minus"]["vR_max_instability_GeV"]
        vR_max_hi = band["plus_1sigma_vRmax_mt_minus_as_plus"]["vR_max_instability_GeV"]
        self.assertGreater(vR_max_c, 1.0e10)
        self.assertLess(vR_max_c, 1.0e11)
        self.assertLess(vR_max_lo, vR_max_c)
        self.assertGreater(vR_max_hi, vR_max_c)

        # Independent analytic check of the exact boundary-minimum theorem:
        # V(x_*, 0) - V(0, r_0) = (lam_eff r_0^2 / lam_H_UV) * lam_H_SM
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

        unb_case = audit_two_field_global_potential(-0.010, -0.50, 0.0165)
        self.assertEqual(unb_case["stability_classification"], "UNBOUNDED_BELOW")
        self.assertFalse(unb_case["strictly_copositive"])

    def test_np02_positive_portal_benchmarks_rge_and_coleman_weinberg(self):
        p_bms = self.np02["positive_portal_benchmarks"]
        for name in ("BM-LOW", "BM-GUT"):
            b = p_bms[name]
            self.assertTrue(b["all_17op_portal_couplings_perturbative"])
            self.assertEqual(b["two_field_global_potential"]["stability_classification"], "ABSOLUTELY_GLOBALLY_STABLE")
            self.assertTrue(b["uv_portal_rge_to_MPl"]["perturbative_to_MPl"])
            self.assertTrue(b["uv_portal_rge_to_MPl"]["remains_copositive_to_MPl"])
            self.assertTrue(b["coleman_weinberg_1loop"]["all_rays_positive_at_10vR_fixed_mu"])
            self.assertTrue(b["coleman_weinberg_1loop"]["all_rays_positive_at_10vR_RG_improved"])
            self.assertEqual(b["coleman_weinberg_1loop"]["scalar_dof_counted"], 188)
            self.assertEqual(b["coleman_weinberg_1loop"]["vector_dof_counted"], 21)

        b_lr = p_bms["BM-LR"]
        self.assertEqual(b_lr["two_field_global_potential"]["stability_classification"], "BOUNDED_BELOW_METASTABLE")
        self.assertTrue(b_lr["two_field_global_potential"]["cosmologically_long_lived_SE_gt_400"])
        self.assertTrue(b_lr["uv_portal_rge_to_MPl"]["perturbative_to_MPl"])
        self.assertEqual(
            self.np02["BM_LR_positive_portal_at_minus2sigma_mt"]["stability_classification"],
            "ABSOLUTELY_GLOBALLY_STABLE",
        )
        # Confirm Phase 3's negative-portal BM-LR fails both boundedness and perturbativity
        neg = self.np02["BM_LR_negative_portal_phase3_audit"]
        self.assertEqual(neg["two_field_global_potential"]["stability_classification"], "UNBOUNDED_BELOW")
        self.assertFalse(neg["two_field_global_potential"]["lambda_H_UV_perturbative_at_vR"])
        self.assertTrue(neg["uv_portal_rge_to_MPl"]["immediately_nonperturbative_at_vR"])

    def test_pert01_ew_broken_188x188_hessian_12_goldstones_and_21x21_gauge(self):
        self.assertLess(self.pert01["V_bi4_gauge_invariance_max_rel_err"], 1.0e-13)
        self.assertLess(verify_quartic_bi_gauge_invariance(seed=77777, trials=3), 1.0e-13)

        # Direct raw unrotated 188x188 verification at Probe-1e5 and BM-LOW
        for entry in (self.pert01["well_conditioned_probe_1e5_GeV"], self.pert01["benchmarks"]["BM-LOW"]):
            raw = entry["raw_188x188_verification"]
            self.assertEqual(raw["hessian_shape"], [188, 188])
            self.assertEqual(raw["broken_gauge_orbit_rank"], 12)
            self.assertLess(raw["goldstone_orbit_residual_over_vR2"], 1.0e-13)
            self.assertEqual(raw["goldstone_count_raw"], 12)
            self.assertAlmostEqual(raw["physical_higgs_mass_raw_GeV"], MH_CENTRAL_GEV, delta=0.05)
            self.assertEqual(raw["heavy_positive_mode_count_raw"], 175)
            self.assertTrue(raw["zero_tachyons_raw"])

        # Exact Schur-complement & 21x21 gauge spectrum across all 3 benchmarks
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            bm = self.pert01["benchmarks"][name]
            self.assertLess(bm["stationarity_max_rel_err"], 1.0e-12)
            sc = bm["schur_complement_spectrum"]
            self.assertAlmostEqual(sc["physical_higgs_mass_GeV"], MH_CENTRAL_GEV, delta=1.0e-3)
            self.assertLess(abs(sc["neutral_EW_goldstone_eval_GeV2"]), 1.0e-8)
            self.assertEqual(sc["goldstone_count_total"], 12)
            self.assertEqual(sc["heavy_positive_mode_count"], 175)
            g21 = bm["gauge_21x21_spectrum"]
            self.assertEqual(g21["massless_count_gluons_plus_photon"], 9)
            self.assertEqual(len(g21["heavy_gauge_masses_GeV"]), 9)
            self.assertLess(g21["xi_LR_rel_err"], 1.0e-10)
            self.assertLess(abs(g21["M_W_GeV"] - g21["M_W_SM_tree_GeV"]) / g21["M_W_SM_tree_GeV"], 1.0e-6)
            self.assertLess(abs(g21["M_Z_GeV"] - g21["M_Z_SM_tree_GeV"]) / g21["M_Z_SM_tree_GeV"], 1.0e-6)

    def test_lab02_smeft_df2_wr_zr_ewpo_and_nnbar_matching(self):
        bms = self.lab02["benchmarks"]
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            bm = bms[name]
            df2 = bm["DF2_PS1_EW_gen"]
            self.assertLess(df2["Z_R_tree_FCNC_GIM_residual"], 1.0e-14)
            self.assertTrue(df2["bounds_pass"]["all_DF2_pass_at_vR"])
            self.assertTrue(df2["bounds_pass"]["all_DF2_pass_conservative_low"])
            self.assertLess(abs(df2["K0_K0bar"]["C4_low_GeV_m2"][1]), UTFIT_DF2_BOUNDS_GEV_M2["K_Im_C4"])
            self.assertLess(df2["W_L_W_R_box_abs_C5_K_GeV_m2"], UTFIT_DF2_BOUNDS_GEV_M2["K_Im_C5"])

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
            self.assertTrue(nn["pass_at_lam4_1"])
            self.assertGreater(nn["tau_nnbar_at_lam4_1_s"], EXP_BOUNDS["tau_nnbar_s_90CL"])

        # PS1-EW-min at BM-LR also passes all DF2 & n-nbar bounds
        self.assertTrue(bms["BM-LR"]["DF2_PS1_EW_min"]["bounds_pass"]["all_DF2_pass_conservative_low"])
        self.assertTrue(bms["BM-LR"]["nnbar_d9_PS1_EW_min"]["pass_at_lam4_1"])

    def test_cos01_boltzmann_ode_benchmarks_shortfall_and_resonant_witnesses(self):
        # Independent BDP benchmark checks: weak washout thermal -> kappa_f ~ 1; strong washout K=50 -> independent of init
        weak = solve_boltzmann_unflavored(0.05, -1.0e-6, thermal_init=True)
        self.assertGreater(weak["kappa_f"], 0.95)
        self.assertLess(weak["kappa_f"], 1.01)
        strong_th = solve_boltzmann_unflavored(50.0, -1.0e-6, thermal_init=True)
        strong_0 = solve_boltzmann_unflavored(50.0, -1.0e-6, thermal_init=False)
        self.assertLess(abs(strong_th["kappa_f"] - strong_0["kappa_f"]) / strong_th["kappa_f"], 1.0e-3)

        # Vanilla hierarchical shortfalls & exact flavored sum rule
        van = self.cos01["vanilla_hierarchical_boltzmann"]
        for k, entry in van.items():
            self.assertLess(entry["flavored_CP_asymmetries"]["sum_rule_rel_err"], 1.0e-12)
        self.assertFalse(van["BM-GUT (PS1-EW-gen)"]["unflavored_reaches_obs_etaB"])
        self.assertFalse(van["BM-LOW (PS1-EW-gen)"]["unflavored_reaches_obs_etaB"])

        # Resonant PS1-EW-gen witnesses hit Planck eta_B (in active 3-flavor regime) with T_rh < v_R and full SM+PMNS closure
        for name in ("BM-GUT", "BM-LOW"):
            w = self.cos01["resonant_leptogenesis_witnesses"][name]
            self.assertTrue(w["eta_B_matches_Planck_within_1sigma"])
            self.assertAlmostEqual(w["eta_B_boltzmann_3flavor"], ETA_B_OBS, delta=ETA_B_SIGMA)
            self.assertTrue(w["monopole_string_safe_Trh_window"]["T_rh_strictly_below_vR"])
            self.assertTrue(w["all_yukawas_perturbative"])
            self.assertLess(max(w["yukawa_spectral_norms"].values()), PERT_LIMIT)
            self.assertLess(w["direct_2x2_contraction_rel_err"], 1.0e-11)
            self.assertLess(w["pmns_roundtrip_max_rel_err"], 1.0e-11)

        # Dark matter honestly kept OPEN
        self.assertIn("OPEN", self.cos01["dark_matter_status"])


if __name__ == "__main__":
    unittest.main()
