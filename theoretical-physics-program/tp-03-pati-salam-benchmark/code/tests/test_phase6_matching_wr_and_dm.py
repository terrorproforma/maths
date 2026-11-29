import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))

from verify_phase4_ew_closure import ETA_B_OBS, ETA_B_SIGMA  # noqa: E402
from verify_phase6_matching_wr_and_dm import (  # noqa: E402
    BR_H_INV_BOUND_95CL,
    OMEGA_DM_OBS,
    OMEGA_DM_SIGMA,
    B0_R_zero,
    build_phase6_results,
    dB0_dp2_zero,
    f3_WR_phase_space,
    lz_2024_si_bound_cm2,
    sigma_hat_WR_1chg,
    sigmav_real_scalar_S,
    solve_boltzmann_freezeout_ode,
)


class Phase6MatchingWRAndDMTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = build_phase6_results()
        cls.checks = cls.result["checks"]
        cls.t4a = cls.result["target_4a_higgs_wf_matching_and_rg_invariance"]
        cls.t4b = cls.result["target_4b_full_WR_gauge_transport_leptogenesis"]
        cls.t4c = cls.result["target_4c_dark_matter_extensions"]

    def test_all_phase6_master_checks_pass(self):
        failed = [k for k, v in self.checks.items() if not v]
        self.assertEqual(failed, [], f"Failed Phase 6 checks: {failed}")
        self.assertTrue(self.result["all_pass"])

    def test_t4a_smooth_passarino_veltman_loop_functions(self):
        # Exact limits & symmetry with ZERO 0/0 singularities across Taylor boundaries
        M2 = 2.5
        self.assertAlmostEqual(dB0_dp2_zero(M2, M2), 1.0 / (6.0 * M2), places=13)
        self.assertAlmostEqual(dB0_dp2_zero(0.0, M2), 0.5 / M2, places=13)
        self.assertAlmostEqual(dB0_dp2_zero(M2, 0.0), 0.5 / M2, places=13)
        self.assertAlmostEqual(dB0_dp2_zero(0.3, 1.7), dB0_dp2_zero(1.7, 0.3), places=13)
        # Continuity across |r - 1| = 1e-2 Taylor boundary (1e-11 step isolates jump from slope)
        self.assertAlmostEqual(dB0_dp2_zero(M2 * (0.99 + 1.0e-11), M2), dB0_dp2_zero(M2 * (0.99 - 1.0e-11), M2), delta=1.0e-10)
        self.assertAlmostEqual(dB0_dp2_zero(M2 * (1.01 - 1.0e-11), M2), dB0_dp2_zero(M2 * (1.01 + 1.0e-11), M2), delta=1.0e-10)

        # B0_R_zero exact limits, symmetry, and Taylor boundary continuity
        mu2 = 1.0
        self.assertAlmostEqual(B0_R_zero(M2, M2, mu2), -math.log(M2 / mu2), places=13)
        self.assertAlmostEqual(B0_R_zero(0.0, M2, mu2), 1.0 - math.log(M2 / mu2), places=13)
        self.assertAlmostEqual(B0_R_zero(0.4, 2.1, mu2), B0_R_zero(2.1, 0.4, mu2), places=13)
        self.assertAlmostEqual(B0_R_zero(M2 * (0.999 + 1.0e-11), M2, mu2), B0_R_zero(M2 * (0.999 - 1.0e-11), M2, mu2), delta=1.0e-9)
        self.assertAlmostEqual(B0_R_zero(M2 * (1.001 - 1.0e-11), M2, mu2), B0_R_zero(M2 * (1.001 + 1.0e-11), M2, mu2), delta=1.0e-9)

    def test_t4a_ward_identity_casimir_and_rg_scale_invariance(self):
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            bm = self.t4a["benchmarks"][name]
            ids = bm["exact_identities_verification"]
            self.assertLess(ids["V3_cubic_symmetry_err"], 1.0e-14)
            self.assertLess(ids["V3_cubic_fd_convergence_err"], 1.0e-9)
            self.assertLess(ids["V3_light_light_max_abs"], 1.0e-14)
            self.assertLess(ids["V_hh_sigma_vs_lam_hDelta_err"], 1.0e-12)
            self.assertLess(ids["goldstone_ward_identity_9x188_max_err"], 1.0e-14)
            self.assertLess(ids["heavy_gauge_casimir_sum_rule_err"], 1.0e-14)
            self.assertLess(ids["light_gauge_casimir_sum_rule_err"], 1.0e-14)
            self.assertLess(ids["dZ_gauge_lnmu_slope_vs_2gamma_err"], 1.0e-13)
            self.assertLess(ids["dZ_NR_lnmu_slope_vs_2gamma_err"], 1.0e-13)
            self.assertLess(ids["light_scalar_STr_vs_EFT_24lam2_err"], 1.0e-11)
            self.assertLess(ids["light_vector_STr_vs_EFT_gauge_box_err"], 1.0e-11)

            # Scalar dZ_H must exceed the analytic h-sigma subcomponent (positive Goldstone/heavy loops)
            dz = bm["delta_Z_H_at_mu_eq_vR"]
            self.assertGreater(dz["scalar_total"], dz["scalar_analytic_h_sigma_subcomponent"])
            self.assertLess(dz["heavy_gauge_landau_xi0"], 0.0)

            # Ultimate 1-loop RG-scale-invariance check across mu in [0.1 v_R, 2 v_R]
            rg = bm["rg_scale_invariance_proof"]
            self.assertLess(rg["slope_matching_err"], 1.0e-6)
            self.assertGreater(rg["scale_cancellation_suppression_factor"], 100.0)
            self.assertLess(rg["reconstructed_lam_H_EFT_max_O2loop_residual_0p1_to_2vR"], 5.0e-3)

        # BM-GUT stability window sanity checks
        stab = self.t4a["higgs_stability_window_1loop_matched"]
        self.assertGreater(stab["eft_stability_vR_max_central_GeV"], 2.0e10)
        self.assertLess(stab["eft_stability_vR_max_central_GeV"], 5.0e10)
        self.assertGreater(stab["eft_stability_vR_max_minus2sigma_GeV"], 4.0e13)
        self.assertTrue(stab["BM_GUT_at_mu_eq_vR_breakdown"]["lam_bi_remains_positive_at_vR"])
        self.assertIn("2-loop matching", stab["honest_stability_scope_note"])

    def test_t4b_WR_asymptotics_and_resonant_leptogenesis_transport(self):
        # Smooth continuity of t2 Taylor series across a/b = 1e-2 boundary
        M_WR = 1.0e6
        M_N = 1.0e4
        g2R = 0.6
        Gam_WR = (g2R**2) * M_WR / (4.0 * math.pi)
        s_lo = M_N**2 + 0.009999 * (M_WR**2)
        s_hi = M_N**2 + 0.010001 * (M_WR**2)
        _, _, t2_lo = sigma_hat_WR_1chg(s_lo, M_N, M_WR, g2R, Gam_WR)
        _, _, t2_hi = sigma_hat_WR_1chg(s_hi, M_N, M_WR, g2R, Gam_WR)
        self.assertAlmostEqual(t2_lo / t2_hi, 1.0, places=3)

        # 3-body phase space exact monotonicity & r=0 limit
        self.assertAlmostEqual(f3_WR_phase_space(0.0), 1.0, places=12)
        self.assertGreater(f3_WR_phase_space(0.1), 1.06)

        # Master asymptotics verification
        asym = self.t4b["WR_rate_asymptotics_verification"]
        self.assertAlmostEqual(asym["fermi_limit_gs_num_over_analytic"], 1.0, delta=5.0e-3)
        self.assertAlmostEqual(asym["fermi_limit_t1_over_s_expected_3"], 3.0, delta=1.0e-2)
        self.assertAlmostEqual(asym["fermi_limit_t2_over_s_expected_1"], 1.0, delta=5.0e-3)
        self.assertAlmostEqual(asym["fermi_limit_T8_scaling_ratio"], 1.0, delta=5.0e-3)
        self.assertAlmostEqual(asym["narrow_width_pole_num_over_analytic"], 1.0, delta=1.0e-2)
        self.assertLess(asym["f3_3body_phase_space_err_at_r1e3"], 1.0e-10)

        # BM-GUT: modest O(5%) shift from high-T 2-to-2 W_R scattering, clean Planck refit
        gut = self.t4b["benchmarks"]["BM-GUT"]
        self.assertLess(abs(gut["at_phase4_deltaM"]["WR_pct_shift"]), 10.0)
        self.assertTrue(gut["resonant_peak_and_refit_with_WR"]["can_reproduce_Planck_eta_B"])
        self.assertAlmostEqual(
            gut["resonant_peak_and_refit_with_WR"]["eta_B_refit_with_WR"], ETA_B_OBS, delta=ETA_B_SIGMA
        )

        # BM-LOW: strong >100x suppression at fixed delta_M, yet STILL hits Planck after resonant refit!
        low = self.t4b["benchmarks"]["BM-LOW"]
        self.assertGreater(low["at_phase4_deltaM"]["WR_suppression_factor"], 100.0)
        self.assertTrue(low["resonant_peak_and_refit_with_WR"]["can_reproduce_Planck_eta_B"])
        self.assertAlmostEqual(
            low["resonant_peak_and_refit_with_WR"]["eta_B_refit_with_WR"], ETA_B_OBS, delta=ETA_B_SIGMA
        )

        # Concrete v_R^{min, lepto} floor on M_1/v_R = 0.02 slice and M_1/v_R = 0.01 relief
        scan = self.t4b["vR_min_lepto_scan_M1_eq_0p02_vR"]
        self.assertIsNotNone(scan["vR_min_lepto_GeV_at_M1_0p02vR"])
        self.assertGreater(scan["vR_min_lepto_GeV_at_M1_0p02vR"], 1.5e6)
        self.assertLess(scan["vR_min_lepto_GeV_at_M1_0p02vR"], 1.0e7)
        self.assertTrue(scan["smaller_M1_ratio_check_at_3p5e6_M1_0p01vR"]["viable_for_Planck_eta_B"])

    def test_t4c_candidate_A_SigmaL_stability_freezeout_and_unification(self):
        ca = self.t4c["candidate_A_SigmaL_1_3_1"]
        self.assertTrue(ca["gauge_stability_and_anomalies"]["exact_all_orders_gauge_stability_without_adhoc_Z2"])
        self.assertEqual(ca["gauge_stability_and_anomalies"]["witten_SU2L_index_mod2"], 0)
        self.assertGreater(ca["electroweak_mass_splitting"]["Delta_M_1loop_MeV"], 160.0)
        self.assertLess(ca["electroweak_mass_splitting"]["Delta_M_1loop_MeV"], 172.0)
        self.assertTrue(ca["electroweak_mass_splitting"]["exceeds_charged_pion_mass"])

        fo = ca["thermal_freezeout_boltzmann_ODE"]
        self.assertAlmostEqual(fo["Omega_h2_perturbative"], OMEGA_DM_OBS, delta=OMEGA_DM_SIGMA)
        self.assertAlmostEqual(fo["Omega_h2_sommerfeld_calibrated"], OMEGA_DM_OBS, delta=OMEGA_DM_SIGMA)
        self.assertGreater(fo["M_Sigma_perturbative_GeV"], 2000.0)
        self.assertLess(fo["M_Sigma_perturbative_GeV"], 2700.0)
        self.assertGreater(fo["M_Sigma_sommerfeld_calibrated_GeV"], 2600.0)
        self.assertLess(fo["M_Sigma_sommerfeld_calibrated_GeV"], 3200.0)

        exp = ca["experimental_constraints"]
        self.assertTrue(exp["pass_LZ_2024"])
        self.assertGreater(exp["LZ_2024_safety_margin"], 5.0)
        self.assertTrue(exp["pass_LHC_disappearing_track_660GeV"])
        self.assertIn("H.E.S.S.", exp["indirect_gamma_ray_status"])

        # Honest unification finding: Sigma_L breaks BM-GUT SO(10) triple unification
        unif = ca["two_loop_gauge_unification_impact"]
        self.assertFalse(unif["preserves_SO10_BM_GUT_triple_unification"])
        self.assertLess(unif["max_M_g4_eq_g2L_GeV"], 1.0e15)
        self.assertGreater(unif["min_abs_g2R_minus_g2L_at_crossing"], 0.04)

    def test_t4c_candidate_B_real_scalar_S_freezeout_LZ2024_and_unification(self):
        # Independent Boltzmann ODE accuracy check against standard WIMP relic density scaling
        # (s-wave <sigma v> = 2.2e-26 cm^3/s = 1.88e-9 GeV^-2 at M = 100 GeV, g=1 -> Omega h^2 ~ 0.12)
        om_std, _, xf_std = solve_boltzmann_freezeout_ode(100.0, 1.0, lambda x: 1.88e-9, g_star=86.25)
        self.assertGreater(om_std, 0.09)
        self.assertLess(om_std, 0.15)
        self.assertGreater(xf_std, 18.0)
        self.assertLess(xf_std, 30.0)

        # LZ 2024 bound sanity checks
        self.assertAlmostEqual(lz_2024_si_bound_cm2(40.0), 2.2e-48, delta=1.0e-49)
        self.assertGreater(lz_2024_si_bound_cm2(3000.0), 1.5e-46)

        cb = self.t4c["candidate_B_real_scalar_S_1_1_1"]
        self.assertAlmostEqual(cb["O4_goldstone_equivalence_high_mass_ratio"], 1.0, delta=0.02)
        self.assertTrue(cb["gauge_unification_impact"]["preserves_SO10_BM_GUT_triple_unification"])

        res = cb["higgs_resonance_benchmark"]
        self.assertAlmostEqual(res["Omega_h2"], OMEGA_DM_OBS, delta=OMEGA_DM_SIGMA)
        self.assertTrue(res["pass_LZ_2024"])
        self.assertGreater(res["LZ_2024_safety_margin"], 10.0)
        self.assertTrue(res["pass_Higgs_invisible_0p107"])
        self.assertLess(res["BR_h_to_inv"], 1.0e-3)
        self.assertTrue(res["pass_Fermi_LAT_dSph"])
        self.assertGreater(res["Delta_beta_lam_H_positive"], 0.0)

        # High-mass perturbative thermal window [500 GeV, 10 TeV] is excluded by LZ 2024
        for row in cb["high_mass_LZ2024_exclusion_scan"]:
            self.assertFalse(row["pass_LZ_2024"])
            self.assertGreater(row["ratio_over_LZ_2024"], 1.0)

        # Also check sigmav_real_scalar_S vanishes at threshold
        self.assertEqual(sigmav_real_scalar_S(4.0 * 100.0**2, 100.0, 0.1), 0.0)


if __name__ == "__main__":
    unittest.main()
