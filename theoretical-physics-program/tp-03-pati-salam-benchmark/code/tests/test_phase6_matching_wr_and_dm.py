import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))

from verify_phase3_ew_matching import V_EW_GEV  # noqa: E402
from verify_phase4_ew_closure import ETA_B_OBS, ETA_B_SIGMA, MH_CENTRAL_GEV  # noqa: E402
from verify_phase6_matching_wr_and_dm import (  # noqa: E402
    BENEKE_WINO_BORN_GEV,
    BENEKE_WINO_NLO_SOMMERFELD_GEV,
    GAMMA_H_SM_GEV,
    OMEGA_DM_OBS,
    OMEGA_DM_SIGMA,
    B0_R_zero,
    _gamma_h_star_SM,
    build_phase6_results,
    dB0_dp2_zero,
    f3_WR_phase_space,
    lz_2024_si_bound_cm2,
    sigma_hat_WR_1chg,
    sigmav_real_scalar_S,
    solve_boltzmann_freezeout_ode,
    solve_spectator_chemical_potentials,
    wr_channel_washout_terms,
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
        self.assertAlmostEqual(dB0_dp2_zero(M2 * (0.99 + 1.0e-11), M2), dB0_dp2_zero(M2 * (0.99 - 1.0e-11), M2), delta=1.0e-10)
        self.assertAlmostEqual(dB0_dp2_zero(M2 * (1.01 - 1.0e-11), M2), dB0_dp2_zero(M2 * (1.01 + 1.0e-11), M2), delta=1.0e-10)

        mu2 = 1.0
        self.assertAlmostEqual(B0_R_zero(M2, M2, mu2), -math.log(M2 / mu2), places=13)
        self.assertAlmostEqual(B0_R_zero(0.0, M2, mu2), 1.0 - math.log(M2 / mu2), places=13)
        self.assertAlmostEqual(B0_R_zero(0.4, 2.1, mu2), B0_R_zero(2.1, 0.4, mu2), places=13)
        self.assertAlmostEqual(B0_R_zero(M2 * (0.999 + 1.0e-11), M2, mu2), B0_R_zero(M2 * (0.999 - 1.0e-11), M2, mu2), delta=1.0e-9)
        self.assertAlmostEqual(B0_R_zero(M2 * (1.001 - 1.0e-11), M2, mu2), B0_R_zero(M2 * (1.001 + 1.0e-11), M2, mu2), delta=1.0e-9)

    def test_t4a_bent_valley_neutrino_mD_reproduces_Dnu_shift(self):
        # Verify m_D(h) is evaluated on the exact bent tree valley (h, c(h)) and matches 4 Re(Y_nu^dag D_nu)_ii
        expected_dl = {"BM-LOW": 3.19e-7, "BM-GUT": 7.68e-6, "BM-LR": 5.64e-4}
        expected_beta = {"BM-GUT": -7.27e-6, "BM-LR": -5.34e-4}
        for name in ("BM-LOW", "BM-GUT", "BM-LR"):
            bm = self.t4a["benchmarks"][name]
            self.assertLess(bm["exact_identities_verification"]["Ynu_takagi_basis_consistency_err"], 1.0e-13)
            dnu = bm["bent_valley_neutrino_Dnu_diagnostics"]
            self.assertLess(dnu["x2_coeff_fd_vs_analytic_max_err"], 1.0e-6)
            # Non-zero 4 Re(Y_nu^dag D_nu)_ii shift
            self.assertGreater(max(abs(v) for v in dnu["four_Re_YnuDag_Dnu_diag"]), 1.0e-9)
            # Match independent bent-valley Delta lam^{valley}(v_R) shift within 2%
            self.assertAlmostEqual(dnu["Delta_lam_valley_vR_Dnu_shift_fd"] / expected_dl[name], 1.0, delta=0.02)
            self.assertAlmostEqual(dnu["Delta_lam_valley_vR_Dnu_shift_analytic"] / expected_dl[name], 1.0, delta=0.02)
            if name in expected_beta:
                self.assertAlmostEqual(dnu["beta_jump_Dnu_shift_fd"] / expected_beta[name], 1.0, delta=0.02)
                self.assertAlmostEqual(dnu["beta_jump_Dnu_shift_analytic"] / expected_beta[name], 1.0, delta=0.02)

    def test_t4a_ward_identity_casimir_and_internal_rg_consistency(self):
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

            dz = bm["delta_Z_H_at_mu_eq_vR"]
            self.assertGreater(dz["scalar_total"], dz["scalar_analytic_h_sigma_subcomponent"])
            self.assertLess(dz["heavy_gauge_landau_xi0"], 0.0)
            self.assertIn("Nielsen", dz["gauge_invariance_note"])
            self.assertIn("gauge-dependent", dz["gauge_invariance_note"])

            rg = bm["internal_1loop_rg_consistency_check"]
            self.assertLess(rg["slope_matching_fd_residual"], 1.0e-6)
            self.assertGreater(rg["scale_cancellation_suppression_factor"], 100.0)
            self.assertLess(rg["reconstructed_lam_H_EFT_max_O2loop_residual_0p1_to_2vR"], 5.0e-3)
            self.assertIn("does NOT bound omitted", rg["epistemic_scope_note"])

        stab = self.t4a["higgs_stability_window_1loop_matched"]
        self.assertGreater(stab["eft_stability_vR_max_central_GeV"], 2.0e10)
        self.assertLess(stab["eft_stability_vR_max_central_GeV"], 5.0e10)
        self.assertGreater(stab["eft_stability_vR_max_minus2sigma_GeV"], 4.0e13)
        self.assertTrue(stab["BM_GUT_at_mu_eq_vR_breakdown"]["lam_bi_remains_positive_at_vR"])
        self.assertIn("2-loop matching", stab["honest_stability_scope_note"])

    def test_t4b_spectator_equilibrium_and_distinct_rN_WR_affinities(self):
        # (i) Verify self-consistent 16-species spectator equilibrium equations to machine precision in both regimes
        spec_all = solve_spectator_chemical_potentials(5.0e4)
        self.assertEqual(spec_all["regime"], "all_yukawa")
        self.assertLess(spec_all["equilibrium_and_conservation_max_residual"], 1.0e-12)
        self.assertLess(spec_all["qcd_sphaleron_max_residual"], 1.0e-12)
        self.assertLess(spec_all["phase4_A_eff_consistency_err"], 1.0e-13)
        C_all = spec_all["C_matrix"]
        # In all_yukawa, mu_{e_a} == mu_{l_a} - mu_H and mu_{u_i} - mu_{d_i} == 2 mu_H
        self.assertLess(float(np.max(np.abs(C_all[12:15, :] - (C_all[9:12, :] - C_all[15:16, :])))), 1.0e-14)
        self.assertLess(float(np.max(np.abs((C_all[3:6, :] - C_all[6:9, :]) - 2.0 * C_all[15:16, :]))), 1.0e-14)

        spec_dec = solve_spectator_chemical_potentials(1.0e8)
        self.assertEqual(spec_dec["regime"], "decoupled_1st_gen")
        self.assertLess(spec_dec["equilibrium_and_conservation_max_residual"], 1.0e-12)
        self.assertLess(spec_dec["qcd_sphaleron_max_residual"], 1.0e-12)
        self.assertLess(spec_dec["phase4_A_eff_consistency_err"], 1.0e-13)
        C_dec = spec_dec["C_matrix"]
        # In decoupled_1st_gen, 2nd/3rd gen Yukawas hold, while e_1 and u_1 - d_1 are NOT locked to SM Yukawas!
        self.assertLess(float(np.max(np.abs(C_dec[13:15, :] - (C_dec[10:12, :] - C_dec[15:16, :])))), 1.0e-14)
        self.assertGreater(float(np.max(np.abs(C_dec[12, :3] - (C_dec[9, :3] - C_dec[15, :3])))), 0.1)
        self.assertGreater(float(np.max(np.abs((C_dec[3, :3] - C_dec[6, :3]) - 2.0 * C_dec[15, :3]))), 0.05)

        # (ii) Verify the 3 W_R scattering channels carry the EXACT distinct r_N-weighted linearized affinities!
        mu_test = np.linspace(-0.7, 1.3, 16)
        pR_test = np.array([0.5, 0.3, 0.2], dtype=np.float64)
        n_eq = 0.42
        D_WR, S_s, S_t1, S_t2 = 1.7, 2.3, 3.1, 1.9
        mu_e = mu_test[12:15]
        bar_u = float(np.mean(mu_test[3:6]))
        bar_d = float(np.mean(mu_test[6:9]))

        for r_N in (0.25, 1.0, 2.7):
            n_N = r_N * n_eq
            w_3b, w_s, w_t1, w_t2 = wr_channel_washout_terms(n_N, n_eq, mu_test, D_WR, S_s, S_t1, S_t2, pR_test, "avg")
            exp_3b = pR_test * (0.5 * D_WR * n_eq * 2.0 * (mu_e + bar_u - bar_d))
            exp_s = pR_test * (S_s * n_eq * 2.0 * (r_N * mu_e + bar_u - bar_d))
            exp_t1 = pR_test * (S_t1 * n_eq * 2.0 * (mu_e - bar_d + r_N * bar_u))
            exp_t2 = pR_test * (S_t2 * n_eq * 2.0 * (mu_e + bar_u - r_N * bar_d))
            self.assertLess(float(np.max(np.abs(w_3b - exp_3b))), 1.0e-14)
            self.assertLess(float(np.max(np.abs(w_s - exp_s))), 1.0e-14)
            self.assertLess(float(np.max(np.abs(w_t1 - exp_t1))), 1.0e-14)
            self.assertLess(float(np.max(np.abs(w_t2 - exp_t2))), 1.0e-14)
            # Normalized affinities must differ strictly away from r_N = 1 and coincide at r_N = 1
            aff_s = w_s / (pR_test * S_s * n_eq * 2.0)
            aff_t1 = w_t1 / (pR_test * S_t1 * n_eq * 2.0)
            aff_t2 = w_t2 / (pR_test * S_t2 * n_eq * 2.0)
            if r_N == 1.0:
                self.assertLess(float(np.max(np.abs(aff_s - aff_t1))), 1.0e-14)
                self.assertLess(float(np.max(np.abs(aff_s - aff_t2))), 1.0e-14)
            else:
                self.assertLess(float(np.max(np.abs((aff_s - aff_t1) - (r_N - 1.0) * (mu_e - bar_u)))), 1.0e-14)
                self.assertLess(float(np.max(np.abs((aff_t1 - aff_t2) - (r_N - 1.0) * (bar_u + bar_d)))), 1.0e-14)
                self.assertGreater(float(np.max(np.abs(aff_s - aff_t1))), 0.1)
                self.assertGreater(float(np.max(np.abs(aff_t1 - aff_t2))), 0.01)

    def test_t4b_WR_asymptotics_pole_width_and_resonant_leptogenesis_transport(self):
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

        self.assertAlmostEqual(f3_WR_phase_space(0.0), 1.0, places=12)
        self.assertGreater(f3_WR_phase_space(0.1), 1.06)

        asym = self.t4b["WR_rate_asymptotics_verification"]
        self.assertAlmostEqual(asym["fermi_limit_gs_num_over_analytic"], 1.0, delta=5.0e-3)
        self.assertAlmostEqual(asym["fermi_limit_t1_over_s_expected_3"], 3.0, delta=1.0e-2)
        self.assertAlmostEqual(asym["fermi_limit_t2_over_s_expected_1"], 1.0, delta=5.0e-3)
        self.assertAlmostEqual(asym["fermi_limit_T8_scaling_ratio"], 1.0, delta=5.0e-3)
        self.assertAlmostEqual(asym["narrow_width_pole_num_over_analytic"], 1.0, delta=1.0e-2)
        self.assertLess(asym["f3_3body_phase_space_err_at_r1e3"], 1.0e-10)

        # Verify actual 3-generation (M_1, M_2, M_3) W_R widths (3.944e7 GeV at BM-GUT, 4.121e4 GeV at BM-LOW)
        gut = self.t4b["benchmarks"]["BM-GUT"]
        low = self.t4b["benchmarks"]["BM-LOW"]
        self.assertAlmostEqual(gut["Gamma_WR_GeV"] / 3.944e7, 1.0, delta=2.0e-3)
        self.assertAlmostEqual(low["Gamma_WR_GeV"] / 4.121e4, 1.0, delta=2.0e-3)

        # BM-GUT: modest shift, clean Planck refit under both vacuum and thermal-damped regulators
        self.assertLess(abs(gut["at_phase4_deltaM"]["WR_pct_shift"]), 10.0)
        self.assertAlmostEqual(
            gut["resonant_peak_and_refit_with_WR_vacuum_reg"]["eta_B_refit_with_WR"], ETA_B_OBS, delta=ETA_B_SIGMA
        )
        self.assertAlmostEqual(
            gut["resonant_peak_and_refit_with_WR_thermal_damped_reg"]["eta_B_refit_with_WR"], ETA_B_OBS, delta=ETA_B_SIGMA
        )

        # BM-LOW: thermal gauge-scattering damping exceeds vacuum width at z=5 and lowers resonant peak headroom
        self.assertGreater(low["Gamma_WR_scat_at_z5_GeV"], low["Gamma_vac_total_N1_GeV"])
        self.assertGreater(low["at_phase4_deltaM"]["WR_suppression_factor"], 20.0)
        self.assertLess(
            low["resonant_peak_and_refit_with_WR_thermal_damped_reg"]["max_achievable_eta_B_with_WR"],
            low["resonant_peak_and_refit_with_WR_vacuum_reg"]["max_achievable_eta_B_with_WR"],
        )
        self.assertAlmostEqual(
            low["resonant_peak_and_refit_with_WR_vacuum_reg"]["eta_B_refit_with_WR"], ETA_B_OBS, delta=ETA_B_SIGMA
        )
        self.assertAlmostEqual(
            low["resonant_peak_and_refit_with_WR_thermal_damped_reg"]["eta_B_refit_with_WR"], ETA_B_OBS, delta=ETA_B_SIGMA
        )

        # Concrete v_R^{min, lepto} floors under both regulators + M_1/v_R = 0.01 relief
        scan = self.t4b["vR_min_lepto_scan_M1_eq_0p02_vR"]
        v_vac = scan["vR_min_lepto_GeV_vacuum_reg"]
        v_td = scan["vR_min_lepto_GeV_thermal_damped_reg"]
        self.assertIsNotNone(v_vac)
        self.assertIsNotNone(v_td)
        self.assertGreater(v_vac, 1.5e6)
        self.assertLess(v_vac, 1.0e7)
        self.assertGreaterEqual(v_td, v_vac)
        self.assertTrue(scan["smaller_M1_ratio_check_at_3p5e6_M1_0p01vR"]["viable_vacuum_reg"])
        self.assertTrue(scan["smaller_M1_ratio_check_at_3p5e6_M1_0p01vR"]["viable_thermal_damped_reg"])

    def test_t4c_smooth_higgs_width_continuity_and_threshold_limit(self):
        # Verify PDG 4.07 MeV calibration at m_h = 125.20 GeV
        self.assertAlmostEqual(_gamma_h_star_SM(MH_CENTRAL_GEV), GAMMA_H_SM_GEV, delta=1.0e-5)

        # Verify smooth continuity (< 1% jump across delta_m = 1e-3 GeV) everywhere on [10, 20000] GeV,
        # explicitly including 10.0 GeV (spline join), 140.2 GeV (old discontinuity), 2 M_W, 2 M_Z, 2 m_t, and 1000 GeV!
        check_masses = list(np.geomspace(10.0, 20000.0, 200)) + [10.0, 125.2, 140.2, 160.74, 182.38, 345.14, 1000.0]
        for m in check_masses:
            g_lo = _gamma_h_star_SM(m - 1.0e-3)
            g_hi = _gamma_h_star_SM(m + 1.0e-3)
            self.assertLess(abs(g_hi / g_lo - 1.0), 0.01, f"Discontinuity in Gamma_h* near m={m} GeV")
        self.assertGreater(_gamma_h_star_SM(10.0), 0.0)
        self.assertAlmostEqual(_gamma_h_star_SM(10.0) / _gamma_h_star_SM(10.0 + 1.0e-6), 1.0, delta=1.0e-4)

        # Verify sigmav_real_scalar_S is zero strictly below threshold and hits true finite s-wave limit AT threshold!
        mS_t, lam_t = 100.0, 0.1
        self.assertEqual(sigmav_real_scalar_S(4.0 * (mS_t**2) * (1.0 - 1.0e-9), mS_t, lam_t), 0.0)
        sv_thr = sigmav_real_scalar_S(4.0 * (mS_t**2), mS_t, lam_t)
        sv_above = sigmav_real_scalar_S(4.0 * (mS_t**2) * (1.0 + 1.0e-8), mS_t, lam_t)
        self.assertGreater(sv_thr, 0.0)
        self.assertAlmostEqual(sv_thr / sv_above, 1.0, delta=1.0e-4)

        # Verify exact SS -> hh t+u amplitude 2 A / (A^2 - B^2 cos^2 theta) at threshold m_S = 200 GeV (B = 0):
        # At s = 4 m_S^2, A = 2 m_S^2 - m_h^2, B = 0, so M_hh = -lam_HS * (1 + 3 m_h^2/(s - m_h^2) - 2 lam_HS v^2 / A)
        mS_hh, lam_hh = 200.0, 0.4
        s_hh = 4.0 * (mS_hh**2)
        bh = math.sqrt(1.0 - 4.0 * (MH_CENTRAL_GEV**2) / s_hh)
        A_hh = 0.5 * s_hh - MH_CENTRAL_GEV**2
        M_hh_exact = -lam_hh * (1.0 + 3.0 * (MH_CENTRAL_GEV**2) / (s_hh - MH_CENTRAL_GEV**2) - 2.0 * lam_hh * (V_EW_GEV**2) / A_hh)
        sv_hh_exact = bh * (M_hh_exact**2) / (16.0 * math.pi * s_hh)
        sq_s_hh = math.sqrt(s_hh)
        sv_sm_exact = (2.0 * (lam_hh**2) * (V_EW_GEV**2) / sq_s_hh) * _gamma_h_star_SM(sq_s_hh) / (
            ((s_hh - MH_CENTRAL_GEV**2) ** 2) + ((MH_CENTRAL_GEV * GAMMA_H_SM_GEV) ** 2)
        )
        self.assertAlmostEqual(sigmav_real_scalar_S(s_hh, mS_hh, lam_hh), sv_sm_exact + sv_hh_exact, places=14)

    def test_t4c_candidate_A_SigmaL_stability_freezeout_and_unification(self):
        ca = self.t4c["candidate_A_SigmaL_1_3_1"]
        self.assertTrue(ca["gauge_stability_and_anomalies"]["exact_all_orders_gauge_stability_without_adhoc_Z2"])
        self.assertEqual(ca["gauge_stability_and_anomalies"]["witten_SU2L_index_mod2"], 0)
        self.assertGreater(ca["electroweak_mass_splitting"]["Delta_M_1loop_MeV"], 160.0)
        self.assertLess(ca["electroweak_mass_splitting"]["Delta_M_1loop_MeV"], 172.0)
        self.assertTrue(ca["electroweak_mass_splitting"]["exceeds_charged_pion_mass"])

        fo = ca["thermal_freezeout_boltzmann_ODE"]
        self.assertAlmostEqual(fo["Omega_h2_born_swave_ODE"], OMEGA_DM_OBS, delta=OMEGA_DM_SIGMA)
        self.assertLess(fo["omega_tail_convergence_rel_err_1e4_vs_1e5"], 1.0e-4)
        self.assertGreater(fo["M_Sigma_born_swave_ODE_GeV"], 2000.0)
        self.assertLess(fo["M_Sigma_born_swave_ODE_GeV"], 2700.0)
        self.assertEqual(fo["literature_Beneke2020_Born_GeV"], BENEKE_WINO_BORN_GEV)
        self.assertEqual(fo["literature_Beneke2020_NLO_Sommerfeld_GeV"], BENEKE_WINO_NLO_SOMMERFELD_GEV)

        exp = ca["experimental_constraints"]
        self.assertTrue(exp["pass_LZ_2024"])
        self.assertAlmostEqual(exp["LZ_2024_safety_margin"], 3.55, delta=0.25)
        self.assertTrue(exp["pass_LHC_disappearing_track_660GeV"])
        self.assertIn("EXCLUDED", exp["indirect_gamma_ray_status"])
        self.assertNotIn("Burkert", exp["indirect_gamma_ray_status"])

        unif = ca["two_loop_gauge_unification_impact"]
        self.assertFalse(unif["preserves_SO10_BM_GUT_triple_unification_on_6pt_scan"])
        self.assertLess(unif["max_M_g4_eq_g2L_GeV_on_6pt_scan"], 1.0e15)
        self.assertGreater(unif["min_abs_g2R_minus_g2L_at_crossing_on_6pt_scan"], 0.04)

    def test_t4c_candidate_B_real_scalar_S_freezeout_LZ2024_and_unification(self):
        # Independent Boltzmann ODE accuracy check against standard WIMP relic density scaling
        om_std, _, xf_std = solve_boltzmann_freezeout_ode(100.0, 1.0, lambda x: 1.88e-9, g_star=86.25)
        self.assertGreater(om_std, 0.09)
        self.assertLess(om_std, 0.15)
        self.assertGreater(xf_std, 18.0)
        self.assertLess(xf_std, 30.0)

        # Official LZ 2024 HEPData Figure 5 bound checks (arXiv:2410.17036, ends at 10 TeV)
        self.assertAlmostEqual(lz_2024_si_bound_cm2(40.0), 2.18e-48, delta=5.0e-50)
        self.assertAlmostEqual(lz_2024_si_bound_cm2(62.0), 2.51e-48, delta=5.0e-50)
        self.assertAlmostEqual(lz_2024_si_bound_cm2(2880.0), 8.28e-47, delta=1.5e-48)
        self.assertAlmostEqual(lz_2024_si_bound_cm2(10000.0), 2.93e-46, delta=5.0e-48)
        with self.assertRaises(ValueError):
            lz_2024_si_bound_cm2(12000.0)

        cb = self.t4c["candidate_B_real_scalar_S_1_1_1"]
        self.assertAlmostEqual(cb["O4_goldstone_equivalence_high_mass_ratio"], 1.0, delta=0.02)
        self.assertTrue(cb["gauge_unification_impact"]["preserves_2loop_gauge_beta_functions_at_fixed_charged_inputs"])
        self.assertFalse(cb["gauge_unification_impact"]["uv_scalar_portal_rg_audited"])

        res = cb["higgs_resonance_benchmark"]
        self.assertAlmostEqual(res["Omega_h2"], OMEGA_DM_OBS, delta=OMEGA_DM_SIGMA)
        self.assertLess(res["Omega_h2_quadrature_convergence_rel_err"], 1.0e-4)
        self.assertAlmostEqual(res["lam_HS_thermal"], 2.62e-4, delta=1.0e-5)
        self.assertTrue(res["pass_LZ_2024"])
        self.assertAlmostEqual(res["LZ_2024_safety_margin"], 16.3, delta=1.5)
        self.assertTrue(res["pass_Higgs_invisible_0p107"])
        self.assertLess(res["BR_h_to_inv"], 1.0e-3)
        self.assertTrue(res["pass_Fermi_LAT_dSph"])
        self.assertGreater(res["Delta_beta_lam_H_positive"], 0.0)
        self.assertIn("1706.07433", res["kinetic_decoupling_caveat"])

        # All 4 sampled high-mass thermal points in [0.5, 10] TeV are excluded by LZ 2024 (no >10 TeV extrapolation)
        self.assertEqual([row["m_S_GeV"] for row in cb["high_mass_LZ2024_exclusion_scan"]], [500.0, 1000.0, 5000.0, 10000.0])
        for row in cb["high_mass_LZ2024_exclusion_scan"]:
            self.assertFalse(row["pass_LZ_2024"])
            self.assertGreater(row["ratio_over_LZ_2024"], 1.0)


if __name__ == "__main__":
    unittest.main()
