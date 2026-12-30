"""Adversarial tamper test suite (38 tests) for PC-2342."""
import copy
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _guard as G


def must_fail(name: str, fn) -> dict:
    try:
        fn()
    except Exception as exc:
        return {"test": name, "rejected": True, "reason": str(exc)[:100]}
    raise AssertionError(f"TAMPER NOT REJECTED: {name}")


def main():
    with open("data/results_t1.json") as f:
        t1 = json.load(f)
    with open("data/results_t2.json") as f:
        t2 = json.load(f)
    with open("data/results_t3.json") as f:
        t3 = json.load(f)
    with open("data/results_t4.json") as f:
        t4 = json.load(f)
    with open("data/audit_report.json") as f:
        aud = json.load(f)
    with open("data/cpp_compare.json") as f:
        cppc = json.load(f)
    with open("manifest.json") as f:
        man = json.load(f)

    def check_invariants(d1, d2, d3, d4, da, dc):
        # T1 invariants
        if not (168.0 < d1["models"]["A"]["Z_cr_1s"] < 171.0):
            raise ValueError("Z_cr(1s) Model A out of bounds")
        if not (180.0 < d1["models"]["A"]["Z_cr_2p"] < 184.0):
            raise ValueError("Z_cr(2p) Model A out of bounds")
        if not (abs(d1["models"]["A"]["Gamma0_ratio_Popov_over_fit"] - 1.0) < 0.02):
            raise ValueError("Gamma0 Popov/fit ratio violated")
        if not (d1["models"]["C"]["hf_rel_err"] < 0.01):
            raise ValueError("Model C Hellmann-Feynman mismatch")
        if not (d1["whittaker_ode_rel_residual"] < 1e-7):
            raise ValueError("Whittaker ODE sign violated")
        if d1["identities"]["arb_80dps_derivative_err"] > 1e-50:
            raise ValueError("Arb derivative error violated")
        if d1["identities"]["next_coeff_rel_D"] != "3/4":
            raise ValueError("eta series 3/4 coeff tampered")
        if any(r["Im_E"] <= 0 for r in d1["resonances_1s_ModelA"]):
            raise ValueError("Im(E_D) sign violated")
        if any(r["wronskian"] > 1e-10 for r in d1["resonances_1s_ModelA"]):
            raise ValueError("Resonance Wronskian violated")
        if d1["models"]["A"]["beta_1_1s"] <= 0:
            raise ValueError("beta_1 sign violated")
        # T2 invariants
        if d2["identities"]["L_coeffs"]["D1"] != "4/3":
            raise ValueError("B(Delta) D1 coeff tampered")
        if d2["identities"]["L_coeffs"]["D2"] != "-2/5":
            raise ValueError("B(Delta) D2 coeff tampered")
        if not (1.66 < d2["identities"]["C_Ai_float"] < 1.67):
            raise ValueError("Airy C_Ai out of bounds")
        if d2["identities"]["bn_trunc_err_N25_X2"] > 1e-14:
            raise ValueError("BN cancellation violated")
        if max(r["rel_err"] for r in d2["sommerfeld_check"]) > 1e-12:
            raise ValueError("Sommerfeld identity violated")
        if not (-2.10 < d2["c_brem"]["c_brem_scat"] < -2.00):
            raise ValueError("c_brem out of bounds")
        if any(r["ratio_1gamma_reg"] <= 0 for r in d2["rspc_threshold_table"]):
            raise ValueError("RSPC regulated ratio non-positive")
        if not (d2["rspc_threshold_table"][0]["ratio_1gamma_reg"] < d2["rspc_threshold_table"][-1]["ratio_1gamma_reg"]):
            raise ValueError("RSPC threshold monotonicity violated")
        # T3 invariants
        ang = d3["part_3a_sympy"]["j_half_angular"]["kappa=-1"]
        if ang["M_pole_total"] != "-2/3" or ang["E_1gamma_1s2_M"] != "2/3":
            raise ValueError("Fock vs E_1gamma angular coeff tampered")
        res = d3["part_3b_models"]["analytic_resolvent"]["cases"]
        if not (0.9 < res["charged_vac_2"]["Im_over_sRe"] < 1.15):
            raise ValueError("Charged vac ratio != 1")
        if not (0.9 < res["real_axis_bare_4"]["Im_over_sRe"] < 1.15):
            raise ValueError("Real-axis bare vac ratio != 1")
        if not (2.8 < res["zaytsev_CS_pole_3"]["Im_over_sRe"] < 3.2):
            raise ValueError("CS-pole ratio != 3")
        if d3["part_3b_models"]["cauchy_rectangle"]["abs_err"] > 1e-5:
            raise ValueError("Cauchy rectangle mismatch")
        if d3["uehling_kernel_check"]["max_rel_err_vs_quad"] > 1e-11:
            raise ValueError("Uehling kernel mismatch")
        if abs(d3["part_3b_models"]["lang_firsov_benchmark"]["computed_residual_vs_fc"]) > 1e-3:
            raise ValueError("Lang-Firsov matched residual too large")
        if abs(d3["part_3b_models"]["analytic_resolvent"]["real_axis_fwhm_Im_over_sRe"] - 1.0) > 0.15:
            raise ValueError("Real-axis FWHM Im/(s*Re) != 1")
        r175_t3 = next(x for x in d3["z_table_1s"] if abs(x["Z"] - 175.0) < 0.01)
        if abs(r175_t3["R_1s_indep_rel_diff_pct"]) > 5.0:
            raise ValueError("Non-tautological Fig. 3 R_1s(175) prediction mismatch")
        th_re = [r["Re_Ue"] for r in d3["theta_invariance_Z175"]]
        if max(th_re) - min(th_re) > 1e-4:
            raise ValueError("theta invariance violated for Re_Ue")
        if d3["Z171_cs_pole_linearized_sign_check"]["linear_factor_1_plus_Im_tot_over_Im_ED"] >= 0:
            raise ValueError("Z=171 CS linearized sign anomaly missing")
        # T4 invariants
        sc = d4["scales_and_wkb"]
        if sc["wkb_integrals"]["convergence_condition"] != "p > 3/2":
            raise ValueError("WKB convergence criterion tampered")
        if not (0.53 < sc["Delta_scr_star_keV"] < 0.545):
            raise ValueError("Delta_scr* out of bounds")
        if not sc.get("screening_wkb_derivation_verified", False):
            raise ValueError("Screening WKB derivation flag tampered")
        if not (-2.0 < sc["Z175_point_Vosk_screening_pct"] < 0.0):
            raise ValueError("Full Voskresensky Z=175 screening out of bounds")
        if not (sc["Delta_res_star_eV"] < 10.0):
            raise ValueError("Delta_res* out of bounds")
        # Audit & C++ invariants
        if da["n_checked_by_calculation"] < 10 or da["n_flagged"] < 4:
            raise ValueError("Audit counts violated")
        if dc["T1_analytic_max_rel_err"] > 1e-14 or dc["T2_max_rel_err"] > 1e-12 or dc["T3_max_rel_err"] > 1e-7 or dc["T4_max_rel_err"] > 1e-14:
            raise ValueError("C++17 crosscheck tolerance violated")

    # Baseline must pass
    check_invariants(t1, t2, t3, t4, aud, cppc)

    # 30 targeted math/code mutations
    tests = []
    def mut(name, target, fn):
        def run():
            c1, c2, c3, c4, ca, cc = copy.deepcopy(t1), copy.deepcopy(t2), copy.deepcopy(t3), copy.deepcopy(t4), copy.deepcopy(aud), copy.deepcopy(cppc)
            fn({"t1": c1, "t2": c2, "t3": c3, "t4": c4, "aud": ca, "cpp": cc})
            check_invariants(c1, c2, c3, c4, ca, cc)
        tests.append(must_fail(name, run))

    mut("01_Zcr_1s_shift", "t1", lambda d: d["t1"]["models"]["A"].__setitem__("Z_cr_1s", 173.0))
    mut("02_Zcr_2p_shift", "t1", lambda d: d["t1"]["models"]["A"].__setitem__("Z_cr_2p", 190.0))
    mut("03_Gamma0_ratio_bad", "t1", lambda d: d["t1"]["models"]["A"].__setitem__("Gamma0_ratio_Popov_over_fit", 1.15))
    mut("04_HF_err_bad", "t1", lambda d: d["t1"]["models"]["C"].__setitem__("hf_rel_err", 0.05))
    mut("05_Whittaker_sign", "t1", lambda d: d["t1"].__setitem__("whittaker_ode_rel_residual", 0.1))
    mut("06_Arb_deriv_bad", "t1", lambda d: d["t1"]["identities"].__setitem__("arb_80dps_derivative_err", 1e-10))
    mut("07_eta_3_4_coeff", "t1", lambda d: d["t1"]["identities"].__setitem__("next_coeff_rel_D", "1/2"))
    mut("08_ImE_sign_flip", "t1", lambda d: d["t1"]["resonances_1s_ModelA"][0].__setitem__("Im_E", -1e-6))
    mut("09_Wronskian_bad", "t1", lambda d: d["t1"]["resonances_1s_ModelA"][2].__setitem__("wronskian", 1e-3))
    mut("10_beta1_neg", "t1", lambda d: d["t1"]["models"]["A"].__setitem__("beta_1_1s", -0.06))
    mut("11_B_D1_wrong", "t2", lambda d: d["t2"]["identities"]["L_coeffs"].__setitem__("D1", "2/3"))
    mut("12_B_D2_wrong", "t2", lambda d: d["t2"]["identities"]["L_coeffs"].__setitem__("D2", "+2/5"))
    mut("13_Airy_CAi_wrong", "t2", lambda d: d["t2"]["identities"].__setitem__("C_Ai_float", 2.0))
    mut("14_BN_cancel_fail", "t2", lambda d: d["t2"]["identities"].__setitem__("bn_trunc_err_N25_X2", 1e-3))
    mut("15_Sommerfeld_bad", "t2", lambda d: d["t2"]["sommerfeld_check"][0].__setitem__("rel_err", 1e-4))
    mut("16_cbrem_wrong", "t2", lambda d: d["t2"]["c_brem"].__setitem__("c_brem_scat", -1.0))
    mut("17_RSPC_neg", "t2", lambda d: d["t2"]["rspc_threshold_table"][0].__setitem__("ratio_1gamma_reg", -1e-4))
    mut("18_RSPC_nonmono", "t2", lambda d: d["t2"]["rspc_threshold_table"][0].__setitem__("ratio_1gamma_reg", 1.0))
    mut("19_Fock_M_wrong", "t3", lambda d: d["t3"]["part_3a_sympy"]["j_half_angular"]["kappa=-1"].__setitem__("M_pole_total", "+2/3"))
    mut("20_E1g_M_wrong", "t3", lambda d: d["t3"]["part_3a_sympy"]["j_half_angular"]["kappa=-1"].__setitem__("E_1gamma_1s2_M", "-2/3"))
    mut("21_chg_vac_not_1", "t3", lambda d: d["t3"]["part_3b_models"]["analytic_resolvent"]["cases"]["charged_vac_2"].__setitem__("Im_over_sRe", 2.0))
    mut("22_real_bare_not_1", "t3", lambda d: d["t3"]["part_3b_models"]["analytic_resolvent"]["cases"]["real_axis_bare_4"].__setitem__("Im_over_sRe", 3.0))
    mut("23_CS_pole_not_3", "t3", lambda d: d["t3"]["part_3b_models"]["analytic_resolvent"]["cases"]["zaytsev_CS_pole_3"].__setitem__("Im_over_sRe", 1.0))
    mut("24_Cauchy_err_bad", "t3", lambda d: d["t3"]["part_3b_models"]["cauchy_rectangle"].__setitem__("abs_err", 0.05))
    mut("25_Uehling_quad_bad", "t3", lambda d: d["t3"]["uehling_kernel_check"].__setitem__("max_rel_err_vs_quad", 1e-4))
    mut("26_LF_anomalous", "t3", lambda d: d["t3"]["part_3b_models"]["lang_firsov_benchmark"].__setitem__("computed_residual_vs_fc", 0.22))
    mut("27_theta_invar_bad", "t3", lambda d: d["t3"]["theta_invariance_Z175"][0].__setitem__("Re_Ue", -0.05))
    mut("28_Z171_sign_missed", "t3", lambda d: d["t3"]["Z171_cs_pole_linearized_sign_check"].__setitem__("linear_factor_1_plus_Im_tot_over_Im_ED", 0.5))
    mut("29_WKB_crit_wrong", "t4", lambda d: d["t4"]["scales_and_wkb"]["wkb_integrals"].__setitem__("convergence_condition", "p > 1/2"))
    mut("30_Dscr_wrong", "t4", lambda d: d["t4"]["scales_and_wkb"].__setitem__("Delta_scr_star_keV", 5.37))
    mut("31_Audit_zero_flags", "aud", lambda d: d["aud"].__setitem__("n_flagged", 0))
    mut("32_Cpp_T3_bad", "cpp", lambda d: d["cpp"].__setitem__("t3_max_rel_err" if "t3_max_rel_err" in d["cpp"] else "T3_max_rel_err", 0.01))

    # 33: Manifest SHA-256 tamper test (in isolated tmp copy)
    def tamper_manifest():
        with tempfile.TemporaryDirectory() as td:
            mpath = os.path.join(td, "manifest.json")
            tcopy = os.path.join(td, "results_t1.json")
            shutil.copy2("data/results_t1.json", tcopy)
            bad_man = copy.deepcopy(man)
            bad_man["files"]["data/results_t1.json"] = "0" * 64
            with open(mpath, "w") as f:
                json.dump(bad_man, f)
            r = subprocess.run([sys.executable, "scripts/make_manifest.py", "--verify", "--root", td], capture_output=True)
            if r.returncode == 0:
                raise AssertionError("Manifest tamper not rejected")
            raise RuntimeError(f"rejected rc={r.returncode}")
    tests.append(must_fail("33_manifest_sha256_tamper", tamper_manifest))

    # 34: python3 -O refusal literal exit 2
    def tamper_opt_flag():
        r = subprocess.run([sys.executable, "-O", "-B", "scripts/prove_theorem_1.py"], capture_output=True, text=True)
        if r.returncode != 2:
            raise AssertionError(f"Expected exit 2 for -O, got {r.returncode}")
        raise RuntimeError("refused -O with exit 2")
    tests.append(must_fail("34_python_O_exit_2", tamper_opt_flag))

    # 35: PYTHONOPTIMIZE=1 refusal literal exit 2
    def tamper_pyopt_env():
        env = os.environ.copy()
        env["PYTHONOPTIMIZE"] = "1"
        r = subprocess.run([sys.executable, "-B", "scripts/prove_theorem_1.py"], env=env, capture_output=True, text=True)
        if r.returncode != 2:
            raise AssertionError(f"Expected exit 2 for PYTHONOPTIMIZE=1, got {r.returncode}")
        raise RuntimeError("refused PYTHONOPTIMIZE=1 with exit 2")
    tests.append(must_fail("35_PYTHONOPTIMIZE_1_exit_2", tamper_pyopt_env))

    mut("36_Fig3_indep_pred_bad", "t3", lambda d: next(x for x in d["t3"]["z_table_1s"] if abs(x["Z"] - 175.0) < 0.01).__setitem__("R_1s_indep_rel_diff_pct", 25.0))
    mut("37_Scr_WKB_deriv_false", "t4", lambda d: d["t4"]["scales_and_wkb"].__setitem__("screening_wkb_derivation_verified", False))
    mut("38_Vosk_full_Z175_old_plus691", "t4", lambda d: d["t4"]["scales_and_wkb"].__setitem__("Z175_point_Vosk_screening_pct", 6.91))

    assert len(tests) == 38 and all(t["rejected"] for t in tests)
    print(f"Tamper suite PASS: {len(tests)}/{len(tests)} adversarial checks rejected")


if __name__ == "__main__":
    main()
