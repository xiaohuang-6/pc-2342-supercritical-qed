"""Compare independent ISO C++17 crosscheck output against Python T1-T4 results."""
import json
import math
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _guard as G
import prove_theorem_1 as T1


def rel_err(a: float, b: float) -> float:
    return abs(a - b) / max(1e-30, abs(b))


def main():
    with open("data/results_t1.json") as f:
        t1 = json.load(f)
    with open("data/results_t2.json") as f:
        t2 = json.load(f)
    with open("data/results_t3.json") as f:
        t3 = json.load(f)
    with open("data/results_t4.json") as f:
        t4 = json.load(f)

    z_cr = t1["models"]["A"]["Z_cr_1s"]
    dE_rad = t3["delta_E_rad_Zcr_est"]
    d_175 = t4["scales_and_wkb"]["Z175_Delta_used"]
    subprocess.run(["./cpp/crosscheck", f"{z_cr:.16g}", f"{dE_rad:.16g}", f"{d_175:.16g}"], check=True)
    with open("data/cpp_crosscheck.json") as f:
        cpp = json.load(f)

    # T1 checks
    D = 0.1
    za = 175.0 * G.ALPHA
    py_eta = 2.0 * math.pi * za * (1.0 + D) / math.sqrt(2.0 * D + D * D)
    py_deta = -2.0 * math.pi * za / ((2.0 * D + D * D) ** 1.5)
    R175 = T1.r_rms_compton(175.0, "A")
    _, gs, fs = T1.integrate_dirac_real(-1.0, 175.0, R175, -1, 0.25, rtol=1e-13, atol=1e-15)
    py_fg = float(fs[-1] / gs[-1])
    e1_eta = rel_err(cpp["t1_two_pi_eta_D0p1_Z175"], py_eta)
    e1_deta = rel_err(cpp["t1_d_two_pi_eta_D0p1_Z175"], py_deta)
    e1_rk4 = rel_err(cpp["t1_rk4_F_over_G_Z175_Em1"], py_fg)
    max_t1_analytic = max(e1_eta, e1_deta)
    assert max_t1_analytic < 1e-14, f"T1 analytic mismatch: {max_t1_analytic}"
    assert e1_rk4 < 1e-8, f"T1 RK4 vs DOP853 mismatch: {e1_rk4}"

    # T2 checks
    somm_map = {round(r["u"], 2): r["F_exact"] for r in t2["sommerfeld_check"]}
    u_list = [0.05, 0.25, 0.50, 1.00, 1.50]
    e2_F = max(rel_err(cpp["t2_F_scat_inf"][i], somm_map[u_list[i]]) for i in range(5))
    e2_cai = rel_err(cpp["t2_C_Ai"], t2["identities"]["C_Ai_float"])
    v2 = math.sqrt(2e-4 + 1e-8) / (1.0 + 1e-4)
    py_B2 = (G.ALPHA / math.pi) * ((1.0 / v2) * math.log((1.0 + v2) / (1.0 - v2)) - 2.0)
    e2_B = rel_err(cpp["t2_B_1e4"], py_B2)
    max_t2 = max(e2_F, e2_cai, e2_B)
    assert max_t2 < 1e-12, f"T2 mismatch: {e2_F}, {e2_cai}, {e2_B}"

    # T3 checks (2nd-sheet resolvent + Lang-Firsov)
    ar = t3["part_3b_models"]["analytic_resolvent"]
    e3_s = rel_err(cpp["t3_s_lhp"], ar["s_lhp"])
    e3_vac = rel_err(cpp["t3_vac_Im_over_sRe"], ar["cases"]["charged_vac_2"]["Im_over_sRe"])
    e3_zay = rel_err(cpp["t3_zay_Im_over_sRe"], ar["cases"]["zaytsev_CS_pole_3"]["Im_over_sRe"])
    e3_real = rel_err(cpp["t3_real_Im_over_sRe"], ar["cases"]["real_axis_bare_4"]["Im_over_sRe"])
    e3_za = rel_err(cpp["t3_za_Im_over_sRe"], ar["Za_Im_over_sRe"])
    e3_lf = rel_err(cpp["t3_lang_firsov_fc"], t3["part_3b_models"]["lang_firsov_benchmark"]["exact_franck_condon_factor"])
    e3_lfr = rel_err(cpp["t3_lf_matched_ratio"], t3["part_3b_models"]["lang_firsov_benchmark"]["computed_matched_width_ratio"])
    max_t3 = max(e3_s, e3_vac, e3_zay, e3_real, e3_za, e3_lf, e3_lfr)
    assert max_t3 < 1e-7, f"T3 mismatch: s={e3_s}, vac={e3_vac}, zay={e3_zay}, real={e3_real}, za={e3_za}, lf={e3_lf}, lfr={e3_lfr}"

    # T4 checks
    sc = t4["scales_and_wkb"]
    e4_scr = rel_err(cpp["t4_Delta_scr_star_mc2"], sc["Delta_scr_star_mc2"])
    e4_scr_k = rel_err(cpp["t4_Delta_scr_star_keV"], sc["Delta_scr_star_keV"])
    e4_D = rel_err(cpp["t4_Delta_D_star_keV"], sc["Delta_D_star_keV"])
    e4_vosk = rel_err(cpp["t4_vosk_Z175_pct"], sc["Z175_point_Vosk_screening_pct"])
    max_t4 = max(e4_scr, e4_scr_k, e4_D, e4_vosk)
    assert max_t4 < 1e-14, f"T4 mismatch: {max_t4}"

    summary = {
        "T1_analytic_max_rel_err": max_t1_analytic,
        "T1_rk4_vs_dop853_rel_err": e1_rk4,
        "T2_max_rel_err": max_t2,
        "T3_max_rel_err": max_t3,
        "T4_max_rel_err": max_t4,
        "PASS": True,
    }
    with open("data/cpp_compare.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"C++17 compare PASS: T1_ana={max_t1_analytic:.2e} T1_rk4={e1_rk4:.2e} T2={max_t2:.2e} T3={max_t3:.2e} T4={max_t4:.2e}")


if __name__ == "__main__":
    main()
