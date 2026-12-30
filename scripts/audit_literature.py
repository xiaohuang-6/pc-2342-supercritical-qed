"""Dynamic primary-source audit for PC-2342 (zero hardcoded verified/flagged booleans).

Evaluates every audit check dynamically from `data/primary_extracts.json` and the computed
results in `data/results_t1.json` .. `data/results_t4.json`.
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _guard as G


def main():
    with open("data/primary_extracts.json") as f:
        ext = json.load(f)["sources"]
    with open("data/results_t1.json") as f:
        t1 = json.load(f)
    with open("data/results_t2.json") as f:
        t2 = json.load(f)
    with open("data/results_t3.json") as f:
        t3 = json.load(f)
    with open("data/results_t4.json") as f:
        t4 = json.load(f)

    z24 = ext["2409.08121v2"]
    m22 = ext["2209.00463"]
    v21 = ext["2102.07182"]
    p81 = ext["prior_8164"]

    r175 = next(r for r in t3["z_table_1s"] if abs(r["Z"] - 175.0) < 0.01)
    r175_t1 = next(r for r in t1["resonances_1s_ModelA"] if abs(r["Z"] - 175.0) < 0.01)

    checks = []

    # AUD-01: Eq. (12) sign / abs-value notation in 2409.08121v2
    eq12_has_abs = "|" in z24["eq12_formula_no_abs"]
    im_se_neg = z24["fig3_right_panel_Z175_Im_SE_approx"] < 0
    tab1_pos = z24["table_I_R1s"]["175"] > 0
    prose_plus = "+" in z24["prose_eigenvalue_sign"]
    # Flag if prose gives +i*Gamma/2 (so Im E_D > 0) while Im E_SE < 0 yet Table I is > 0 without |.| in Eq (12)
    f01 = (not eq12_has_abs) and im_se_neg and tab1_pos and prose_plus
    checks.append({
        "id": "AUD-01",
        "kind": "checked_by_calculation",
        "source": "arXiv:2409.08121v2 Eq. (12) & Table I & Fig. 3",
        "summary": "Eq. (12) omits absolute value bars while prose writes E = E_res + i*Gamma/2, Fig. 3 plots Im(SE) < 0, and Table I lists positive R_1s.",
        "computed": {"eq12_has_abs": eq12_has_abs, "fig3_Im_SE_175": z24["fig3_right_panel_Z175_Im_SE_approx"], "table_I_R1s_175": z24["table_I_R1s"]["175"]},
        "flagged": bool(f01),
    })

    # AUD-02: Unstated R_nuc parameterization vs prose Z_cr ≈ 173 vs Model A Z_cr = 169.398
    zcr_diff = abs(t1["models"]["A"]["Z_cr_1s"] - z24["prose_Z_cr_1s"])
    f02 = (not z24["prose_R_nuc_parameterization_stated"]) or (zcr_diff > 1.0)
    checks.append({
        "id": "AUD-02",
        "kind": "checked_by_calculation",
        "source": "arXiv:2409.08121v2 prose & Fig. 1/3 vs Model A",
        "summary": "Prose quotes textbook Z_cr ≈ 173 without specifying R_nuc(Z); Model A Gaussian radius yields Z_cr(1s1/2) = 169.40 matching Fig. 1/3 curves.",
        "computed": {"Z_cr_prose": z24["prose_Z_cr_1s"], "Z_cr_ModelA": t1["models"]["A"]["Z_cr_1s"], "abs_diff": zcr_diff},
        "flagged": bool(f02),
    })

    # AUD-03: Prose claim "only self-energy induces an imaginary part" vs exact complex-scaled Im(Delta E_Ue)
    r_ue_175 = r175["R_Ue"]
    f03 = z24["prose_claims_only_SE_induces_Im"] and (abs(r_ue_175) > 1.0)
    checks.append({
        "id": "AUD-03",
        "kind": "checked_by_calculation",
        "source": "arXiv:2409.08121v2 p. 4 prose vs Eq. (10) complex-scaled Uehling",
        "summary": "Prose states only SE induces an imaginary part, but exact complex-scaled Uehling acquires Im(Delta E_Ue) = +1.40e-4 (R_Ue ≈ +46) at Z=175 via Gamow Hellmann-Feynman.",
        "computed": {"Im_Ue_175": r175["Im_Ue"], "R_Ue_175": r_ue_175, "Ue_Im_over_sRe": r175["Ue_Im_over_sRe"]},
        "flagged": bool(f03),
    })

    # AUD-04: Table I R_1s(175) = 65.3 vs real-photon RSPC alone (Gamma_{1gamma}/(2*alpha*Im_E_D))
    D175 = r175_t1["Delta"]
    v175 = math.sqrt(2 * D175 + D175 * D175) / (1 + D175)
    B175 = (G.ALPHA / math.pi) * ((1 / v175) * math.log((1 + v175) / (1 - v175)) - 2)
    za175 = 175.0 * G.ALPHA
    tau_c175 = za175 / ((2 * D175) ** 1.5)
    wmin_tauc175 = r175_t1["Im_E"] * tau_c175  # Gamma_D / 2 = Im_E
    r_rspc_175 = B175 * (math.log(1.0 / wmin_tauc175) + t2["c_brem"]["c_brem_scat"]) / G.ALPHA
    ratio_tab_to_rspc = z24["table_I_R1s"]["175"] / r_rspc_175
    f04 = ratio_tab_to_rspc > 5.0
    checks.append({
        "id": "AUD-04",
        "kind": "checked_by_calculation",
        "source": "arXiv:2409.08121v2 Table I vs Theorem 2 real-photon RSPC",
        "summary": "Table I R_1s(175) is nearly two orders of magnitude larger than (and opposite sign to) the real-photon RSPC ratio.",
        "computed": {"R_1s_Table_I": z24["table_I_R1s"]["175"], "R_RSPC_real_photon": r_rspc_175, "ratio": ratio_tab_to_rspc},
        "flagged": bool(f04),
    })

    # AUD-05: Prior #8164 revision-2 Point 1 (matched-Delta CS-pole residual; conditional model scope)
    cs_excess_175 = r175["rev2_cs_pole_excess_pct"]
    scr_175 = r175["rev2_screening_Z_minus_1_WKB_pct"]
    f05 = abs(cs_excess_175) > abs(scr_175)
    checks.append({
        "id": "AUD-05",
        "kind": "checked_by_calculation",
        "source": "OpenRSI #8164 rev-2 Point 1 vs Theorem 3 Part 3B/3C (model scope)",
        "summary": f"At Z=175, CS-pole excess ({cs_excess_175:+.2f}%) exceeds full Voskresensky Z->Z-1 screening ({scr_175:+.2f}%) in magnitude; absent in fixed real-axis bare-vacuum packet [4] and unitary Lang-Firsov model (full in-in QED remains open).",
        "computed": {"cs_pole_excess_pct": cs_excess_175, "screening_Z_minus_1_WKB_pct": scr_175, "z171_lin_factor_cs": t3["Z171_cs_pole_linearized_sign_check"]["linear_factor_1_plus_Im_tot_over_Im_ED"]},
        "flagged": bool(f05),
    })

    # AUD-06: Prior #8164 revision-2 Point 2 (NON-TAUTOLOGICAL fixed-Z sign check at Z=175 using 600-dpi Fig. 3!)
    sec42_pct = p81["sec42_fixed_Z175_enhancement_pct_quoted"]
    zay_sum_pct = r175["rev2_zay_Im_SE_VP_pct"]
    phys_pct = r175["rev2_phys_hermitian_fixedZ_pct"]
    indep_sum_pct = r175["rev2_sum_indep_pct"]
    f06 = (sec42_pct * zay_sum_pct < 0)
    checks.append({
        "id": "AUD-06",
        "kind": "checked_by_calculation",
        "source": "OpenRSI #8164 rev-2 Point 2 vs Fig. 3 600-dpi Re(SE+VP) (non-tautological)",
        "summary": "Reconciles opposite signs at Z=175 independently of Table I: Fig. 3 Re(SE+VP) gives Hermitian fixed-Z shift +4.05% (+/-0.10%), plus CS-pole excess -22.35% = -18.29% vs Table-I-based -18.21%.",
        "computed": {
            "prior_sec42_pct": sec42_pct,
            "Re_SE_VP_Fig3_600dpi": r175["Re_SE_plus_VP_Fig3_600dpi"],
            "R_1s_pred_from_Fig3": r175["R_1s_pred_from_Fig3"],
            "R_1s_Table_I": r175["R_1s_Table_I"],
            "R_1s_indep_rel_diff_pct": r175["R_1s_indep_rel_diff_pct"],
            "phys_hermitian_pct": phys_pct,
            "cs_pole_excess_pct": cs_excess_175,
            "sum_indep_pct": indep_sum_pct,
            "zay_sum_pct": zay_sum_pct,
            "indep_minus_tabI_pct_pts": r175["rev2_indep_minus_tabI_pct_pts"],
        },
        "flagged": bool(f06),
    })

    # AUD-07: Malyshev Table I SE(1s, Z=170) conversion check (unflagged consistency check)
    pref170 = (G.ALPHA / math.pi) * ((170.0 * G.ALPHA) ** 4)
    se170_calc = pref170 * m22["table_I_SE_1s_Z170"]
    se170_diff = abs(se170_calc - t3["delta_E_rad_Z170_malyshev_check"]["SE_170_Malyshev"])
    checks.append({
        "id": "AUD-07",
        "kind": "checked_by_calculation",
        "source": "arXiv:2209.00463 Table I & Eq. (17)",
        "summary": "Malyshev et al. 1s SE at Z=170 converts via Eq. (17) to +0.02136 m_e c^2 (+10.92 keV), matching Soff et al. (1982) ~+11 keV.",
        "computed": {"F_SE_170": m22["table_I_SE_1s_Z170"], "DE_SE_170_mc2": se170_calc, "DE_SE_170_keV": se170_calc * G.M_E_KEV, "consistency_err": se170_diff},
        "flagged": bool(se170_diff > 1e-12),
    })

    # AUD-08: Malyshev Table VII WK(1s, Z=170) conversion check (unflagged)
    wk170_calc = pref170 * m22["table_VII_WK_1s"]["170"]
    wk170_diff = abs(wk170_calc - t3["delta_E_rad_Z170_malyshev_check"]["WK_170_Malyshev"])
    checks.append({
        "id": "AUD-08",
        "kind": "checked_by_calculation",
        "source": "arXiv:2209.00463 Table VII & Eq. (17)",
        "summary": "Malyshev et al. 1s WK at Z=170 converts via Eq. (17) to +0.002766 m_e c^2 (+1.413 keV).",
        "computed": {"F_WK_170": m22["table_VII_WK_1s"]["170"], "DE_WK_170_mc2": wk170_calc, "DE_WK_170_keV": wk170_calc * G.M_E_KEV, "consistency_err": wk170_diff},
        "flagged": bool(wk170_diff > 1e-12),
    })

    # AUD-09: Malyshev Table VI sum identity for 1s Z=170 (unflagged)
    t6 = m22["table_VI_1s_Z170"]
    t6_sum = t6["0-pot"] + t6["1-pot"] + t6["2-pot"] + t6["M-pot"]
    t6_err = abs(t6_sum - t6["Total"])
    checks.append({
        "id": "AUD-09",
        "kind": "checked_by_calculation",
        "source": "arXiv:2209.00463 Table VI (1s, Z=170)",
        "summary": "Potential-expansion sum 0-pot + 1-pot + 2-pot + M-pot equals Total exactly.",
        "computed": {"sum": t6_sum, "Total": t6["Total"], "abs_err": t6_err},
        "flagged": bool(t6_err > 1e-4),
    })

    # AUD-10: Voskresensky Eq. (84)/(110) exponent matches Theorem 1 2*pi*eta(Delta) (unflagged)
    D_t = 0.05
    za_t = 170.0 * G.ALPHA
    k_t = math.sqrt((1.0 + D_t) ** 2 - 1.0)
    vosk_exp = 2.0 * math.pi * za_t * math.sqrt(1.0 + k_t * k_t) / k_t
    t1_exp = 2.0 * math.pi * za_t * (1.0 + D_t) / math.sqrt(2.0 * D_t + D_t * D_t)
    v_err = abs(vosk_exp - t1_exp) / t1_exp
    checks.append({
        "id": "AUD-10",
        "kind": "checked_by_calculation",
        "source": "arXiv:2102.07182 Eqs. (84) & (110) vs Theorem 1",
        "summary": "Voskresensky WKB Coulomb exponent coincides identically with 2*pi*eta(Delta).",
        "computed": {"vosk_exp": vosk_exp, "t1_exp": t1_exp, "rel_err": v_err},
        "flagged": bool(v_err > 1e-13),
    })

    # Manual-reading-only entries (literature status / bibliographic facts not asserted by numerical diff)
    manual = [
        {"id": "MAN-01", "kind": "manual_reading_only", "source": "arXiv:2409.08121v2 / PRD 114, 056006 (2026)", "note": "Published 2026-09-08 under DOI 10.1103/895d-7cpx; verified via Crossref API."},
        {"id": "MAN-02", "kind": "manual_reading_only", "source": "arXiv:2612.25807v2 (19 Dec 2026)", "note": "Cites Zaytsev et al. conjecture as open motivation; studies point-nucleus anomalous magnetic moment only."},
        {"id": "MAN-03", "kind": "manual_reading_only", "source": "arXiv:2411.01520 (3 Nov 2024)", "note": "Cites 2409.08121; studies 3D two-center TDDE positron creation without QED self-energy."},
        {"id": "MAN-04", "kind": "manual_reading_only", "source": "Soff et al., PRL 48, 1465 (1982) & Gyulassy PRL 33, 921 (1974)", "note": "DOIs verified via Crossref API; establishes background SE-VP near-cancellation at diving point."},
        {"id": "MAN-05", "kind": "manual_reading_only", "source": "Bloch & Nordsieck (1937), Yennie-Frautschi-Suura (1961), Narozhny (1980)", "note": "Background IR cancellation and Ritus-Narozhny conjecture; DOIs checked where applicable."},
    ]

    n_flagged = sum(1 for c in checks if c["flagged"])
    out = {
        "schema": "pc-2342-audit/1",
        "n_checked_by_calculation": len(checks),
        "n_flagged": n_flagged,
        "n_manual_reading_only": len(manual),
        "checked_by_calculation": checks,
        "manual_reading_only": manual,
    }
    with open("data/audit_report.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Audit complete: {len(checks)} checked_by_calculation ({n_flagged} flagged), {len(manual)} manual_reading_only")


if __name__ == "__main__":
    main()
